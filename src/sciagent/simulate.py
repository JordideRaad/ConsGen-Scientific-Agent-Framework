"""Simulate population-genomic test data with a known truth (spec: Simulation; seam 2).

Steps, per chromosome:
1. msprime simulates the ancestry of three sampling groups that split from one ancestral
   population, and mutations on it (the true genotypes).
2. A fixed number of biallelic SNPs is chosen at random.
3. Read level: for each genotype a read depth is drawn (negative binomial), each read
   shows one of the two alleles (with a small sequencing error rate), and a genotype is
   called from the read counts by maximum likelihood.

Outputs: a VCF (GT:DP:AD), a sample sheet, a truth file (JSON) and the true genotypes (NPZ).
All randomness comes from one seed, so the same seed always gives the same dataset.
"""

import csv
import json
import tomllib
from dataclasses import dataclass
from importlib import metadata
from itertools import combinations
from pathlib import Path

import msprime
import numpy as np

from sciagent.errors import QcInputError

# Settings every simulation config must define, with their type (see config/sim_default.toml).
SETTING_TYPES = {
    "group_names": list,
    "individuals_per_group": int,
    "n_chromosomes": int,
    "chromosome_length": int,
    "snps_per_chromosome": int,
    "ancestral_ne": int,
    "group_ne": int,
    "split_generations": int,
    "recombination_rate": float,
    "mutation_rate": float,
    "mean_depth": float,
    "depth_dispersion": float,
    "sequencing_error_rate": float,
}

# PLINK 2 assumes human chromosomes by default, where 23 to 26 are X, Y, XY and MT, so
# simulated autosomes are numbered 1 to 22 at most.
MAX_CHROMOSOMES = 22


@dataclass
class SimResult:
    """Paths of the files one simulation wrote."""

    vcf: Path
    sample_sheet: Path
    truth: Path
    true_genotypes: Path


def load_sim_config(path: Path) -> dict:
    """Read the [simulation] section and check that it is complete and sensible."""
    with open(path, "rb") as handle:
        settings = tomllib.load(handle).get("simulation", {})
    missing = sorted(set(SETTING_TYPES) - set(settings))
    unknown = sorted(set(settings) - set(SETTING_TYPES))
    if missing or unknown:
        raise QcInputError(
            f"simulation config {path}: missing settings {missing or 'none'}, "
            f"unknown settings {unknown or 'none'}"
        )
    for name, expected in SETTING_TYPES.items():
        value = settings[name]
        if expected is float and isinstance(value, int) and not isinstance(value, bool):
            settings[name] = value = float(value)
        if not isinstance(value, expected) or isinstance(value, bool):
            raise QcInputError(f"simulation config {path}: {name} must be a {expected.__name__}")
    names = settings["group_names"]
    if len(set(names)) != len(names) or not all(str(n).isidentifier() for n in names):
        raise QcInputError(
            f"simulation config {path}: group_names must be unique and contain only letters, "
            "digits and underscores (msprime needs that for population names)"
        )
    if not 1 <= settings["n_chromosomes"] <= MAX_CHROMOSOMES:
        raise QcInputError(
            f"simulation config {path}: n_chromosomes must be 1 to {MAX_CHROMOSOMES}"
        )
    if not 0 < settings["sequencing_error_rate"] < 0.5:
        raise QcInputError(
            f"simulation config {path}: sequencing_error_rate must be between 0 and 0.5"
        )
    return settings


def _demography(settings: dict) -> msprime.Demography:
    """Three (or more) groups that split at the same time from one ancestral population."""
    demography = msprime.Demography()
    demography.add_population(name="ancestral", initial_size=settings["ancestral_ne"])
    for name in settings["group_names"]:
        demography.add_population(name=name, initial_size=settings["group_ne"])
    demography.add_population_split(
        time=settings["split_generations"], derived=settings["group_names"], ancestral="ancestral"
    )
    return demography


def _simulate_chromosome(settings: dict, rng: np.random.Generator):
    """Simulate one chromosome. Returns (tree sequence, positions, REF, ALT, alt counts).

    alt counts: integer array (SNPs x individuals) with the true number of ALT alleles
    (0, 1 or 2) of each individual.
    """
    ancestry_seed, mutation_seed = (int(s) for s in rng.integers(1, 2**31 - 1, size=2))
    ts = msprime.sim_ancestry(
        samples={name: settings["individuals_per_group"] for name in settings["group_names"]},
        demography=_demography(settings),
        sequence_length=settings["chromosome_length"],
        recombination_rate=settings["recombination_rate"],
        ploidy=2,
        random_seed=ancestry_seed,
    )
    ts = msprime.sim_mutations(ts, rate=settings["mutation_rate"], random_seed=mutation_seed)

    # Each individual has two sample nodes (its two chromosome copies).
    node_pairs = np.array([ts.individual(i).nodes for i in range(ts.num_individuals)])

    candidates = []
    for variant in ts.variants():
        if len(variant.alleles) != 2:
            continue  # keep biallelic sites only
        alt_counts = variant.genotypes[node_pairs].sum(axis=1)
        if alt_counts.min() == alt_counts.max() and alt_counts[0] in (0, 2):
            continue  # every individual has the same homozygous genotype: not a SNP here
        candidates.append((int(variant.site.position), variant.alleles, alt_counts))

    wanted = settings["snps_per_chromosome"]
    if len(candidates) < wanted:
        raise QcInputError(
            f"only {len(candidates)} biallelic SNPs on a simulated chromosome, but "
            f"snps_per_chromosome = {wanted}; increase chromosome_length or mutation_rate"
        )
    chosen = np.sort(rng.choice(len(candidates), size=wanted, replace=False))
    positions = np.array([candidates[i][0] + 1 for i in chosen])  # VCF positions start at 1
    ref = [candidates[i][1][0] for i in chosen]
    alt = [candidates[i][1][1] for i in chosen]
    alt_counts = np.array([candidates[i][2] for i in chosen], dtype=np.int8)
    return ts, positions, ref, alt, alt_counts


def _simulate_reads(alt_counts: np.ndarray, settings: dict, rng: np.random.Generator):
    """Draw read depths and ALT read counts, then call genotypes from them.

    Returns (depth, alt_reads, called alt counts with -1 for missing), each SNPs x samples.
    """
    mean, size, error = (
        settings["mean_depth"],
        settings["depth_dispersion"],
        settings["sequencing_error_rate"],
    )
    # numpy's negative binomial takes (size, p); p = size / (size + mean) gives that mean.
    depth = rng.negative_binomial(size, size / (size + mean), size=alt_counts.shape)

    # Chance that one read shows the ALT allele, for each possible genotype (0, 1, 2 ALT).
    p_alt_read = np.array([error, 0.5, 1 - error])
    alt_reads = rng.binomial(depth, p_alt_read[alt_counts])
    ref_reads = depth - alt_reads

    # Genotype call: the genotype under which the observed reads are most likely
    # (binomial likelihood, equal prior for each genotype). ASSUMPTION: a simple caller,
    # not a model of any specific production caller.
    log_likelihood = np.stack(
        [alt_reads * np.log(p) + ref_reads * np.log(1 - p) for p in p_alt_read], axis=-1
    )
    called = log_likelihood.argmax(axis=-1).astype(np.int8)
    called[depth == 0] = -1  # no reads: missing genotype
    return depth, alt_reads, called


def _true_fst(tree_sequences: list, settings: dict) -> dict[str, float]:
    """Hudson's F_ST between each pair of groups, on the true genotypes of all sites.

    DECISION (director, 2026-11-21): Hudson et al. (1992), F_ST = 1 - pi_within / pi_between,
    where pi_within is the mean nucleotide diversity of the two groups and pi_between their
    divergence. Both come from tskit (diversity and divergence, site mode). Over
    chromosomes, the averages are combined first and then divided ("ratio of averages",
    as recommended by Bhatia et al. 2013). Not tskit's own Fst statistic, which uses a
    different denominator and gives about half the value.
    """
    names = settings["group_names"]
    pairs = list(combinations(range(len(names)), 2))
    within, between = [], []  # one row per chromosome, one column per pair of groups
    for ts in tree_sequences:
        sets = [ts.samples(population=p) for p in _group_population_ids(ts, names)]
        diversity = ts.diversity(sets, mode="site")
        within.append([(diversity[a] + diversity[b]) / 2 for a, b in pairs])
        between.append(ts.divergence(sets, indexes=pairs, mode="site"))
    fst = 1 - np.mean(within, axis=0) / np.mean(between, axis=0)
    return {f"{names[a]}-{names[b]}": float(v) for (a, b), v in zip(pairs, fst, strict=True)}


def _group_population_ids(ts, names: list[str]) -> list[int]:
    """The tree-sequence population id of each group, in the order of `names`."""
    by_name = {pop.metadata["name"]: pop.id for pop in ts.populations()}
    return [by_name[name] for name in names]


GT_TEXT = {-1: "./.", 0: "0/0", 1: "0/1", 2: "1/1"}


def _write_vcf(path, sample_ids, chroms, positions, refs, alts, depth, alt_reads, called, settings):
    with open(path, "w", encoding="utf-8", newline="\n") as out:
        out.write("##fileformat=VCFv4.2\n##source=sciagent.simulate\n")
        for c in range(1, settings["n_chromosomes"] + 1):
            out.write(f"##contig=<ID={c},length={settings['chromosome_length']}>\n")
        out.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        out.write('##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">\n')
        out.write('##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depths">\n')
        out.write(
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(sample_ids) + "\n"
        )
        ref_reads = depth - alt_reads
        for i in range(len(positions)):
            # Each sample: GT:DP:AD, where AD is "reads showing REF,reads showing ALT".
            cells = [
                f"{GT_TEXT[int(called[i, j])]}:{depth[i, j]}:{ref_reads[i, j]},{alt_reads[i, j]}"
                for j in range(len(sample_ids))
            ]
            out.write(
                f"{chroms[i]}\t{positions[i]}\t.\t{refs[i]}\t{alts[i]}\t.\tPASS\t.\tGT:DP:AD\t"
                + "\t".join(cells)
                + "\n"
            )


def simulate(sim_config: Path, seed: int, out_dir: Path) -> SimResult:
    """Simulate one dataset from a simulation config and a seed, writing it into out_dir."""
    settings = load_sim_config(Path(sim_config))
    rng = np.random.default_rng(seed)
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    tree_sequences, chroms, positions, refs, alts, alt_counts = [], [], [], [], [], []
    for chromosome in range(1, settings["n_chromosomes"] + 1):
        ts, pos, ref, alt, counts = _simulate_chromosome(settings, rng)
        tree_sequences.append(ts)
        chroms += [str(chromosome)] * len(pos)
        positions.append(pos)
        refs += ref
        alts += alt
        alt_counts.append(counts)
    positions = np.concatenate(positions)
    alt_counts = np.concatenate(alt_counts)

    depth, alt_reads, called = _simulate_reads(alt_counts, settings, rng)

    # Individuals are in group order, as msprime numbers them. One sample (library) each.
    n = settings["individuals_per_group"]
    samples = [
        {
            "sample_id": f"{group}_{k:02d}_L1",
            "individual_id": f"{group}_{k:02d}",
            "sampling_group": group,
        }
        for group in settings["group_names"]
        for k in range(1, n + 1)
    ]
    sample_ids = [s["sample_id"] for s in samples]

    stem = f"sim_seed{seed}"
    result = SimResult(
        vcf=out_dir / f"{stem}.vcf",
        sample_sheet=out_dir / f"{stem}_samples.csv",
        truth=out_dir / f"{stem}_truth.json",
        true_genotypes=out_dir / f"{stem}_true_genotypes.npz",
    )
    _write_vcf(
        result.vcf, sample_ids, chroms, positions, refs, alts, depth, alt_reads, called, settings
    )

    with open(result.sample_sheet, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=["sample_id", "individual_id", "sampling_group", "sex", "batch"]
        )
        writer.writeheader()
        for s in samples:
            writer.writerow({**s, "sex": "unknown", "batch": "sim"})

    truth = {
        "seed": seed,
        "config": settings,
        "software": {name: metadata.version(name) for name in ("msprime", "tskit", "numpy")},
        "samples": samples,
        "n_sites": int(len(positions)),
        "true_fst": _true_fst(tree_sequences, settings),
        "fst_method": "Hudson et al. 1992 (1 - pi_within / pi_between) from tskit diversity "
        "and divergence, site mode, ratio of averages over chromosomes",
        "planted_errors": [],
    }
    result.truth.write_text(json.dumps(truth, indent=2), encoding="utf-8")
    np.savez_compressed(
        result.true_genotypes, alt_counts=alt_counts, chrom=np.array(chroms), pos=positions
    )
    return result
