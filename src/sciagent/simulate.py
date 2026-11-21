"""Simulate population-genomic test data with a known truth (spec: Simulation; seam 2).

Steps, per chromosome:
1. msprime simulates the ancestry of three populations that split from one ancestral
   population, and mutations on it (the true genotypes). In the sample sheet each
   population becomes one sampling group (a label) with the same name.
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

from sciagent.errors import SimConfigError
from sciagent.provenance import git_state, now, sha256

# Settings every simulation config must define, with their type (see config/sim_default.toml).
SETTING_TYPES = {
    "population_names": list,
    "individuals_per_population": int,
    "n_chromosomes": int,
    "chromosome_length": int,
    "snps_per_chromosome": int,
    "ancestral_ne": int,
    "population_ne": int,
    "split_generations": int,
    "recombination_rate": float,
    "mutation_rate": float,
    "mean_depth": float,
    "depth_dispersion": float,
    "sequencing_error_rate": float,
}

# The ancestral population's name in msprime; a simulated population cannot use it.
ANCESTRAL = "ancestral"

# Settings that must be positive numbers (counts, sizes, rates, depth).
POSITIVE_SETTINGS = [
    "individuals_per_population",
    "chromosome_length",
    "snps_per_chromosome",
    "ancestral_ne",
    "population_ne",
    "split_generations",
    "recombination_rate",
    "mutation_rate",
    "mean_depth",
    "depth_dispersion",
]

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

    def problem(text: str) -> SimConfigError:
        return SimConfigError(f"simulation config {path}: {text}")

    try:
        with open(path, "rb") as handle:
            raw = tomllib.load(handle)
    except OSError as error:
        raise SimConfigError(f"simulation config {path} cannot be read: {error}") from None
    except tomllib.TOMLDecodeError as error:
        raise problem(f"not valid TOML: {error}") from None
    if set(raw) != {"simulation"}:
        raise problem("must contain exactly one section, [simulation]")
    settings = raw["simulation"]

    missing = sorted(set(SETTING_TYPES) - set(settings))
    unknown = sorted(set(settings) - set(SETTING_TYPES))
    if missing or unknown:
        raise problem(f"missing settings {missing or 'none'}, unknown settings {unknown or 'none'}")
    for name, expected in SETTING_TYPES.items():
        value = settings[name]
        if expected is float and isinstance(value, int) and not isinstance(value, bool):
            settings[name] = value = float(value)
        if not isinstance(value, expected) or isinstance(value, bool):
            raise problem(f"{name} must be a {expected.__name__}")

    names = settings["population_names"]
    if not names or len(set(names)) != len(names) or not all(str(n).isidentifier() for n in names):
        raise problem(
            "population_names must be a non-empty list of unique names made of letters, "
            "digits and underscores (msprime needs that)"
        )
    if ANCESTRAL in names:
        raise problem(f"'{ANCESTRAL}' is reserved for the ancestral population")
    for name in POSITIVE_SETTINGS:
        if not settings[name] > 0:
            raise problem(f"{name} must be greater than 0, got {settings[name]}")
    if not 1 <= settings["n_chromosomes"] <= MAX_CHROMOSOMES:
        raise problem(f"n_chromosomes must be 1 to {MAX_CHROMOSOMES}")
    if not 0 < settings["sequencing_error_rate"] < 0.5:
        raise problem("sequencing_error_rate must be between 0 and 0.5")
    return settings


def _demography(settings: dict) -> msprime.Demography:
    """The populations split at the same time from one ancestral population.

    ASSUMPTION: a simple split model with constant sizes and no migration.
    """
    demography = msprime.Demography()
    demography.add_population(name=ANCESTRAL, initial_size=settings["ancestral_ne"])
    for name in settings["population_names"]:
        demography.add_population(name=name, initial_size=settings["population_ne"])
    demography.add_population_split(
        time=settings["split_generations"],
        derived=settings["population_names"],
        ancestral=ANCESTRAL,
    )
    return demography


def _simulate_chromosome(settings: dict, rng: np.random.Generator):
    """Simulate one chromosome. Returns (tree sequence, positions, REF, ALT, alt counts).

    The tree sequence keeps only the chosen SNPs, so statistics computed on it describe
    the sites that are written to the VCF.
    alt counts: integer array (SNPs x individuals) with the true number of ALT alleles
    (0, 1 or 2) of each individual. REF is the ancestral allele.
    """
    ancestry_seed, mutation_seed = (int(s) for s in rng.integers(1, 2**31 - 1, size=2))
    ts = msprime.sim_ancestry(
        samples={
            name: settings["individuals_per_population"] for name in settings["population_names"]
        },
        demography=_demography(settings),
        sequence_length=settings["chromosome_length"],
        recombination_rate=settings["recombination_rate"],
        ploidy=2,
        random_seed=ancestry_seed,
    )
    ts = msprime.sim_mutations(ts, rate=settings["mutation_rate"], random_seed=mutation_seed)

    # Each individual has two sample nodes (its two chromosome copies).
    node_pairs = np.array([ts.individual(i).nodes for i in range(ts.num_individuals)])

    # ASSUMPTION: only biallelic sites that vary among the sampled individuals are
    # candidates (like a SNP panel); multiallelic sites are dropped before sampling.
    candidates = []
    for variant in ts.variants():
        if len(variant.alleles) != 2:
            continue  # keep biallelic sites only
        alt_counts = variant.genotypes[node_pairs].sum(axis=1)
        if alt_counts.min() == alt_counts.max() and alt_counts[0] in (0, 2):
            continue  # every individual has the same homozygous genotype: not a SNP here
        # DECISION (director, 2026-11-21): a site where every individual is heterozygous is
        # kept. In real data it can be biological (selection, mating system) or technical
        # (a repeat or paralog); QC must not assume either.
        candidates.append(
            (variant.site.id, int(variant.site.position), variant.alleles, alt_counts)
        )

    wanted = settings["snps_per_chromosome"]
    if len(candidates) < wanted:
        raise SimConfigError(
            f"only {len(candidates)} biallelic SNPs on a simulated chromosome, but "
            f"snps_per_chromosome = {wanted}; increase chromosome_length or mutation_rate"
        )
    chosen = np.sort(rng.choice(len(candidates), size=wanted, replace=False))
    kept_site_ids = {candidates[i][0] for i in chosen}
    positions = np.array([candidates[i][1] + 1 for i in chosen])  # VCF positions start at 1
    ref = [candidates[i][2][0] for i in chosen]
    alt = [candidates[i][2][1] for i in chosen]
    alt_counts = np.array([candidates[i][3] for i in chosen], dtype=np.int8)
    ts = ts.delete_sites([s.id for s in ts.sites() if s.id not in kept_site_ids])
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
    # ASSUMPTION: read depth per genotype follows a negative binomial (overdispersed counts).
    # numpy's negative binomial takes (size, p); p = size / (size + mean) gives that mean.
    depth = rng.negative_binomial(size, size / (size + mean), size=alt_counts.shape)

    # Chance that one read shows the ALT allele, for each possible genotype (0, 1, 2 ALT).
    # ASSUMPTION: symmetric errors (a read shows the other allele with probability `error`)
    # and no allelic bias in heterozygotes (each allele 50%).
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
    """Hudson's F_ST between each pair of populations, on the true genotypes of the SNPs
    written to the VCF.

    DECISION (director, 2026-11-21): Hudson et al. (1992), F_ST = 1 - pi_within / pi_between,
    where pi_within is the mean nucleotide diversity of the two groups and pi_between their
    divergence. Both come from tskit (diversity and divergence, site mode). Over
    chromosomes, the averages are combined first and then divided ("ratio of averages",
    as recommended by Bhatia et al. 2013). Not tskit's own Fst statistic, which uses a
    different denominator and gives about half the value.
    """
    names = settings["population_names"]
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


def _write_vcf(
    path: Path,
    sample_ids: list[str],
    chroms: list[str],
    positions: np.ndarray,
    refs: list[str],
    alts: list[str],
    depth: np.ndarray,
    alt_reads: np.ndarray,
    called: np.ndarray,
    settings: dict,
) -> None:
    """Write the called genotypes as a VCF: one line per SNP, GT:DP:AD per sample.

    depth, alt_reads and called are SNPs x samples arrays; called holds the number of ALT
    alleles in the called genotype (0, 1, 2) or -1 when the genotype is missing.
    """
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
    """Simulate one dataset from a simulation config and a seed, writing it into out_dir.

    Writes: the VCF with called genotypes (what a QC run sees); the sample sheet; the truth
    file (seed, settings, samples, true F_ST, planted errors, provenance); and the true
    genotypes (the ALT allele counts before sequencing, for scoring).
    """
    started = now()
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
    n = settings["individuals_per_population"]
    samples = [
        {
            "sample_id": f"{group}_{k:02d}_L1",
            "individual_id": f"{group}_{k:02d}",
            "sampling_group": group,
        }
        for group in settings["population_names"]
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
        "provenance": {
            "config": {"path": str(Path(sim_config).resolve()), "sha256": sha256(Path(sim_config))},
            "git": git_state(),
            "started": started,
            "finished": now(),
        },
    }
    result.truth.write_text(json.dumps(truth, indent=2), encoding="utf-8")
    np.savez_compressed(
        result.true_genotypes, alt_counts=alt_counts, chrom=np.array(chroms), pos=positions
    )
    return result
