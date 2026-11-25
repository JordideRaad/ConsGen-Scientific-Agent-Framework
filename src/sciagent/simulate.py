"""Simulate population-genomic test data with a known truth (spec: Simulation; seam 2).

Steps, per chromosome:
1. msprime simulates the ancestry of three populations that split from one ancestral
   population, and mutations on it (the true genotypes). In the sample sheet each
   population becomes one sampling group (a label) with the same name.
   A small pedigree inside each population (msprime fixed-pedigree model) gives known
   parent-offspring, full-sib and half-sib pairs. Optionally (ticket 25) one population is
   two subpopulations, sampled half and half under its one label (a group with substructure).
2. A fixed number of biallelic SNPs is chosen at random.
3. Read level: for each genotype a read depth is drawn (negative binomial), each read
   shows one of the two alleles (with a small sequencing error rate), and a genotype is
   called from the read counts by maximum likelihood. A replicate is a second sample of
   the same individual: same true genotypes, independently simulated reads.

Outputs: a VCF (GT:DP:AD), a sample sheet, a truth file (JSON) and the true genotypes (NPZ).
All randomness comes from one seed, so the same seed always gives the same dataset.
"""

import csv
import json
import math
import tomllib
from collections.abc import Callable
from dataclasses import dataclass
from importlib import metadata
from itertools import combinations
from pathlib import Path

import msprime
import numpy as np

from sciagent import plantederrors
from sciagent.errors import SimConfigError
from sciagent.provenance import git_state, now, sha256
from sciagent.textfiles import write_text_lf

# Settings every simulation config must define, with their type (see config/sim_default.toml).
SETTING_TYPES = {
    "population_names": list,
    "individuals_per_population": int,
    "n_chromosomes": int,
    "chromosome_length": int,
    "snps_per_chromosome": int,
    "full_sib_families": int,
    "offspring_per_family": int,
    "half_sib_pairs": int,
    "replicate_pairs": int,
    "ancestral_ne": int,
    "population_ne": int,
    "split_generations": int,
    "recombination_rate": float,
    "mutation_rate": float,
    "mean_depth": float,
    "depth_dispersion": float,
    "sequencing_error_rate": float,
}

# Optional settings (ticket 25; DECISION, director, 2026-11-25) and their values when a config
# leaves them out: no population is subdivided, so the simulation is as before.
OPTIONAL_SETTINGS = {"subdivided_population": "", "subpopulation_split_generations": 0}
OPTIONAL_TYPES = {"subdivided_population": str, "subpopulation_split_generations": int}
SUBPOPULATIONS = ("a", "b")  # a subdivided population's two halves: <name>_a and <name>_b


def half_names(population: str) -> list[str]:
    """The msprime names of a subdivided population's two halves (ticket 25)."""
    return [f"{population}_{x}" for x in SUBPOPULATIONS]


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

# Settings that may be zero but not negative (numbers of families, pairs, replicates).
NON_NEGATIVE_SETTINGS = [
    "full_sib_families",
    "offspring_per_family",
    "half_sib_pairs",
    "replicate_pairs",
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
    if "simulation" not in raw or set(raw) - {"simulation", "planted_errors"}:
        raise problem("must contain a [simulation] section and optionally [planted_errors]")
    settings = {**OPTIONAL_SETTINGS, **raw["simulation"]}

    missing = sorted(set(SETTING_TYPES) - set(settings))
    unknown = sorted(set(settings) - set(SETTING_TYPES) - set(OPTIONAL_SETTINGS))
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
    for name in NON_NEGATIVE_SETTINGS:
        if settings[name] < 0:
            raise problem(f"{name} must be 0 or more, got {settings[name]}")
    if settings["full_sib_families"] > 0 and settings["offspring_per_family"] == 0:
        raise problem("offspring_per_family must be at least 1 when full_sib_families > 0")
    related = _related_per_population(settings)
    if related > settings["individuals_per_population"]:
        raise problem(
            f"the families and half-sib pairs need {related} sampled individuals per "
            f"population, more than individuals_per_population = "
            f"{settings['individuals_per_population']}"
        )
    total = settings["individuals_per_population"] * len(names)
    if settings["replicate_pairs"] > total:
        raise problem(
            f"replicate_pairs ({settings['replicate_pairs']}) exceeds the {total} individuals"
        )
    if not 1 <= settings["n_chromosomes"] <= MAX_CHROMOSOMES:
        raise problem(f"n_chromosomes must be 1 to {MAX_CHROMOSOMES}")
    if not 0 < settings["sequencing_error_rate"] < 0.5:
        raise problem("sequencing_error_rate must be between 0 and 0.5")
    _check_subdivision(settings, problem)
    # Planted errors (ticket 09): absent section = none.
    settings["planted_errors"] = plantederrors.check_planted_errors(
        raw.get("planted_errors", {}),
        problem,
        settings["mean_depth"],
        settings["n_chromosomes"] * settings["snps_per_chromosome"],
    )
    return settings


def _check_subdivision(settings: dict, problem: Callable[[str], SimConfigError]) -> None:
    """Check the optional subdivision (ticket 25): a known population, split into its two
    halves at most as long ago as the split between the populations (DECISION, director,
    2026-11-25: at the same time, the halves are two of the populations that split at once)."""
    for name, expected in OPTIONAL_TYPES.items():
        if not isinstance(settings[name], expected) or isinstance(settings[name], bool):
            raise problem(f"{name} must be a {expected.__name__}")
    subdivided = settings["subdivided_population"]
    if not subdivided:
        if settings["subpopulation_split_generations"]:
            raise problem(
                "subpopulation_split_generations is set but subdivided_population is empty; "
                "name the population to split, or set the split time to 0"
            )
        return
    if subdivided not in settings["population_names"]:
        raise problem(
            f"subdivided_population '{subdivided}' is not one of population_names "
            f"{settings['population_names']}"
        )
    halves = set(half_names(subdivided))
    if halves & set(settings["population_names"]):
        raise problem(f"the names {sorted(halves)} are needed for the subpopulations")
    # The relatives live in the first half; founders fill both halves (_assign_halves).
    first_half = math.ceil(settings["individuals_per_population"] / 2)
    if _related_per_population(settings) > first_half:
        raise problem(
            f"the {_related_per_population(settings)} relatives per population do not fit in the "
            f"first half of {subdivided} ({first_half} individuals); use fewer families or "
            "more individuals_per_population"
        )
    if settings["individuals_per_population"] - first_half < 1:
        raise problem(
            f"the second half of {subdivided} would have no individuals; use at least 2 "
            "individuals_per_population"
        )
    # The pedigree's parents live 1 generation ago (PlannedIndividual.generation), in the first
    # half, so the halves must already exist then: they split more than 1 generation ago.
    t = settings["subpopulation_split_generations"]
    if not 1 < t <= settings["split_generations"]:
        raise problem(
            f"subpopulation_split_generations must be more than 1 (the pedigree's parents live "
            f"1 generation ago) and at most split_generations ({settings['split_generations']}), "
            f"got {t}"
        )


def _related_per_population(settings: dict) -> int:
    """Sampled individuals per population that belong to a family or half-sib pair."""
    family = 2 + settings["offspring_per_family"]  # two sampled parents plus offspring
    return settings["full_sib_families"] * family + settings["half_sib_pairs"] * 2


@dataclass
class PlannedIndividual:
    """One individual of the simulated pedigree.

    population: the sampling group (its label in the sample sheet).
    generation: 1 = parents, 0 = offspring and unrelated individuals (msprime's time,
        in generations before the present).
    father, mother: individual names, or None for a founder (no parents in the pedigree).
    sampled: True if the individual is sequenced (has a sample in the VCF).
    deme: the msprime population the individual lives in: its sampling group, or one half
        of a subdivided population (ticket 25).
    """

    name: str
    population: str
    generation: int
    father: str | None = None
    mother: str | None = None
    sampled: bool = True
    deme: str = ""

    def __post_init__(self) -> None:
        self.deme = self.deme or self.population


def _pedigree_plan(settings: dict) -> list[PlannedIndividual]:
    """The pedigree inside each population, parents always before their offspring.

    Per population: full-sib families (two sampled parents and their sampled offspring),
    half-sib pairs (two sampled offspring with the same unsampled father and different
    unsampled mothers), then unrelated founders up to individuals_per_population.
    ASSUMPTION: this design (sampled full-sib parents, paternal half-sibs, founders
    unrelated within the pedigree) is a simple test design, not a model of a real
    breeding population. The numbers of families and pairs are PARAMETERs in the config.
    ASSUMPTION (ticket 08): relatives come from msprime's fixed-pedigree model, so the
    fallback of our own Mendelian code was not needed.
    Sampled individuals are named <population>_01, _02, ...; unsampled parents are named
    <population>_sire<k> and <population>_dam<k>.
    """
    plan = []
    for pop in settings["population_names"]:
        # The names of this population's sampled individuals, handed out in order.
        names = iter(
            [f"{pop}_{k:02d}" for k in range(1, settings["individuals_per_population"] + 1)]
        )

        for _ in range(settings["full_sib_families"]):
            father = PlannedIndividual(next(names), pop, generation=1)
            mother = PlannedIndividual(next(names), pop, generation=1)
            plan += [father, mother]
            for _ in range(settings["offspring_per_family"]):
                plan.append(PlannedIndividual(next(names), pop, 0, father.name, mother.name))
        for k in range(1, settings["half_sib_pairs"] + 1):
            sire = PlannedIndividual(f"{pop}_sire{k}", pop, 1, sampled=False)
            dams = [PlannedIndividual(f"{pop}_dam{k}{x}", pop, 1, sampled=False) for x in "ab"]
            plan += [sire, *dams]
            for dam in dams:
                plan.append(PlannedIndividual(next(names), pop, 0, sire.name, dam.name))
        for name in names:  # the remaining names: unrelated founders
            plan.append(PlannedIndividual(name, pop, generation=0))
    if settings["subdivided_population"]:
        _assign_halves(plan, settings)
    return plan


def _assign_halves(plan: list[PlannedIndividual], settings: dict) -> None:
    """Put the subdivided population's individuals in its two halves (ticket 25; DECISION,
    director, 2026-11-25): every relative and unsampled parent in the first half, then the
    unrelated founders so that the first half holds half of the sampled individuals (rounded
    up) and the second half the rest."""
    pop = settings["subdivided_population"]
    first, second = half_names(pop)
    members = [p for p in plan if p.population == pop]
    founders = [p for p in members if p.sampled and p.generation == 0 and p.father is None]
    # Places left in the first half after the relatives (checked to be 0 or more).
    room = math.ceil(settings["individuals_per_population"] / 2)
    room -= sum(p.sampled for p in members if p not in founders)
    for p in members:
        p.deme = first
    for k, p in enumerate(founders):
        p.deme = first if k < room else second


def _relationships(plan: list[PlannedIndividual]) -> list[dict[str, str]]:
    """Known relationships between sampled individuals, derived from the pedigree plan."""
    sampled = [p for p in plan if p.sampled]
    pairs = []
    for child in sampled:
        for parent in (child.father, child.mother):
            if parent is not None and any(p.name == parent for p in sampled):
                pairs.append({"a": parent, "b": child.name, "relation": "parent-offspring"})
    for i, x in enumerate(sampled):
        for y in sampled[i + 1 :]:
            if x.father is None or y.father is None:
                continue
            shared = len({x.father, x.mother} & {y.father, y.mother})
            if shared == 2:
                pairs.append({"a": x.name, "b": y.name, "relation": "full-sib"})
            elif shared == 1:
                pairs.append({"a": x.name, "b": y.name, "relation": "half-sib"})
    return pairs


def _pedigree_tables(plan: list[PlannedIndividual], settings: dict):
    """Build the pedigree in msprime. Returns (tables, name -> msprime individual id)."""
    builder = msprime.PedigreeBuilder(demography=_demography(settings))
    ids: dict[str, int] = {}
    for p in plan:
        parents = None if p.father is None else [ids[p.father], ids[p.mother]]
        ids[p.name] = builder.add_individual(
            time=p.generation, parents=parents, population=p.deme, is_sample=p.sampled
        )
    return builder.finalise(sequence_length=settings["chromosome_length"]), ids


def _demography(settings: dict) -> msprime.Demography:
    """The populations split at the same time from one ancestral population. A subdivided
    population (ticket 25) splits again, subpopulation_split_generations ago, into two halves.

    ASSUMPTION: a simple split model with constant sizes and no migration.
    ASSUMPTION (ticket 25): each half has the effective size of a whole population
    (population_ne), so the subdivided population is twice as large after its split, and the
    halves drift apart as fast as the populations do.
    """
    subdivided = settings["subdivided_population"]
    halves = half_names(subdivided) if subdivided else []
    # When the halves split as long ago as the populations, they are two of the populations
    # that split at once, and the subdivided population itself is never a population.
    at_once = bool(subdivided) and (
        settings["subpopulation_split_generations"] == settings["split_generations"]
    )
    populations = [n for n in settings["population_names"] if not (at_once and n == subdivided)]
    demography = msprime.Demography()
    demography.add_population(name=ANCESTRAL, initial_size=settings["ancestral_ne"])
    for name in populations + halves:
        demography.add_population(name=name, initial_size=settings["population_ne"])
    demography.add_population_split(
        time=settings["split_generations"],
        derived=populations + (halves if at_once else []),
        ancestral=ANCESTRAL,
    )
    if subdivided and not at_once:
        demography.add_population_split(
            time=settings["subpopulation_split_generations"], derived=halves, ancestral=subdivided
        )
        demography.sort_events()  # msprime needs its events in time order (more recent first)
    return demography


def _simulate_chromosome(settings: dict, plan: list[PlannedIndividual], rng: np.random.Generator):
    """Simulate one chromosome. Returns (tree sequence, positions, REF, ALT, alt counts).

    The tree sequence keeps only the chosen SNPs, so statistics computed on it describe
    the sites that are written to the VCF.
    alt counts: integer array (SNPs x sampled individuals, in plan order) with the true
    number of ALT alleles (0, 1 or 2) of each individual. REF is the ancestral allele.
    """
    pedigree_seed, ancestry_seed, mutation_seed = (
        int(s) for s in rng.integers(1, 2**31 - 1, size=3)
    )
    # Step 1: inheritance through the known pedigree, with recombination.
    tables, ids = _pedigree_tables(plan, settings)
    ts = msprime.sim_ancestry(
        initial_state=tables,
        model="fixed_pedigree",
        recombination_rate=settings["recombination_rate"],
        random_seed=pedigree_seed,
    )
    # Step 2: the founders' ancestry under the population split (coalescent).
    ts = msprime.sim_ancestry(
        initial_state=ts,
        demography=_demography(settings),
        recombination_rate=settings["recombination_rate"],
        random_seed=ancestry_seed,
    )
    ts = msprime.sim_mutations(ts, rate=settings["mutation_rate"], random_seed=mutation_seed)

    # Each sampled individual has two sample nodes (its two chromosome copies). Genotype
    # arrays are indexed by position in ts.samples(), not by node id.
    index_of_node = {node: i for i, node in enumerate(ts.samples())}
    node_pairs = np.array(
        [[index_of_node[n] for n in ts.individual(ids[p.name]).nodes] for p in plan if p.sampled]
    )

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


def _simulate_reads(
    alt_counts: np.ndarray,
    settings: dict,
    rng: np.random.Generator,
    mean=None,
    mixing: tuple[int, int, float] | None = None,
    paralog_rows: np.ndarray | None = None,
):
    """Draw read depths and ALT read counts, then call genotypes from them.

    mean: the mean depth, or one mean per sample (a planted low-depth sample); default
    settings["mean_depth"].
    mixing: (sample column, contaminant column, fraction): that share of the sample's reads
        comes from the contaminant's DNA (planted contamination).
    paralog_rows: sites that are two collapsed copies of a locus; the second copy is fixed
        for ALT and read as often as the first (planted paralogs).
    Returns (depth, alt_reads, called alt counts with -1 for missing), each SNPs x samples.
    """
    mean, size, error = (
        settings["mean_depth"] if mean is None else mean,
        settings["depth_dispersion"],
        settings["sequencing_error_rate"],
    )
    # ASSUMPTION: read depth per genotype follows a negative binomial (overdispersed counts).
    # numpy's negative binomial takes (size, p); p = size / (size + mean) gives that mean.
    if paralog_rows is not None:  # two copies read together: twice the mean depth there
        mean = np.broadcast_to(np.asarray(mean, dtype=float), alt_counts.shape).copy()
        mean[paralog_rows] *= 2
    depth = rng.negative_binomial(size, size / (size + mean), size=alt_counts.shape)

    # Chance that one read shows the ALT allele, for each possible genotype (0, 1, 2 ALT).
    # ASSUMPTION: symmetric errors (a read shows the other allele with probability `error`)
    # and no allelic bias in heterozygotes (each allele 50%).
    p_alt_read = np.array([error, 0.5, 1 - error])
    p_alt = p_alt_read[alt_counts]  # per site and sample
    # ASSUMPTION (contamination model): each read comes from the contaminant's DNA with
    # probability `fraction`, independently; the library's depth is unchanged.
    if mixing is not None:  # contamination: a share of the reads comes from another DNA
        sample, contaminant, fraction = mixing
        p_alt[:, sample] = (1 - fraction) * p_alt[:, sample] + fraction * p_alt[:, contaminant]
    if paralog_rows is not None:  # half the reads come from a copy fixed for ALT
        p_alt[paralog_rows] = 0.5 * p_alt[paralog_rows] + 0.5 * p_alt_read[2]
    alt_reads = rng.binomial(depth, p_alt)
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
    written to the VCF, using only founders (sampled individuals without parents in the
    pedigree), so that relatives do not inflate it. A subdivided population (ticket 25) counts
    as one group (both halves pooled), and one more pair is added: its two halves.

    DECISION (director, 2026-11-21): Hudson et al. (1992), F_ST = 1 - pi_within / pi_between,
    where pi_within is the mean nucleotide diversity of the two groups and pi_between their
    divergence. Both come from tskit (diversity and divergence, site mode). Over
    chromosomes, the averages are combined first and then divided ("ratio of averages",
    as recommended by Bhatia et al. 2013). Not tskit's own Fst statistic, which uses a
    different denominator and gives about half the value.
    """
    names = list(settings["population_names"])
    pairs = list(combinations(range(len(names)), 2))  # every pair of sampling groups
    subdivided = settings["subdivided_population"]
    if subdivided:  # ticket 25: and the pair of the two halves
        names += half_names(subdivided)
        pairs.append((len(names) - 2, len(names) - 1))
    within, between = [], []  # one row per chromosome, one column per pair of groups
    for ts in tree_sequences:
        sets = [
            [n for p in ids for n in _founder_nodes(ts, p)]
            for ids in _group_population_ids(ts, names, subdivided)
        ]
        diversity = ts.diversity(sets, mode="site")
        within.append([(diversity[a] + diversity[b]) / 2 for a, b in pairs])
        between.append(ts.divergence(sets, indexes=pairs, mode="site"))
    fst = 1 - np.mean(within, axis=0) / np.mean(between, axis=0)
    return {f"{names[a]}-{names[b]}": float(v) for (a, b), v in zip(pairs, fst, strict=True)}


def _founder_nodes(ts, population: int) -> list[int]:
    """Sample nodes of one population whose individual has no parents in the pedigree."""
    nodes = []
    for node in ts.samples(population=population):
        parents = ts.individual(ts.node(node).individual).parents
        if all(parent == -1 for parent in parents):  # -1 means "no parent recorded"
            nodes.append(node)
    return nodes


def _group_population_ids(ts, names: list[str], subdivided: str = "") -> list[list[int]]:
    """The tree-sequence population ids of each group, in the order of `names`: one id, or
    for a subdivided population the ids of both halves (its samples live there)."""
    by_name = {pop.metadata["name"]: pop.id for pop in ts.populations()}
    halves = half_names(subdivided) if subdivided else []
    return [
        [by_name[h] for h in halves] if subdivided and name == subdivided else [by_name[name]]
        for name in names
    ]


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

    plan = _pedigree_plan(settings)
    tree_sequences, chroms, positions, refs, alts, alt_counts = [], [], [], [], [], []
    for chromosome in range(1, settings["n_chromosomes"] + 1):
        ts, pos, ref, alt, counts = _simulate_chromosome(settings, plan, rng)
        tree_sequences.append(ts)
        chroms += [str(chromosome)] * len(pos)
        positions.append(pos)
        refs += ref
        alts += alt
        alt_counts.append(counts)
    positions = np.concatenate(positions)
    alt_counts = np.concatenate(alt_counts)

    # Samples: one library (_L1) per sampled individual; replicate individuals get a second
    # library (_L2) with the same true genotypes and independently simulated reads.
    individuals = [p for p in plan if p.sampled]
    replicate_rows = rng.choice(len(individuals), size=settings["replicate_pairs"], replace=False)
    samples, columns, replicates = [], [], []
    for column, person in enumerate(individuals):
        libraries = ["L1", "L2"] if column in replicate_rows else ["L1"]
        for library in libraries:
            samples.append(
                {
                    "sample_id": f"{person.name}_{library}",
                    "individual_id": person.name,
                    "sampling_group": person.population,
                }
            )
            columns.append(column)
        if len(libraries) == 2:
            replicates.append(
                {
                    "individual_id": person.name,
                    "samples": [f"{person.name}_L1", f"{person.name}_L2"],
                }
            )
    # Planted errors (ticket 09), each on its own sample(s), chosen with a separate stream.
    errors = settings["planted_errors"]
    error_rng = plantederrors.error_stream(seed)
    planted, touched = [], set()
    n_per_population = settings["individuals_per_population"]
    if errors["undeclared_duplicate"]:
        planted.append(
            plantederrors.plant_duplicate(samples, columns, n_per_population, touched, error_rng)
        )
    sample_ids = [s["sample_id"] for s in samples]
    alt_counts = alt_counts[:, columns]  # one column per sample (replicates repeat a column)

    mean_depth = None  # the default mean depth for every sample
    if errors["low_depth_mean"] > 0:
        column, record = plantederrors.plant_low_depth(
            samples, errors["low_depth_mean"], touched, error_rng
        )
        mean_depth = np.full(len(samples), settings["mean_depth"])
        mean_depth[column] = errors["low_depth_mean"]
        planted.append(record)
    mixing = None
    if errors["contamination_fraction"] > 0:
        sample, contaminant, record = plantederrors.plant_contamination(
            samples, columns, errors["contamination_fraction"], touched, error_rng
        )
        mixing = (sample, contaminant, errors["contamination_fraction"])
        planted.append(record)
    paralog_rows = None
    if errors["paralog_sites"] > 0:
        paralog_rows, record = plantederrors.plant_paralogs(
            chroms, positions, errors["paralog_sites"], error_rng
        )
        planted.append(record)
    depth, alt_reads, called = _simulate_reads(
        alt_counts, settings, rng, mean_depth, mixing, paralog_rows
    )

    relationships = _relationships(plan)
    columns_to_swap = [depth, alt_reads, called, alt_counts]
    if errors["swap_between_groups"]:
        planted.append(
            plantederrors.plant_swap(False, samples, columns_to_swap, touched, error_rng)
        )
    if errors["swap_within_group"]:
        planted.append(plantederrors.plant_swap(True, samples, columns_to_swap, touched, error_rng))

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

    # Sex is known only for sampled parents (father M, mother F); others are "unknown".
    sex_of = {p.father: "M" for p in plan if p.father} | {p.mother: "F" for p in plan if p.mother}
    for error in planted:  # an undeclared duplicate carries its source individual's sex
        if error["type"] == "undeclared duplicate":
            copy_individual = next(
                s["individual_id"] for s in samples if s["sample_id"] == error["samples"][1]
            )
            sex_of[copy_individual] = sex_of.get(error["true_individual"], "unknown")
    with open(result.sample_sheet, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=["sample_id", "individual_id", "sampling_group", "sex", "batch"]
        )
        writer.writeheader()
        rows = [
            {**s, "sex": sex_of.get(s["individual_id"], "unknown"), "batch": "sim"} for s in samples
        ]
        planted += plantederrors.plant_sheet_errors(
            rows, errors["sheet_errors"], n_per_population, touched, error_rng
        )
        writer.writerows(rows)
    plantederrors.finalise_links(planted, samples, relationships)

    truth = {
        "seed": seed,
        # Without a subdivision, the optional settings are left out, as before ticket 25.
        "config": {
            k: v
            for k, v in settings.items()
            if k not in OPTIONAL_SETTINGS or settings["subdivided_population"]
        },
        "software": {name: metadata.version(name) for name in ("msprime", "tskit", "numpy")},
        "samples": samples,
        "pedigree": [
            {
                "individual_id": p.name,
                "population": p.population,
                "father": p.father,
                "mother": p.mother,
                "sampled": p.sampled,
                # ticket 25: the half of a subdivided population (absent otherwise)
                **({"subpopulation": p.deme} if settings["subdivided_population"] else {}),
            }
            for p in plan
        ],
        "relationships": relationships,
        "replicates": replicates,
        "n_sites": int(len(positions)),
        "true_fst": _true_fst(tree_sequences, settings),
        "fst_method": "Hudson et al. 1992 (1 - pi_within / pi_between) from tskit diversity "
        "and divergence, site mode, ratio of averages over chromosomes",
        "planted_errors": planted,
        "provenance": {
            "config": {"path": str(Path(sim_config).resolve()), "sha256": sha256(Path(sim_config))},
            "git": git_state(),
            "started": started,
            "finished": now(),
        },
    }
    write_text_lf(result.truth, json.dumps(truth, indent=2))
    np.savez_compressed(
        result.true_genotypes, alt_counts=alt_counts, chrom=np.array(chroms), pos=positions
    )
    return result
