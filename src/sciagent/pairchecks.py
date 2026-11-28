"""Pair checks on the retained sites (spec: Pair checks; ticket 06).

KING-robust kinship (PLINK 2) for every pair of samples, sorted into degree bins (T9),
genotype concordance for declared replicates and duplicate-level pairs (T10), and flags:
  a. duplicate (finding): an undeclared pair at duplicate level with concordance >= T10;
  b. replicate discordance (finding): declared replicates below the duplicate bin or T10;
  c. relatives across sampling groups (needs review): a first- or second-degree pair in
     different sampling groups;
  d. extreme kinship pattern (needs review): a sample whose median kinship to the other
     samples of its own sampling group is below T11 (absolute rule), or, when T18 = k > 0,
     below its group's median of these medians minus k x scaled MAD (relative rule, ticket 24);
and three flags so that nothing disappears silently (needs review): declared replicates that
cannot be compared, an undeclared duplicate-level pair with low concordance, and a pair on
fewer than T17 shared sites whose kinship is at duplicate level.
First- and second-degree pairs within a sampling group (or with a sample of unknown group)
are listed, not flagged. No sample is removed.
"""

import math
from dataclasses import dataclass, field
from pathlib import Path
from typing import NamedTuple

import numpy as np

from sciagent.guards import too_few_sites
from sciagent.plink import plink_number, read_plink_table, run_plink2
from sciagent.samplechecks import scaled_mad
from sciagent.samplesheet import SampleRecord

FINDING = "finding"
NEEDS_REVIEW = "needs review"

# STANDARD (Manichaikul et al. 2010; T9): the degree bins, from closest to most distant,
# each with the config key of its lower bound. A pair goes in the first bin whose lower
# bound its kinship reaches; for "duplicate" the kinship must be above the bound (> 0.354),
# for the other bins at or above it, as in Manichaikul et al. (DECISION, director,
# 2026-11-21).
BINS = [
    ("duplicate", "king_duplicate_min"),
    ("first degree", "king_first_degree_min"),
    ("second degree", "king_second_degree_min"),
    ("third degree", "king_third_degree_min"),
]
UNRELATED = "unrelated"
NOT_ASSESSED = "not assessed"  # no finite kinship: no shared sites, or no heterozygous call
DEGREES = [name for name, _ in BINS] + [UNRELATED, NOT_ASSESSED]
CLOSE = ("first degree", "second degree")
BELOW_T17 = "possible duplicate on too few shared sites"


@dataclass
class PairRow:
    """One pair of samples (sample_a comes first in the VCF).

    kinship: KING-robust kinship coefficient (PLINK 2); about 0.5 for the same individual,
        0.25 first degree, 0.125 second degree, 0 or below for unrelated; NaN if PLINK 2
        could not compute it.
    degree: the T9 bin the kinship falls in, or "not assessed".
    concordance: share of identical genotypes among sites where both are called; computed
        only for declared replicates and duplicate-level pairs (None otherwise, or when no
        site is called in both).
    declared_replicates: True if the sample sheet gives both the same individual_id.
    flags: the checks that flagged this pair.
    """

    sample_a: str
    sample_b: str
    kinship: float
    degree: str
    concordance: float | None
    declared_replicates: bool
    flags: list[str] = field(default_factory=list)
    shared_sites: int = 0  # sites where both samples are called (glossary: Shared sites)


@dataclass
class PairFlag:
    """A pair flag, or for the extreme kinship pattern a sample flag (sample_b is "").

    kind: "finding" (an error is likely) or "needs review".
    """

    sample_a: str
    sample_b: str
    check: str
    kind: str
    value: float
    threshold: str
    evidence: str


@dataclass
class PairChecksResult:
    """All pairs, the flags, the listed close relatives and counts per degree.

    status: "assessed", or why the pair checks could not run.
    median_kinship: per sample, the median kinship within its own sampling group (check d).
    kinship_pattern_too_small: groups below T12 individuals, not assessed for check d.
    kinship_pattern_no_spread: with the relative rule (T18 > 0), groups whose medians have no
        spread (scaled MAD 0), not assessed for check d.
    kinship_pattern_too_few_medians: with the relative rule, groups with fewer than T12
        site-statistic samples that have a median kinship, not assessed for check d.
    not_in_a_group: samples without a sampling group, not assessed for checks c and d.
    group_spread: per sampling group of at least T12 individuals, the spread of its
        median kinships (descriptive, whichever rule is used; ticket 26).
    """

    pairs: list[PairRow]
    flags: list[PairFlag]
    listed: list[PairRow]
    degree_counts: dict[str, int]
    status: str = "assessed"
    figure: Path | None = None
    heterozygosity_figure: Path | None = None  # kinship against the lower H_O (ticket 19)
    median_kinship: dict[str, float] = field(default_factory=dict)
    kinship_pattern_too_small: list[str] = field(default_factory=list)
    kinship_pattern_no_spread: list[str] = field(default_factory=list)
    kinship_pattern_too_few_medians: list[str] = field(default_factory=list)
    not_in_a_group: list[str] = field(default_factory=list)
    group_spread: dict[str, "GroupSpread"] = field(default_factory=dict)


def degree_of(kinship: float, t: dict[str, float | int]) -> str:
    """The degree of relationship that a KING kinship value indicates (T9 bins, BINS).
    A kinship that is not a finite number is "not assessed", never "unrelated": PLINK 2 gives
    NaN without shared sites and -inf when the less heterozygous sample has no heterozygous
    call (KING-robust divides by that count; Manichaikul et al. 2010, Eq. 11; ticket 19)."""
    if not math.isfinite(kinship):
        return NOT_ASSESSED
    for name, key in BINS:
        above = kinship > t[key] if name == "duplicate" else kinship >= t[key]
        if above:
            return name
    return UNRELATED


def degree_bounds(degree: str, t: dict[str, float | int]) -> str:
    """The kinship range of a degree bin, as text (T9)."""
    names = [name for name, _ in BINS]
    if degree == NOT_ASSESSED:
        return "kinship not computable, or fewer than T17 shared sites"
    if degree == UNRELATED:
        return f"< {t[BINS[-1][1]]}"
    i = names.index(degree)
    low = t[BINS[i][1]]
    return f"> {low}" if i == 0 else f"{low} to {t[BINS[i - 1][1]]}"


def bin_edges(t: dict[str, float | int]) -> dict[str, float]:
    """Short bin name -> lower bound, for the figure (T9)."""
    short = {
        "duplicate": "duplicate",
        "first degree": "1st",
        "second degree": "2nd",
        "third degree": "3rd",
    }
    return {short[name]: t[key] for name, key in BINS}


def _king_table(plink_vcf: Path, work_dir: Path) -> dict[tuple[str, str], tuple[float, int]]:
    """PLINK 2 --make-king-table on the retained sites: (sample, sample) -> (kinship, shared
    sites). PLINK 2's NSNP column counts the sites where both samples are called."""
    prefix = work_dir / "king"
    run_plink2(["--vcf", str(plink_vcf), "--allow-extra-chr", "--make-king-table"], prefix)
    table = {}
    for row in read_plink_table(prefix.with_suffix(".kin0")):
        table[(row["IID1"], row["IID2"])] = (plink_number(row["KINSHIP"]), int(row["NSNP"]))
    return table


def concordance(genotypes: np.ndarray, a: int, b: int) -> float | None:
    """Share of identical genotypes (ALT counts) at sites where both samples are called.

    genotypes: sites x samples, ALT allele count (0, 1, 2) or -1 for missing.
    None when no site is called in both.
    """
    both = (genotypes[:, a] >= 0) & (genotypes[:, b] >= 0)
    if not both.any():
        return None
    return float((genotypes[both, a] == genotypes[both, b]).mean())


def _pair_flags(
    pair: PairRow,
    group: dict[str, str],
    individual: dict[str, str],
    t: dict[str, float | int],
    het_directions: dict[str, str],
) -> list[PairFlag]:
    """Flags a, b and c, and the three 'nothing silent' flags, for one pair.
    het_directions: see run_pair_checks."""
    a, b, kinship, conc = pair.sample_a, pair.sample_b, pair.kinship, pair.concordance
    evidence = f"KING {kinship:.3f}" + (f", concordance {conc:.3f}" if conc is not None else "")
    min_conc = t["min_replicate_concordance"]  # T10: declared replicates
    # T19 (PARAMETER, DECISION, director, 2026-11-28, ticket 30): an undeclared pair is a
    # duplicate only at a higher concordance; parent-offspring pairs can reach the KING
    # duplicate bin with concordance well below it.
    dup_conc = t["duplicate_min_concordance"]
    duplicate_level = pair.degree == "duplicate"
    matches = duplicate_level and conc is not None and conc >= min_conc
    is_duplicate = duplicate_level and conc is not None and conc >= dup_conc
    flags = []
    if pair.declared_replicates:
        if pair.degree == NOT_ASSESSED or conc is None:
            flags.append(
                PairFlag(
                    a,
                    b,
                    "replicates not comparable",
                    NEEDS_REVIEW,
                    kinship,
                    f"kinship and concordance need at least T17 = {t['min_shared_sites']} "
                    "sites called in both",
                    f"{evidence}; no evidence either way",
                )
            )
        elif not matches:
            flags.append(
                PairFlag(
                    a,
                    b,
                    "replicate discordance",
                    FINDING,
                    kinship,
                    f"declared replicates need KING >= {t['king_duplicate_min']} "
                    f"and concordance >= {min_conc}",
                    f"{evidence}; declared as individual {individual[a]}",
                )
            )
        return flags  # declared replicates are one individual: not relatives (c)
    below_t17 = _duplicate_below_t17(pair, t)
    if below_t17:
        flags.append(below_t17)
    if is_duplicate:
        unsheeted = not individual[a] or not individual[b]
        why = (
            "a sample is not in the sheet" if unsheeted else "the sheet gives different individuals"
        )
        flags.append(
            PairFlag(
                a,
                b,
                "duplicate",
                FINDING,
                kinship,
                f"KING >= {t['king_duplicate_min']} and concordance >= {dup_conc} (T19)",
                f"{evidence}; {why}",
            )
        )
    elif duplicate_level:
        # DECISION (director, 2026-11-28, ticket 30, C3): contamination is offered only when
        # a sample of the pair is flagged as more heterozygous than its group.
        mixed = [s for s in (a, b) if het_directions.get(s) == "more"]
        contamination = "".join(
            f"; or contamination: {s} is more heterozygous than its group" for s in mixed
        )
        flags.append(
            PairFlag(
                a,
                b,
                "duplicate-level pair with low concordance",
                NEEDS_REVIEW,
                kinship,
                f"concordance < {dup_conc} (T19)",
                f"{evidence}; probably close relatives, check against the pedigree" + contamination,
            )
        )
    if pair.degree in CLOSE and group[a] and group[b] and group[a] != group[b]:
        flags.append(
            PairFlag(
                a,
                b,
                "relatives across sampling groups",
                NEEDS_REVIEW,
                kinship,
                f"{pair.degree} ({degree_bounds(pair.degree, t)})",
                f"KING {kinship:.3f}; groups {group[a]} and {group[b]}",
            )
        )
    return flags


def _duplicate_below_t17(pair: PairRow, t: dict[str, float | int]) -> PairFlag | None:
    """A pair on fewer than T17 shared sites is not assessed, but if its kinship is at
    duplicate level it needs review, so that a possible duplicate does not disappear
    (DECISION, director, 2026-11-24). Only the duplicate bin: on few sites, unrelated pairs reach
    the first- and second-degree bins by chance (30 sites: 4 of 18 unrelated pairs at 0.107 to
    0.179), while a duplicate stays near 0.5. Declared replicates get "replicates not
    comparable" instead."""
    t17 = t["min_shared_sites"]
    if pair.shared_sites >= t17 or not math.isfinite(pair.kinship):
        return None
    would_be = degree_of(pair.kinship, t)
    if would_be != "duplicate":
        return None
    return PairFlag(
        pair.sample_a,
        pair.sample_b,
        BELOW_T17,
        NEEDS_REVIEW,
        pair.kinship,
        f"fewer than T17 = {t17} shared sites",
        f"KING {pair.kinship:.3f} would be {would_be} ({degree_bounds(would_be, t)}) but rests "
        f"on {pair.shared_sites} shared sites; too few to assess, check the samples' missingness",
    )


class RelativeLimit(NamedTuple):
    """The relative rule's limit for one sampling group, and the two values it comes from."""

    limit: float
    centre: float  # the group's median of the per-sample median kinships
    scaled_mad: float


class GroupLimit(NamedTuple):
    """Check d's limit for one sampling group, and its text for the flag's threshold column."""

    limit: float
    text: str


class GroupSpread(NamedTuple):
    """The median kinships of one sampling group, described without a threshold
    (ticket 26). A low centre, with many samples below T11, can point to substructure within
    the group (two subpopulations under one label: the Wahlund effect); the spread tends to be
    wider too, but less reliably (evals/results/group_spread_seeds.md)."""

    n_medians: int  # site-statistic samples with a median kinship
    centre: float | None  # their median; None without medians
    scaled_mad: float | None  # their scaled MAD (0 = no spread); None without medians
    n_below_t11: int  # samples of the group (all, not only site-statistic) below T11
    n_samples: int  # samples of the group with a median kinship


def group_spread(
    medians: dict[str, float],
    group: dict[str, str],
    reference: set[str],
    groups: set[str],
    t11: float,
) -> dict[str, GroupSpread]:
    """Per sampling group, the spread of the per-sample median kinships (ticket 26).

    DECISION (director, 2026-11-25): the number of medians, the centre and the scaled MAD
    use the site-statistic samples (`reference`), as the relative limit does, so they match
    the T18 limit in a flag; the number below T11 counts every sample of the group with a
    median, which is what the absolute rule would flag."""
    spread = {}
    for g in sorted(groups):
        in_group = {s: m for s, m in medians.items() if group[s] == g and math.isfinite(m)}
        values = np.array([m for s, m in in_group.items() if s in reference])
        centre = float(np.median(values)) if len(values) else None
        mad = scaled_mad(values, centre) if centre is not None else None
        below = sum(m < t11 for m in in_group.values())
        spread[g] = GroupSpread(len(values), centre, mad, below, len(in_group))
    return spread


def relative_limit(medians: list[float], k: float) -> RelativeLimit | None:
    """The relative rule's limit for one sampling group (T18; ticket 24).

    medians: for each site-statistic sample of the group, its median KING-robust kinship to the
        other site-statistic samples of the group (about 0 in a randomly mating group; lower in
        a group with substructure, and for a sample with low heterozygosity or from elsewhere).
    k: T18, the number of scaled MADs.
    The limit is the median of these medians minus k x their scaled MAD (as T8 does for F_HOM).
    No floor on the scaled MAD (DECISION, director, 2026-11-24). None when the medians have no
    spread (scaled MAD 0) or there are none, so that no outlier can be defined.
    """
    values = np.array([m for m in medians if math.isfinite(m)])
    if len(values) == 0:
        return None
    centre = float(np.median(values))
    spread = scaled_mad(values, centre)
    if spread == 0:
        return None
    return RelativeLimit(centre - k * spread, centre, spread)


def _extreme_kinship_pattern(
    pairs: list[PairRow],
    samples: list[str],
    group: dict[str, str],
    individual: dict[str, str],
    site_stat_samples: list[str],
    t: dict[str, float | int],
    stats: dict[str, tuple[float | None, float | None]] | None = None,
    het_directions: dict[str, str] | None = None,
) -> tuple[dict[str, float], list[PairFlag], list[str], list[str], list[str]]:
    """Check d. DECISION (director, 2026-11-21): a sample's median KING kinship to the
    site-statistic samples of its own sampling group, leaving out its declared replicates
    (kinship across groups is negative from population structure alone). Groups need at least T12
    site-statistic individuals (as for F_HOM). The limit is T11 (absolute rule), or with
    T18 = k > 0 the group's relative limit (relative_limit, over the site-statistic samples'
    medians; ticket 24). Returns (medians, flags, groups too small, groups without spread,
    groups with too few medians)."""
    individuals_in: dict[str, set[str]] = {}
    for s in site_stat_samples:
        if group.get(s):
            individuals_in.setdefault(group[s], set()).add(individual[s])
    groups = {group[s] for s in samples if group[s]}
    large_enough = {g for g in groups if len(individuals_in.get(g, set())) >= t["min_group_size"]}
    # DECISION (director, 2026-11-21): each sample is compared only with the site-statistic
    # samples of its group (one per individual, no failed samples), as for F_HOM.
    reference = set(site_stat_samples)
    within: dict[str, list[float]] = {s: [] for s in samples if group[s] in large_enough}
    for p in pairs:
        same_group = group[p.sample_a] == group[p.sample_b] and group[p.sample_a] in large_enough
        if not same_group or p.declared_replicates or p.degree == NOT_ASSESSED:
            continue  # a not-assessed pair (no value, or below T17) says nothing (2026-11-24)
        if p.sample_b in reference:
            within[p.sample_a].append(p.kinship)
        if p.sample_a in reference:
            within[p.sample_b].append(p.kinship)
    medians = {s: float(np.median(v)) for s, v in within.items() if v}
    limits, no_spread, too_few_medians = _limits(medians, group, reference, large_enough, t)
    flags = [
        PairFlag(
            s,
            "",
            "extreme kinship pattern",
            NEEDS_REVIEW,
            medians[s],
            limits[group[s]].text,
            f"median KING kinship to the {len(within[s])} other samples of group "
            f"{group[s]}{_stats_note(stats, s)}; "
            + _kinship_pattern_causes((het_directions or {}).get(s) == "less"),
        )
        for s in samples
        if s in medians and group[s] in limits and medians[s] < limits[group[s]].limit
    ]
    return medians, flags, sorted(groups - large_enough), no_spread, too_few_medians


def _limits(
    medians: dict[str, float],
    group: dict[str, str],
    reference: set[str],
    groups: set[str],
    t: dict[str, float | int],
) -> tuple[dict[str, GroupLimit], list[str], list[str]]:
    """Per sampling group, the limit of check d: T11 for every group (absolute rule), or with
    T18 = k > 0 the group's relative limit over the medians of its site-statistic samples.
    DECISION (director, 2026-11-24, ticket 24 bug review): the relative limit needs at least
    T12 such medians, as a group needs T12 individuals. Returns (group -> GroupLimit, groups
    whose medians have no spread, groups with fewer than T12 medians)."""
    k = t["extreme_kinship_relative_mads"]
    if k == 0:
        absolute = t["extreme_kinship_median"]
        text = f"median kinship within the group < {absolute}"
        return {g: GroupLimit(absolute, text) for g in groups}, [], []
    limits, no_spread, too_few = {}, [], []
    for g in sorted(groups):
        site_stat_medians = [
            m for s, m in medians.items() if group[s] == g and s in reference and math.isfinite(m)
        ]
        if len(site_stat_medians) < t["min_group_size"]:
            too_few.append(g)
            continue
        relative = relative_limit(site_stat_medians, k)
        if relative is None:
            no_spread.append(g)
            continue
        limits[g] = GroupLimit(
            relative.limit,
            f"median kinship within the group < {relative.limit:.3f} (relative rule, T18: "
            f"k = {k:g}; group median {relative.centre:.3f} - k x scaled MAD "
            f"{relative.scaled_mad:.3f})",
        )
    return limits, no_spread, too_few


# Candidate explanations of the extreme kinship pattern (ASSUMPTION: candidates, not a
# diagnosis). KING-robust divides by the heterozygous calls, so low heterozygosity lowers it.
LOW_HETEROZYGOSITY = (
    "low heterozygosity (inbreeding, or allelic dropout at low depth; KING-robust divides by "
    "the heterozygous calls)"
)
ANOTHER_SOURCE = "a founder from another source population or lineage"
CHANCE = "chance near the threshold"


def _kinship_pattern_causes(less_heterozygous: bool) -> str:
    """The candidate explanations, ordered by evidence (DECISION, director, 2026-11-28,
    ticket 30, C3): low heterozygosity first only when the sample is flagged as less
    heterozygous than its group; otherwise another source first."""
    if less_heterozygous:
        causes = [f"{LOW_HETEROZYGOSITY} (flagged less heterozygous)", ANOTHER_SOURCE, CHANCE]
    else:
        causes = [
            f"{ANOTHER_SOURCE} (not flagged as less heterozygous)",
            LOW_HETEROZYGOSITY,
            CHANCE,
        ]
    return "candidate explanations, by evidence: " + "; ".join(causes)


def _stats_note(stats: dict[str, tuple[float | None, float | None]] | None, s: str) -> str:
    """The sample's H_O and F_HOM for a T11 flag (ticket 20), or nothing if unknown."""
    if not stats or s not in stats:
        return ""
    h_o, f_hom = stats[s]
    parts = [f"{name} {value:.3f}" for name, value in (("H_O", h_o), ("F_HOM", f_hom))
             if value is not None and math.isfinite(value)]  # fmt: skip
    return f" (this sample: {', '.join(parts)})" if parts else ""


def run_pair_checks(
    plink_vcf: Path,
    genotypes: np.ndarray,
    samples: list[str],
    rows: dict[str, SampleRecord],
    site_stat_samples: list[str],
    thresholds: dict[str, float | int],
    work_dir: Path,
    sample_stats: dict[str, tuple[float | None, float | None]] | None = None,
    het_directions: dict[str, str] | None = None,
) -> PairChecksResult:
    """Run the pair checks on the retained sites.

    plink_vcf: the retained sites (variant QC's working copy) for PLINK 2.
    genotypes: the same sites as ALT counts, sites x samples (-1 = missing after the mask).
    samples: VCF order; rows: sample_id -> its first sample-sheet row.
    site_stat_samples: one sample per individual; counts the individuals per group (T12).
    sample_stats: sample -> (H_O, F_HOM), shown in a T11 flag's evidence (ticket 20).
    het_directions: sample -> "more" or "less" heterozygous than its group, for samples
        with a heterozygosity flag; orders the candidate explanations (ticket 30).
    thresholds: uses T9 (king_*_min), T10 (min_replicate_concordance), T11
        (extreme_kinship_median), T12 (min_group_size), T17 (min_shared_sites) and T18
        (extreme_kinship_relative_mads).
    """
    empty_counts = dict.fromkeys(DEGREES, 0)
    if len(samples) < 2:
        return PairChecksResult([], [], [], empty_counts, status="fewer than two samples")
    cannot_run = too_few_sites(len(genotypes), thresholds)
    if cannot_run:  # no sites, or fewer than T13: no kinship or concordance from noise
        return PairChecksResult([], [], [], empty_counts, status=cannot_run)
    t = thresholds
    king = _king_table(plink_vcf, work_dir)
    position = {s: i for i, s in enumerate(samples)}
    individual = {s: (rows[s].individual_id if s in rows else "") for s in samples}
    group = {s: (rows[s].sampling_group if s in rows else "") for s in samples}

    pairs: list[PairRow] = []
    flags: list[PairFlag] = []
    for (s1, s2), (kinship, shared) in king.items():
        a, b = sorted((s1, s2), key=position.get)  # VCF order
        declared = bool(individual[a]) and individual[a] == individual[b]
        # DECISION (director, 2026-11-24): below T17 shared sites the kinship is not assessed.
        degree = degree_of(kinship, t) if shared >= t["min_shared_sites"] else NOT_ASSESSED
        needs_concordance = declared or degree == "duplicate"
        conc = concordance(genotypes, position[a], position[b]) if needs_concordance else None
        pair = PairRow(a, b, kinship, degree, conc, declared, shared_sites=shared)
        pair_flags = _pair_flags(pair, group, individual, t, het_directions or {})
        pair.flags = [f.check for f in pair_flags]
        pairs.append(pair)
        flags += pair_flags

    # Close relatives that are not flagged: within a group, or with a sample of unknown group.
    def not_flagged_across(p: PairRow) -> bool:
        """Same group, or at least one sample without a group (so check c cannot apply)."""
        a, b = group[p.sample_a], group[p.sample_b]
        return a == b or not a or not b

    def third_degree_within(p: PairRow) -> bool:
        """A third-degree pair within one known sampling group (listed, not flagged;
        DECISION, director, 2026-11-24, Q9)."""
        a, b = group[p.sample_a], group[p.sample_b]
        return p.degree == "third degree" and bool(a) and a == b

    listed = [
        p
        for p in pairs
        if not p.declared_replicates
        and ((p.degree in CLOSE and not_flagged_across(p)) or third_degree_within(p))
    ]

    medians, pattern_flags, too_small, no_spread, too_few = _extreme_kinship_pattern(
        pairs,
        samples,
        group,
        individual,
        site_stat_samples,
        t,
        sample_stats,
        het_directions or {},
    )
    flags += pattern_flags
    assessed_groups = {group[s] for s in samples if group[s]} - set(too_small)
    spread = group_spread(
        medians, group, set(site_stat_samples), assessed_groups, t["extreme_kinship_median"]
    )

    def order(name: str) -> int:
        return position.get(name, -1)

    pairs.sort(key=lambda p: (order(p.sample_a), order(p.sample_b)))
    listed.sort(key=lambda p: (order(p.sample_a), order(p.sample_b)))
    flags.sort(key=lambda f: (order(f.sample_a), order(f.sample_b), f.check))
    counts = {d: sum(p.degree == d for p in pairs) for d in DEGREES}
    return PairChecksResult(
        pairs,
        flags,
        listed,
        counts,
        median_kinship=medians,
        kinship_pattern_too_small=too_small,
        kinship_pattern_no_spread=no_spread,
        kinship_pattern_too_few_medians=too_few,
        not_in_a_group=[s for s in samples if not group[s]],
        group_spread=spread,
    )
