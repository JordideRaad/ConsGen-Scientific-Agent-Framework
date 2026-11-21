"""Pair checks on the retained sites (spec: Pair checks; ticket 06).

KING-robust kinship (PLINK 2) for every pair of samples, sorted into degree bins (T9),
genotype concordance for declared replicates and duplicate-level pairs (T10), and four
flags:
  a. duplicate (finding): an undeclared pair at duplicate level with concordance >= T10;
  b. replicate discordance (finding): declared replicates below the duplicate bin or T10;
  c. relatives across sampling groups (needs review): a first- or second-degree pair in
     different sampling groups;
  d. extreme kinship pattern (needs review): a sample whose median kinship to all others
     is below T11.
First- and second-degree pairs within a sampling group are listed, not flagged. No sample
is removed.
"""

from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from sciagent.plink import plink_number, read_plink_table, run_plink2
from sciagent.samplesheet import SampleRecord

FINDING = "finding"
NEEDS_REVIEW = "needs review"
DEGREES = ["duplicate", "first degree", "second degree", "third degree", "unrelated"]


@dataclass
class PairRow:
    """One pair of samples (sample_a comes first in the VCF).

    kinship: KING-robust kinship coefficient (PLINK 2); about 0.5 for the same individual,
        0.25 first degree, 0.125 second degree, 0 or below for unrelated.
    degree: the T9 bin the kinship falls in.
    concordance: share of identical genotypes among sites where both are called; computed
        only for declared replicates and duplicate-level pairs (None otherwise).
    declared_replicates: True if the sample sheet gives both the same individual_id.
    """

    sample_a: str
    sample_b: str
    kinship: float
    degree: str
    concordance: float | None
    declared_replicates: bool


@dataclass
class PairFlag:
    """A pair flag (or, for the extreme kinship pattern, a sample flag: sample_b is "").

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
    """All pairs, the flags, the listed within-group relatives and counts per degree.

    median_kinship: per sample, the median kinship within its own sampling group (check d).
    kinship_pattern_too_small: groups below T12 individuals, not assessed for check d.
    """

    pairs: list[PairRow]
    flags: list[PairFlag]
    listed: list[PairRow]
    degree_counts: dict[str, int]
    status: str = "assessed"
    figure: Path | None = None
    median_kinship: dict[str, float] = field(default_factory=dict)
    kinship_pattern_too_small: list[str] = field(default_factory=list)


def degree_of(kinship: float, t: dict[str, float | int]) -> str:
    """STANDARD (Manichaikul et al. 2010; T9): the degree bin of a KING kinship value."""
    if kinship >= t["king_duplicate_min"]:
        return "duplicate"
    if kinship >= t["king_first_degree_min"]:
        return "first degree"
    if kinship >= t["king_second_degree_min"]:
        return "second degree"
    if kinship >= t["king_third_degree_min"]:
        return "third degree"
    return "unrelated"


def _king_table(plink_vcf: Path, work_dir: Path) -> dict[tuple[str, str], float]:
    """PLINK 2 --make-king-table on the retained sites: (sample, sample) -> kinship."""
    prefix = work_dir / "king"
    run_plink2(["--vcf", str(plink_vcf), "--allow-extra-chr", "--make-king-table"], prefix)
    table = {}
    for row in read_plink_table(prefix.with_suffix(".kin0")):
        table[(row["IID1"], row["IID2"])] = plink_number(row["KINSHIP"])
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


def run_pair_checks(
    plink_vcf: Path,
    genotypes: np.ndarray,
    samples: list[str],
    rows: dict[str, SampleRecord],
    site_stat_samples: list[str],
    thresholds: dict[str, float | int],
    work_dir: Path,
) -> PairChecksResult:
    """Run the pair checks on the retained sites.

    plink_vcf: the retained sites (variant QC's working copy) for PLINK 2.
    genotypes: the same sites as ALT counts, sites x samples (-1 = missing after the mask).
    samples: VCF order; rows: sample_id -> its first sample-sheet row.
    site_stat_samples: one sample per individual; counts the individuals per group (T12).
    thresholds: uses T9 (king_*_min), T10 (min_replicate_concordance), T11
        (extreme_kinship_median) and T12 (min_group_size).
    """
    if len(genotypes) == 0:
        return PairChecksResult([], [], [], dict.fromkeys(DEGREES, 0), status="no retained sites")
    t = thresholds
    king = _king_table(plink_vcf, work_dir)
    index = {s: i for i, s in enumerate(samples)}
    individual = {s: (rows[s].individual_id if s in rows else "") for s in samples}
    group = {s: (rows[s].sampling_group if s in rows else "") for s in samples}

    pairs: list[PairRow] = []
    flags: list[PairFlag] = []
    for (s1, s2), kinship in king.items():
        a, b = sorted((s1, s2), key=index.get)  # VCF order
        declared = bool(individual[a]) and individual[a] == individual[b]
        degree = degree_of(kinship, t)
        conc = (
            concordance(genotypes, index[a], index[b])
            if declared or degree == "duplicate"
            else None
        )
        pairs.append(PairRow(a, b, kinship, degree, conc, declared))

        same = degree == "duplicate" and conc is not None and conc >= t["min_replicate_concordance"]
        evidence = f"KING {kinship:.3f}" + (f", concordance {conc:.3f}" if conc is not None else "")
        if same and not declared:
            flags.append(
                PairFlag(
                    a,
                    b,
                    "duplicate",
                    FINDING,
                    kinship,
                    f"KING >= {t['king_duplicate_min']} and concordance >= "
                    f"{t['min_replicate_concordance']}",
                    f"{evidence}; the sample sheet gives different individuals",
                )
            )
        if declared and not same:
            flags.append(
                PairFlag(
                    a,
                    b,
                    "replicate discordance",
                    FINDING,
                    kinship,
                    f"declared replicates need KING >= {t['king_duplicate_min']} "
                    f"and concordance >= {t['min_replicate_concordance']}",
                    f"{evidence}; declared as individual {individual[a]}",
                )
            )
        close = degree in ("first degree", "second degree")
        if close and not declared and group[a] and group[b] and group[a] != group[b]:
            flags.append(
                PairFlag(
                    a,
                    b,
                    "relatives across sampling groups",
                    NEEDS_REVIEW,
                    kinship,
                    f"{degree} ({degree_bounds(degree, t)})",
                    f"KING {kinship:.3f}; groups {group[a]} and {group[b]}",
                )
            )

    listed = [
        p
        for p in pairs
        if p.degree in ("first degree", "second degree")
        and not p.declared_replicates
        and group[p.sample_a]
        and group[p.sample_a] == group[p.sample_b]
    ]

    # d. Extreme kinship pattern. DECISION (director, 2026-11-21): a sample's median KING
    # kinship to the other samples of its own sampling group, leaving out its declared
    # replicates; kinship across groups is negative from population structure alone.
    # Groups need at least T12 site-statistic individuals (as for F_HOM).
    individuals_in: dict[str, set[str]] = {}
    for s in site_stat_samples:
        if group.get(s):
            individuals_in.setdefault(group[s], set()).add(individual[s])
    groups = {group[s] for s in samples if group[s]}
    large_enough = {g for g in groups if len(individuals_in.get(g, set())) >= t["min_group_size"]}
    within: dict[str, list[float]] = {s: [] for s in samples if group[s] in large_enough}
    for p in pairs:
        same_group = group[p.sample_a] == group[p.sample_b] and group[p.sample_a] in large_enough
        if same_group and not p.declared_replicates and np.isfinite(p.kinship):
            within[p.sample_a].append(p.kinship)
            within[p.sample_b].append(p.kinship)
    median_kinship = {s: float(np.median(v)) for s, v in within.items() if v}
    for sample in samples:
        m = median_kinship.get(sample)
        if m is not None and m < t["extreme_kinship_median"]:
            flags.append(
                PairFlag(
                    sample,
                    "",
                    "extreme kinship pattern",
                    NEEDS_REVIEW,
                    m,
                    f"median kinship within the group < {t['extreme_kinship_median']}",
                    f"median KING kinship to the {len(within[sample])} other samples of group "
                    f"{group[sample]}; can reflect contamination or a sample from another "
                    "population",
                )
            )

    counts = {d: sum(p.degree == d for p in pairs) for d in DEGREES}
    order = {s: i for i, s in enumerate(samples)}
    pairs.sort(key=lambda p: (order[p.sample_a], order[p.sample_b]))
    listed.sort(key=lambda p: (order[p.sample_a], order[p.sample_b]))
    flags.sort(key=lambda f: (order[f.sample_a], order.get(f.sample_b, -1), f.check))
    return PairChecksResult(
        pairs,
        flags,
        listed,
        counts,
        median_kinship=median_kinship,
        kinship_pattern_too_small=sorted(groups - large_enough),
    )


def degree_bounds(degree: str, t: dict[str, float | int]) -> str:
    """The kinship range of a degree bin, as text (T9)."""
    bounds = {
        "duplicate": f">= {t['king_duplicate_min']}",
        "first degree": f"{t['king_first_degree_min']} to {t['king_duplicate_min']}",
        "second degree": f"{t['king_second_degree_min']} to {t['king_first_degree_min']}",
        "third degree": f"{t['king_third_degree_min']} to {t['king_second_degree_min']}",
        "unrelated": f"< {t['king_third_degree_min']}",
    }
    return bounds[degree]
