"""Sample checks on the retained sites (spec step 4; ticket 05): missingness, mean depth
and heterozygosity per sample, with flags.

Every flag shows the sample, the check, the value, the threshold and the evidence. A flag
is information for the director: no sample is removed.
"""

import math
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from sciagent.guards import too_few_sites
from sciagent.plink import plink_number, read_plink_table, run_plink2, write_keep_file
from sciagent.samplesheet import SampleRecord
from sciagent.vcf import MISSING

# STANDARD: the scaled median absolute deviation (MAD x 1.4826) equals the standard deviation
# for normally distributed data, so "median +/- 3 scaled MAD" is the robust version of the
# "mean +/- 3 SD" rule (Leys et al. 2013, J Exp Soc Psychol 49:764; DECISION, director,
# 2026-11-21).
MAD_SCALE = 1.4826

# Status of a sample's heterozygosity check (shown in the report).
ASSESSED = "assessed"
NO_GROUP = "no sampling group"
TOO_SMALL = "too small to assess"
NO_SPREAD = "no spread in F: cannot assess"


@dataclass
class SampleFlag:
    """One flag: which sample, which check, the value, the threshold and the evidence."""

    sample: str
    check: str
    value: float
    threshold: str
    evidence: str


@dataclass
class SampleRow:
    """The sample checks for one sample (on the retained sites).

    missingness: share of retained sites where the genotype is missing (after the depth mask).
    mean_depth: mean raw DP over the retained sites where DP is known (NaN if none).
    het_f: F_HOM (glossary), PLINK 2's method-of-moments F, against the allele
        frequencies of the sample's own sampling group. Negative = more heterozygous than
        expected, positive = less. None when the check could not run (see het_status).
    obs_het: observed heterozygosity H_O (glossary): the share of the sample's called retained
        sites that are heterozygous; not compared with any group (ticket 19). None when the
        checks could not run, NaN when the sample has no called site.
    """

    sample: str
    group: str
    missingness: float
    mean_depth: float
    het_f: float | None
    het_status: str
    obs_het: float | None = None


@dataclass
class SampleChecksResult:
    """All sample checks: one row per sample, the flags, and the groups by outcome.

    groups_assessed: groups whose samples were checked for heterozygosity outliers.
    groups_too_small: groups with fewer than T12 site-statistic individuals.
    groups_no_spread: groups where F_HOM has no spread (scaled MAD 0), so no outlier can be
        defined; reported, never treated as a pass.
    figures: the heterozygosity and depth figures, once drawn.
    """

    rows: list[SampleRow]
    flags: list[SampleFlag]
    groups_assessed: list[str]
    groups_too_small: list[str]
    groups_no_spread: list[str] = field(default_factory=list)
    figures: list[Path] = field(default_factory=list)


def _missingness(plink_vcf: Path, work_dir: Path) -> dict[str, float]:
    """PLINK 2 --missing on the retained sites, all samples."""
    prefix = work_dir / "retained_samples"
    run_plink2(["--vcf", str(plink_vcf), "--allow-extra-chr", "--missing", "sample-only"], prefix)
    return {r["IID"]: float(r["F_MISS"]) for r in read_plink_table(prefix.with_suffix(".smiss"))}


def _mean_depth(depths: np.ndarray, samples: list[str]) -> dict[str, float]:
    """Mean raw DP per sample over the retained sites, leaving out genotypes without DP
    (DECISION, director, 2026-11-21: the same basis as T2). depths: sites x samples."""
    means = {}
    for j, sample in enumerate(samples):
        known = depths[:, j][depths[:, j] != MISSING]
        means[sample] = float(known.mean()) if len(known) else math.nan
    return means


def _next_to(prefix: Path, suffix: str) -> Path:
    """A file next to a PLINK 2 output prefix: work/het_group1 + "_freq" -> work/het_group1_freq."""
    return prefix.with_name(prefix.name + suffix)


def _group_f(
    plink_vcf: Path, frequency_samples: list[str], all_samples: list[str], prefix: Path
) -> dict[str, float]:
    """F for all_samples, against allele frequencies from frequency_samples.

    DECISION (director, 2026-11-21): PLINK 2 --het with --read-freq (frequencies from the
    group's site-statistic samples, one per individual), without the small-sample
    correction, so that every sample of the group, including replicates and samples left
    out of site statistics, gets an F value.
    """
    freq_keep = write_keep_file(_next_to(prefix, "_freq.txt"), frequency_samples)
    run_plink2(
        ["--vcf", str(plink_vcf), "--allow-extra-chr", "--keep", str(freq_keep), "--freq"],
        _next_to(prefix, "_freq"),
    )
    all_keep = write_keep_file(_next_to(prefix, "_all.txt"), all_samples)
    frequencies = f"{_next_to(prefix, '_freq')}.afreq"
    run_plink2(
        ["--vcf", str(plink_vcf), "--allow-extra-chr", "--keep", str(all_keep),
         "--read-freq", frequencies, "--het"],
        prefix,
    )  # fmt: skip
    return {r["IID"]: plink_number(r["F"]) for r in read_plink_table(prefix.with_suffix(".het"))}


def _outlier_flags(
    f_values: dict[str, float], pool: list[str], mads: float, group: str, floor: float = 0.0
) -> list[SampleFlag] | None:
    """Flag F values outside median +/- mads x scaled MAD of the pool (T8).

    pool: the samples whose F values define the group's median and spread.
    floor: the smallest scaled MAD used (PARAMETER, DECISION, director, 2026-11-22): where
        the group's scaled MAD is below it, the floor sets the range instead; 0 = no floor.
    Returns None when the pool's F has no spread (scaled MAD 0, or no finite values) and
    there is no floor, so that no outlier can be defined.
    """
    values = np.array([f_values[s] for s in pool if np.isfinite(f_values.get(s, math.nan))])
    if len(values) == 0:
        return None
    median = float(np.median(values))
    scaled_mad = MAD_SCALE * float(np.median(np.abs(values - median)))
    spread = max(scaled_mad, floor)
    if spread == 0:
        return None
    low, high = median - mads * spread, median + mads * spread
    floor_note = f" (floor {floor:g} used)" if spread > scaled_mad else ""
    flags = []
    for sample, f in f_values.items():
        if not np.isfinite(f) or low <= f <= high:
            continue
        direction = (
            "more heterozygous than its group (F_HOM below the group range)"
            if f < low
            else "less heterozygous than its group (F_HOM above the group range)"
        )
        flags.append(
            SampleFlag(
                sample,
                HETEROZYGOSITY_CHECK,
                f,
                f"outside {low:.3f} to {high:.3f}",
                f"{direction}; group {group}: median F_HOM {median:.3f}, "
                f"scaled MAD {scaled_mad:.3f}{floor_note}",
            )
        )
    return flags


HETEROZYGOSITY_CHECK = "heterozygosity"  # the check name of a heterozygosity flag


def less_heterozygous(a: SampleRow, b: SampleRow) -> SampleRow | None:
    """Of two samples, the one with the lower observed heterozygosity (H_O). A missing or
    undefined H_O never counts as lower, so the answer does not depend on which sample comes
    first; None when neither has one (ticket 19)."""
    known = [s for s in (a, b) if s.obs_het is not None and math.isfinite(s.obs_het)]
    return min(known, key=lambda s: s.obs_het) if known else None


def same_group(a: SampleRow, b: SampleRow) -> str:
    """ "yes" or "no" when both samples have a sampling group; "unknown" when either has none
    (a sample without a usable sheet row), so such a pair is neither within nor across."""
    if not a.group or not b.group:
        return "unknown"
    return "yes" if a.group == b.group else "no"


def _observed_heterozygosity(genotypes: np.ndarray | None, samples: list[str]) -> dict[str, float]:
    """H_O per sample: heterozygous calls / called sites, over the retained sites (ticket 19;
    STANDARD: a direct count, glossary "Observed heterozygosity"). A heterozygous call is an
    ALT allele count of 1 (variant QC keeps only biallelic SNPs). Empty when no genotypes are
    given."""
    if genotypes is None:
        return {}
    called = (genotypes >= 0).sum(axis=0)
    heterozygous = (genotypes == 1).sum(axis=0)
    with np.errstate(invalid="ignore", divide="ignore"):
        share = np.where(called > 0, heterozygous / np.maximum(called, 1), np.nan)
    return {s: float(share[k]) for k, s in enumerate(samples)}


def run_sample_checks(
    plink_vcf: Path,
    depths: np.ndarray,
    samples: list[str],
    rows: dict[str, SampleRecord],
    site_stat_samples: list[str],
    thresholds: dict[str, float | int],
    work_dir: Path,
    genotypes: np.ndarray | None = None,
) -> SampleChecksResult:
    """Run the sample checks on the retained sites.

    plink_vcf: the retained sites, masked genotypes (variant QC's working copy).
    depths: raw DP of the retained sites (sites x samples, -1 = no DP); samples: VCF order.
    genotypes: the retained sites' masked genotypes as ALT allele counts (sites x samples,
        -1 = missing), for the observed heterozygosity H_O (ticket 19).
    rows: sample_id -> its first sample-sheet row.
    site_stat_samples: the samples used for site statistics (one per individual); their
        group's allele frequencies are the reference for F.
    thresholds: uses T7 (max_sample_missingness), T8 (het_outlier_mads and its floor
        het_outlier_min_scaled_mad) and T12
        (min_group_size, counted in site-statistic individuals, as for heterozygote excess).
    """
    group_of = {s: (rows[s].sampling_group if s in rows else "") for s in samples}
    cannot_run = too_few_sites(len(depths), thresholds)
    if cannot_run:
        # Nothing to check, or too few sites (T13): no values, no flags; the report says why.
        table = [SampleRow(s, group_of[s], math.nan, math.nan, None, cannot_run) for s in samples]
        return SampleChecksResult(table, [], [], [])

    missingness = _missingness(plink_vcf, work_dir)
    mean_depth = _mean_depth(depths, samples)
    obs_het = _observed_heterozygosity(genotypes, samples)

    # Sampling groups: all samples of the group, and its site-statistic samples.
    members: dict[str, list[str]] = {}
    reference: dict[str, list[str]] = {}
    for sample in samples:
        group = group_of[sample]
        if group:
            members.setdefault(group, []).append(sample)
            if sample in site_stat_samples:
                reference.setdefault(group, []).append(sample)
    large_enough = sorted(
        g for g in members if len(reference.get(g, [])) >= thresholds["min_group_size"]
    )
    too_small = sorted(g for g in members if g not in large_enough)

    f_value: dict[str, float] = {}
    flags: list[SampleFlag] = []
    assessed, no_spread = [], []
    for k, group in enumerate(large_enough, start=1):
        group_f = _group_f(plink_vcf, reference[group], members[group], work_dir / f"het_group{k}")
        f_value.update(group_f)
        # DECISION (director, 2026-11-21): the group's median and spread come from its
        # site-statistic samples (one per individual); every sample is tested against them.
        group_flags = _outlier_flags(
            group_f,
            reference[group],
            thresholds["het_outlier_mads"],
            group,
            floor=thresholds["het_outlier_min_scaled_mad"],
        )
        if group_flags is None:
            no_spread.append(group)
        else:
            assessed.append(group)
            flags += group_flags

    limit = thresholds["max_sample_missingness"]
    for sample in samples:
        if missingness[sample] > limit:
            flags.append(
                SampleFlag(
                    sample,
                    "missingness",
                    missingness[sample],
                    f"> {limit}",
                    f"{missingness[sample]:.1%} of retained sites missing after the depth mask",
                )
            )

    status_of_group = {g: ASSESSED for g in assessed} | {g: NO_SPREAD for g in no_spread}
    status_of_group |= {g: TOO_SMALL for g in too_small}
    table = []
    for sample in samples:
        status = status_of_group.get(group_of[sample], NO_GROUP)
        f = f_value.get(sample) if status in (ASSESSED, NO_SPREAD) else None
        table.append(
            SampleRow(
                sample,
                group_of[sample],
                missingness[sample],
                mean_depth[sample],
                f,
                status,
                obs_het.get(sample),
            )
        )
    order = {s: i for i, s in enumerate(samples)}
    flags.sort(key=lambda flag: (order[flag.sample], flag.check))
    return SampleChecksResult(table, flags, assessed, too_small, no_spread)
