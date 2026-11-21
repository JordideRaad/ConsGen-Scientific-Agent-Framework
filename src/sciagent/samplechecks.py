"""Sample checks on the retained sites (spec step 4; ticket 05): missingness, mean depth
and heterozygosity per sample, with flags.

Every flag shows the sample, the check, the value, the threshold and the evidence. A flag
is information for the director: no sample is removed.
"""

from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from sciagent.plink import plink_number, read_plink_table, run_plink2, write_keep_file
from sciagent.samplesheet import SampleRecord
from sciagent.vcf import MISSING, read_vcf

# STANDARD: the scaled median absolute deviation (MAD x 1.4826) equals the standard deviation
# for normally distributed data, so "median +/- 3 scaled MAD" is the robust version of the
# "mean +/- 3 SD" rule (Leys et al. 2013, J Exp Soc Psychol 49:764; DECISION, director,
# 2026-11-21).
MAD_SCALE = 1.4826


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
    het_f: PLINK 2's method-of-moments inbreeding coefficient F, against the allele
        frequencies of the sample's own sampling group. Negative = more heterozygous than
        expected, positive = less. None when the check could not run (see het_status).
    """

    sample: str
    group: str
    missingness: float
    mean_depth: float
    het_f: float | None
    het_status: str


@dataclass
class SampleChecksResult:
    """All sample checks: one row per sample, the flags, and which groups were assessed."""

    rows: list[SampleRow]
    flags: list[SampleFlag]
    groups_assessed: list[str]
    groups_too_small: list[str]
    figures: list[Path] = field(default_factory=list)


def _missingness(plink_vcf: Path, work_dir: Path) -> dict[str, float]:
    """PLINK 2 --missing on the retained sites, all samples."""
    prefix = work_dir / "retained_samples"
    run_plink2(["--vcf", str(plink_vcf), "--allow-extra-chr", "--missing", "sample-only"], prefix)
    return {r["IID"]: float(r["F_MISS"]) for r in read_plink_table(prefix.with_suffix(".smiss"))}


def _mean_depth(plink_vcf: Path) -> dict[str, float]:
    """Mean raw DP per sample over the retained sites, leaving out genotypes without DP
    (DECISION, director, 2026-11-21: the same basis as T2)."""
    data = read_vcf(plink_vcf)
    depth = data.depths.astype(float)
    depth[depth == MISSING] = np.nan
    means = {}
    for j, sample in enumerate(data.samples):
        known = depth[:, j][~np.isnan(depth[:, j])]
        means[sample] = float(known.mean()) if len(known) else float("nan")
    return means


def _group_f(
    plink_vcf: Path, frequency_samples: list[str], all_samples: list[str], prefix: Path
) -> dict[str, float]:
    """F for all_samples, against allele frequencies from frequency_samples.

    DECISION (director, 2026-11-21): PLINK 2 --het with --read-freq (frequencies from the
    group's site-statistic samples, one per individual), without the small-sample
    correction, so that every sample of the group, including replicates and samples left
    out of site statistics, gets an F value.
    """
    keep_freq = write_keep_file(prefix.with_name(prefix.name + "_freq.txt"), frequency_samples)
    run_plink2(
        ["--vcf", str(plink_vcf), "--allow-extra-chr", "--keep", str(keep_freq), "--freq"],
        prefix.with_name(prefix.name + "_freq"),
    )
    keep_all = write_keep_file(prefix.with_name(prefix.name + "_all.txt"), all_samples)
    run_plink2(
        ["--vcf", str(plink_vcf), "--allow-extra-chr", "--keep", str(keep_all),
         "--read-freq", str(prefix.with_name(prefix.name + "_freq.afreq")), "--het"],
        prefix,
    )  # fmt: skip
    return {r["IID"]: plink_number(r["F"]) for r in read_plink_table(prefix.with_suffix(".het"))}


def _outlier_flags(f_values: dict[str, float], mads: float, group: str) -> list[SampleFlag]:
    """Flag F values outside median +/- mads x scaled MAD within one sampling group (T8)."""
    values = np.array([v for v in f_values.values() if np.isfinite(v)])
    if len(values) == 0:
        return []
    median = float(np.median(values))
    scaled_mad = MAD_SCALE * float(np.median(np.abs(values - median)))
    if scaled_mad == 0:
        return []  # no spread at all: an outlier cannot be defined (reported as such)
    low, high = median - mads * scaled_mad, median + mads * scaled_mad
    flags = []
    for sample, f in f_values.items():
        if not np.isfinite(f) or low <= f <= high:
            continue
        direction = (
            "more heterozygous than its group (F below the group range)"
            if f < low
            else "less heterozygous than its group (F above the group range)"
        )
        flags.append(
            SampleFlag(
                sample,
                "heterozygosity",
                f,
                f"outside {low:.3f} to {high:.3f}",
                f"{direction}; group {group}: median F {median:.3f}, scaled MAD {scaled_mad:.3f}",
            )
        )
    return flags


def run_sample_checks(
    plink_vcf: Path,
    rows: dict[str, SampleRecord],
    site_stat_samples: list[str],
    thresholds: dict[str, float | int],
    work_dir: Path,
    samples: list[str],
    n_retained: int,
) -> SampleChecksResult:
    """Run the sample checks on the retained sites.

    plink_vcf: the retained sites, masked genotypes (variant QC's working copy).
    rows: sample_id -> its first sample-sheet row.
    site_stat_samples: the samples used for site statistics (one per individual); their
        group's allele frequencies are the reference for F.
    thresholds: uses T7 (max_sample_missingness), T8 (het_outlier_mads) and T12
        (min_group_size, counted in site-statistic individuals, as for heterozygote excess).
    samples: all sample names (VCF order); n_retained: number of retained sites.
    """
    if n_retained == 0:
        # Nothing to check: every sample gets no values, and the report says why.
        nan = float("nan")
        table = [
            SampleRow(s, rows[s].sampling_group if s in rows else "", nan, nan, None,
                      "no retained sites")
            for s in samples
        ]  # fmt: skip
        return SampleChecksResult(table, [], [], [])
    missingness = _missingness(plink_vcf, work_dir)
    mean_depth = _mean_depth(plink_vcf)

    # Sampling groups: all samples of the group, and its site-statistic samples.
    members: dict[str, list[str]] = {}
    reference: dict[str, list[str]] = {}
    for sample in samples:
        group = rows[sample].sampling_group if sample in rows else ""
        if group:
            members.setdefault(group, []).append(sample)
            if sample in site_stat_samples:
                reference.setdefault(group, []).append(sample)
    assessed = sorted(
        g for g in members if len(reference.get(g, [])) >= thresholds["min_group_size"]
    )
    too_small = sorted(g for g in members if g not in assessed)

    f_value: dict[str, float] = {}
    flags: list[SampleFlag] = []
    for k, group in enumerate(assessed, start=1):
        group_f = _group_f(plink_vcf, reference[group], members[group], work_dir / f"het_group{k}")
        f_value.update(group_f)
        flags += _outlier_flags(group_f, thresholds["het_outlier_mads"], group)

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

    table = []
    for sample in samples:
        group = rows[sample].sampling_group if sample in rows else ""
        if not group:
            status, f = "no sampling group", None
        elif group in too_small:
            status, f = "too small to assess", None
        else:
            status, f = "assessed", f_value.get(sample)
        table.append(SampleRow(sample, group, missingness[sample], mean_depth[sample], f, status))
    order = {s: i for i, s in enumerate(samples)}
    flags.sort(key=lambda flag: (order[flag.sample], flag.check))
    return SampleChecksResult(table, flags, assessed, too_small)
