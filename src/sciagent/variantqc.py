"""Two-stage variant QC (spec: QC procedure; ticket 04).

Stage 1 (all samples): keep biallelic SNPs; set genotypes with low or missing depth to
missing (T1); compute each sample's missingness.
Stage 2 (site statistics): on one sample per individual, leaving out samples with extreme
missingness (T6), remove sites in a fixed order, each counted under the first filter it
fails: site call rate (T3), minor allele frequency (T4), heterozygote excess within each
sampling group (T5) and maximum mean depth (T2).

PLINK 2 computes missingness, call rates, allele frequencies and the HWE exact test (ADR
0001); this module prepares its inputs, reads its outputs and keeps the bookkeeping. No
sample is ever removed: the filtered variant set keeps every sample.
"""

from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from sciagent.errors import QcInputError, ToolRunError
from sciagent.plink import run_plink2
from sciagent.samplesheet import SampleRecord, SampleSheet
from sciagent.vcf import MISSING, VcfData

BASES = {"A", "C", "G", "T"}


@dataclass
class FilterStep:
    """One variant filter: its name, the threshold as text, and the sites it removed."""

    name: str
    threshold: str
    removed: int


@dataclass
class VariantQcResult:
    """The outcome of variant QC.

    n_input, n_retained: sites in the input VCF and sites kept.
    steps: the filters in the order applied (a site is counted under the first it fails).
    retained: one True/False per input site.
    sample_missingness: per sample, the share of biallelic SNPs where its genotype is
        missing after the depth mask (spec step 2), as computed by PLINK 2.
    site_stat_samples: the samples used for site statistics (one per individual).
    left_out_of_site_statistics: sample -> why it was not used (it is still checked).
    hwe_groups: sampling groups large enough to be tested for heterozygote excess.
    filtered_vcf: the retained sites, with masked genotypes, for every sample.
    not_pass_counts: FILTER value -> number of input sites the variant caller marked with
        it (anything other than PASS or '.'). Reported only, not used as a filter.
    """

    n_input: int
    n_retained: int
    steps: list[FilterStep]
    retained: np.ndarray
    sample_missingness: dict[str, float]
    site_stat_samples: list[str]
    left_out_of_site_statistics: dict[str, str] = field(default_factory=dict)
    hwe_groups: list[str] = field(default_factory=list)
    filtered_vcf: Path | None = None
    not_pass_counts: dict[str, int] = field(default_factory=dict)


def _is_biallelic_snp(ref: str, alt: str) -> bool:
    """STANDARD (as PLINK 2 --snps-only just-acgt with --max-alleles 2): one REF base and
    one ALT base, each A, C, G or T."""
    return ref.upper() in BASES and alt.upper() in BASES


def _first_rows(sheet: SampleSheet) -> dict[str, SampleRecord]:
    """sample_id -> its first sheet row. A duplicated row is a sheet finding (section 3);
    variant QC always uses the first, for both the individual and the sampling group."""
    rows: dict[str, SampleRecord] = {}
    for r in sheet.records:
        rows.setdefault(r.sample_id, r)
    return rows


def _choose_site_stat_samples(
    samples: list[str],
    rows: dict[str, SampleRecord],
    missingness: dict[str, float],
    lax_limit: float,
) -> tuple[list[str], dict[str, str]]:
    """Pick the samples for site statistics: in the sheet, missingness at most T6, and one
    sample per individual (DECISION, director, 2026-11-21: the one with the lowest
    missingness; the first in the VCF if tied). Returns (chosen samples, left out)."""
    left_out, best = {}, {}
    for sample in samples:  # VCF order, so ties go to the first sample
        record = rows.get(sample)
        if record is None or not record.individual_id:
            # ASSUMPTION: a sample without a usable sheet row is not used for site
            # statistics, because it cannot be assigned to an individual or group.
            left_out[sample] = "not in the sample sheet with an individual_id"
        elif missingness[sample] > lax_limit:
            left_out[sample] = f"missingness {missingness[sample]:.3f} > {lax_limit}"
        else:
            current = best.get(record.individual_id)
            if current is None or missingness[sample] < missingness[current]:
                best[record.individual_id] = sample
    chosen = set(best.values())
    for sample in samples:
        if sample not in chosen and sample not in left_out:
            individual = rows[sample].individual_id
            left_out[sample] = f"replicate of {individual}; {best[individual]} is used"
    return [s for s in samples if s in chosen], left_out


def _write_vcf(
    path: Path, data: VcfData, sites: np.ndarray, genotypes: np.ndarray, for_plink: bool
) -> None:
    """Write the given sites (row numbers in data) with the given (masked) genotypes, for
    every sample, as GT:DP.

    for_plink=True: a working file for PLINK 2 where each site's ID is "v<row>", so PLINK 2
    output can be matched back to the input even when IDs or positions repeat.
    for_plink=False: the filtered variant set, keeping the input's meta lines (except its
    FORMAT definitions), IDs, QUAL, FILTER and INFO.
    """
    with open(path, "w", encoding="utf-8", newline="\n") as out:
        out.write("##fileformat=VCFv4.2\n")
        if not for_plink:
            for line in data.meta:
                if not line.startswith(("##fileformat=", "##FORMAT=")):
                    out.write(line + "\n")
            out.write("##sciagent=filtered by sciagent variant QC (masked genotypes)\n")
        out.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        out.write('##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">\n')
        out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t")
        out.write("\t".join(data.samples) + "\n")
        for i in sites:
            cells = []
            for j in range(len(data.samples)):
                a, b = genotypes[i, j]
                gt = "./." if a == MISSING else f"{a}/{b}"
                dp = "." if data.depths[i, j] == MISSING else str(data.depths[i, j])
                cells.append(f"{gt}:{dp}")
            if for_plink:
                site_id, qual, filt, info = f"v{i}", ".", ".", "."
            else:
                site_id, qual, filt, info = data.ids[i], data.qual[i], data.filter[i], data.info[i]
            out.write(
                f"{data.chrom[i]}\t{data.pos[i]}\t{site_id}\t{data.ref[i]}\t{data.alt[i]}\t"
                f"{qual}\t{filt}\t{info}\tGT:DP\t" + "\t".join(cells) + "\n"
            )


def _read_plink_table(path: Path) -> list[dict[str, str]]:
    """Read a tab-separated PLINK 2 report (its header line starts with '#')."""
    lines = path.read_text(encoding="utf-8").splitlines()
    header = lines[0].lstrip("#").split("\t")
    return [dict(zip(header, line.split("\t"), strict=True)) for line in lines[1:]]


def _number(text: str) -> float:
    """A PLINK 2 number, or NaN for values such as 'NA' (for example no genotypes)."""
    try:
        return float(text)
    except ValueError:
        return float("nan")


def _row_of(variant_id: str) -> int:
    """The input row of a site in the PLINK 2 working file: "v12" -> 12."""
    return int(variant_id[1:])


def _write_keep_file(path: Path, samples: list[str]) -> Path:
    """Write a PLINK 2 --keep file: the sample names (IIDs) to use, one per line."""
    path.write_text("#IID\n" + "".join(f"{s}\n" for s in samples), encoding="utf-8")
    return path


def _sample_missingness(masked_vcf: Path, work_dir: Path) -> dict[str, float]:
    """PLINK 2 --missing on all samples: per sample, the share of sites missing."""
    run_plink2(["--vcf", str(masked_vcf), "--allow-extra-chr", "--missing", "sample-only"],
               work_dir / "samples")  # fmt: skip
    return {
        row["IID"]: float(row["F_MISS"]) for row in _read_plink_table(work_dir / "samples.smiss")
    }


def _call_rate_and_maf(
    masked_vcf: Path, keep: Path, n_sites: int, work_dir: Path
) -> tuple[np.ndarray, np.ndarray]:
    """PLINK 2 --missing and --freq on the site-statistic samples: per input row, the site
    call rate and the minor allele frequency (0 where PLINK 2 reports no value)."""
    run_plink2(
        ["--vcf", str(masked_vcf), "--allow-extra-chr", "--keep", str(keep),
         "--missing", "variant-only", "--freq"],
        work_dir / "sites",
    )  # fmt: skip
    call_rate, maf = np.zeros(n_sites), np.zeros(n_sites)
    for row in _read_plink_table(work_dir / "sites.vmiss"):
        call_rate[_row_of(row["ID"])] = 1 - float(row["F_MISS"])
    for row in _read_plink_table(work_dir / "sites.afreq"):
        alt_freq = _number(row["ALT_FREQS"])
        if np.isfinite(alt_freq):
            maf[_row_of(row["ID"])] = min(alt_freq, 1 - alt_freq)
    return call_rate, maf


def _heterozygote_excess(
    masked_vcf: Path, members: dict[str, list[str]], groups: list[str], p_limit: float,
    n_sites: int, work_dir: Path,
) -> np.ndarray:  # fmt: skip
    """True for sites with heterozygote excess in any of the given sampling groups.

    DECISION (director, 2026-11-21): PLINK 2's HWE exact test with mid-p (--hardy midp),
    per group, counted only when observed heterozygosity is above expected, as PLINK 2's
    --hwe keep-fewhet does.
    """
    excess = np.zeros(n_sites, dtype=bool)
    for k, group in enumerate(groups, start=1):
        keep = _write_keep_file(work_dir / f"group{k}.txt", members[group])
        prefix = work_dir / f"hwe_group{k}"
        run_plink2(
            ["--vcf", str(masked_vcf), "--allow-extra-chr", "--keep", str(keep), "--hardy", "midp"],
            prefix,
        )
        rows = _read_plink_table(prefix.with_suffix(".hardy"))
        if rows and "MIDP" not in rows[0]:
            raise ToolRunError(f"PLINK 2 --hardy midp output {prefix}.hardy has no MIDP column")
        for row in rows:
            more_hets = _number(row["O(HET_A1)"]) > _number(row["E(HET_A1)"])
            if more_hets and _number(row["MIDP"]) < p_limit:  # NaN is never < p_limit
                excess[_row_of(row["ID"])] = True
    return excess


def _mean_depth(data: VcfData, samples: list[str]) -> np.ndarray:
    """Per site, the mean raw DP over the given samples, including genotypes masked by T1
    (DECISION, director, 2026-11-21). Samples without DP are left out; a site where no
    sample has DP gets NaN (it then has no depth to judge)."""
    columns = [data.samples.index(s) for s in samples]
    depth = data.depths[:, columns].astype(float)
    depth[depth == MISSING] = np.nan
    mean = np.full(len(depth), np.nan)
    has_depth = ~np.isnan(depth).all(axis=1)
    mean[has_depth] = np.nanmean(depth[has_depth], axis=1)
    return mean


def run_variant_qc(
    data: VcfData,
    sheet: SampleSheet,
    thresholds: dict[str, float | int],
    work_dir: Path,
    filtered_vcf: Path,
) -> VariantQcResult:
    """Run both stages of variant QC.

    thresholds: the QC config; this uses T1 (min_genotype_depth), T2
        (max_site_depth_multiplier), T3 (min_site_call_rate), T4 (min_maf), T5
        (het_excess_p), T6 (lax_sample_missingness) and T12 (min_group_size).
    work_dir: folder for PLINK 2 working files (kept, with PLINK 2's logs).
    filtered_vcf: where to write the filtered variant set.
    """
    n_sites = len(data.pos)
    work_dir.mkdir(parents=True, exist_ok=True)

    # Stage 1: biallelic SNPs, depth mask, sample missingness (PLINK 2, all samples).
    biallelic = np.array([_is_biallelic_snp(r, a) for r, a in zip(data.ref, data.alt, strict=True)])
    if not biallelic.any():
        raise QcInputError("the VCF has no biallelic SNPs, so there is nothing to check")
    genotypes = data.genotypes.copy()
    # DECISION (spec review, 2026-11-20): a genotype with DP below T1, or without DP, is
    # set to missing.
    low_depth = (data.depths == MISSING) | (data.depths < thresholds["min_genotype_depth"])
    genotypes[low_depth] = MISSING
    masked_vcf = work_dir / "biallelic_masked.vcf"
    _write_vcf(masked_vcf, data, np.flatnonzero(biallelic), genotypes, for_plink=True)
    missingness = _sample_missingness(masked_vcf, work_dir)

    # Stage 2: site statistics on one sample per individual, without failed samples.
    rows = _first_rows(sheet)
    chosen, left_out = _choose_site_stat_samples(
        data.samples, rows, missingness, thresholds["lax_sample_missingness"]
    )
    if not chosen:
        raise QcInputError(
            "no sample can be used for site statistics (all are missing from the sheet or "
            f"have missingness above {thresholds['lax_sample_missingness']})"
        )
    keep = _write_keep_file(work_dir / "site_stat_samples.txt", chosen)
    call_rate, maf = _call_rate_and_maf(masked_vcf, keep, n_sites, work_dir)

    members: dict[str, list[str]] = {}
    for sample in chosen:
        if rows[sample].sampling_group:
            members.setdefault(rows[sample].sampling_group, []).append(sample)
    # T12 counts the individuals that are actually tested (the site-statistic samples).
    hwe_groups = sorted(g for g, s in members.items() if len(s) >= thresholds["min_group_size"])
    het_excess = _heterozygote_excess(
        masked_vcf, members, hwe_groups, thresholds["het_excess_p"], n_sites, work_dir
    )

    mean_depth = _mean_depth(data, chosen)
    median_depth = float(np.nanmedian(mean_depth[biallelic]))
    depth_limit = thresholds["max_site_depth_multiplier"] * median_depth

    # The filters in order: (name, threshold as text, True where the site fails).
    t = thresholds
    filters = [
        ("site call rate", f"call rate < {t['min_site_call_rate']}",
         call_rate < t["min_site_call_rate"]),
        ("minor allele frequency", f"MAF < {t['min_maf']}", maf < t["min_maf"]),
        ("heterozygote excess", f"mid-p < {t['het_excess_p']} with excess in any tested group",
         het_excess),
        ("maximum mean depth",
         f"mean depth > {t['max_site_depth_multiplier']} x median ({median_depth:.1f})"
         f" = {depth_limit:.1f}",
         mean_depth > depth_limit),  # NaN (no depth) is never > the limit
    ]  # fmt: skip
    steps = [FilterStep("not a biallelic SNP", "REF and ALT one base each (A, C, G, T)",
                        int((~biallelic).sum()))]  # fmt: skip
    remaining = biallelic.copy()  # sites still in the set
    for name, threshold, fails in filters:
        removed_here = remaining & fails  # counted here only if no earlier filter removed it
        steps.append(FilterStep(name, threshold, int(removed_here.sum())))
        remaining = remaining & ~fails

    _write_vcf(filtered_vcf, data, np.flatnonzero(remaining), genotypes, for_plink=False)
    # DECISION (director, 2026-11-21): keep PLINK 2's logs, delete the large working VCF
    # (it can be regenerated from the input and the config).
    masked_vcf.unlink()

    # DECISION (director, 2026-11-21): the input FILTER column is reported, not used.
    not_pass = Counter(value for value in data.filter if value not in ("PASS", "."))
    return VariantQcResult(
        n_input=n_sites,
        n_retained=int(remaining.sum()),
        steps=steps,
        retained=remaining,
        sample_missingness=missingness,
        site_stat_samples=chosen,
        left_out_of_site_statistics=left_out,
        hwe_groups=hwe_groups,
        filtered_vcf=filtered_vcf,
        not_pass_counts=dict(sorted(not_pass.items())),
    )
