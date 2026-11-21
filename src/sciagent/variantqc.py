"""Two-stage variant QC (spec: QC procedure; ticket 04).

Stage 1 (all samples): keep biallelic SNPs; set genotypes with low or missing depth to
missing (T1); compute each sample's missingness.
Stage 2 (site statistics): on one sample per individual, leaving out samples with extreme
missingness (T6), remove sites in a fixed order, each counted under the first filter it
fails: site call rate (T3), minor allele frequency (T4), heterozygote excess within each
sampling group (T5) and maximum mean depth (T2).

PLINK 2 computes call rates, allele frequencies and the HWE exact test (ADR 0001); this
module prepares its inputs, reads its outputs and keeps the bookkeeping. No sample is
ever removed: the filtered variant set keeps every sample.
"""

from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from sciagent.errors import QcInputError
from sciagent.plink import run_plink2
from sciagent.samplesheet import SampleSheet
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
        missing after the depth mask (spec step 2).
    site_stat_samples: the samples used for site statistics (one per individual).
    left_out_of_site_statistics: sample -> why it was not used (it is still checked).
    hwe_groups: sampling groups large enough to be tested for heterozygote excess.
    filtered_vcf: the retained sites, with masked genotypes, for every sample.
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


def _is_biallelic_snp(ref: str, alt: str) -> bool:
    """STANDARD: one REF base and one ALT base, each A, C, G or T."""
    return ref.upper() in BASES and alt.upper() in BASES


def _choose_site_stat_samples(
    data: VcfData, sheet: SampleSheet, missingness: dict[str, float], lax_limit: float
) -> tuple[list[str], dict[str, str]]:
    """Pick the samples for site statistics: in the sheet, missingness at most T6, and one
    sample per individual (DECISION, director, 2026-11-21: the one with the lowest
    missingness; the first in the VCF if tied). Returns (chosen samples, left out)."""
    row_of = {}
    for r in sheet.records:
        row_of.setdefault(r.sample_id, r)  # a duplicated row is a sheet finding; use the first
    left_out, best = {}, {}
    for sample in data.samples:  # VCF order, so ties go to the first sample
        record = row_of.get(sample)
        if record is None or not record.individual_id:
            # ASSUMPTION: a sample without a usable sheet row is not used for site
            # statistics, because it cannot be assigned to an individual or group.
            left_out[sample] = "not in the sample sheet with an individual_id"
            continue
        if missingness[sample] > lax_limit:
            left_out[sample] = f"missingness {missingness[sample]:.3f} > {lax_limit}"
            continue
        current = best.get(record.individual_id)
        if current is None or missingness[sample] < missingness[current]:
            best[record.individual_id] = sample
    chosen = set(best.values())
    for sample in data.samples:
        record = row_of.get(sample)
        if sample not in chosen and sample not in left_out:
            left_out[sample] = (
                f"replicate of {record.individual_id}; {best[record.individual_id]} is used"
            )
    return [s for s in data.samples if s in chosen], left_out


def _write_vcf(path: Path, data: VcfData, sites: np.ndarray, genotypes: np.ndarray) -> None:
    """Write the given sites (indices into data) with the given (masked) genotypes.

    Each site's ID is "v<index>" (its row in the input VCF), so PLINK 2 output can be
    matched back to the input even when positions repeat.
    """
    with open(path, "w", encoding="utf-8", newline="\n") as out:
        out.write("##fileformat=VCFv4.2\n")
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
            out.write(
                f"{data.chrom[i]}\t{data.pos[i]}\tv{i}\t{data.ref[i]}\t{data.alt[i]}\t.\tPASS\t.\t"
                "GT:DP\t" + "\t".join(cells) + "\n"
            )


def _read_plink_table(path: Path) -> list[dict[str, str]]:
    """Read a tab-separated PLINK 2 report (header line starts with '#')."""
    lines = path.read_text(encoding="utf-8").splitlines()
    header = lines[0].lstrip("#").split("\t")
    return [dict(zip(header, line.split("\t"), strict=True)) for line in lines[1:]]


def _write_keep_file(path: Path, samples: list[str]) -> Path:
    path.write_text("#IID\n" + "".join(f"{s}\n" for s in samples), encoding="utf-8")
    return path


def run_variant_qc(
    data: VcfData,
    sheet: SampleSheet,
    thresholds: dict[str, float | int],
    work_dir: Path,
    filtered_vcf: Path,
) -> VariantQcResult:
    """Run both stages of variant QC. PLINK 2 working files go into work_dir."""
    t = thresholds
    n_input = len(data.pos)
    work_dir.mkdir(parents=True, exist_ok=True)

    # Stage 1: biallelic SNPs, depth mask, sample missingness.
    biallelic = np.array([_is_biallelic_snp(r, a) for r, a in zip(data.ref, data.alt, strict=True)])
    if not biallelic.any():
        raise QcInputError("the VCF has no biallelic SNPs, so there is nothing to check")
    genotypes = data.genotypes.copy()
    # DECISION (spec review, 2026-11-20): a genotype with DP below T1, or without DP, is
    # set to missing.
    low_depth = (data.depths == MISSING) | (data.depths < t["min_genotype_depth"])
    genotypes[low_depth] = MISSING
    missing = genotypes[:, :, 0] == MISSING
    missingness = dict(zip(data.samples, missing[biallelic].mean(axis=0).tolist(), strict=True))

    # Stage 2: site statistics on one sample per individual, without failed samples.
    chosen, left_out = _choose_site_stat_samples(
        data, sheet, missingness, t["lax_sample_missingness"]
    )
    if not chosen:
        raise QcInputError(
            "no sample can be used for site statistics (all are missing from the sheet or "
            f"have missingness above {t['lax_sample_missingness']})"
        )
    candidate_sites = np.flatnonzero(biallelic)
    masked_vcf = work_dir / "biallelic_masked.vcf"
    _write_vcf(masked_vcf, data, candidate_sites, genotypes)
    keep_all = _write_keep_file(work_dir / "site_stat_samples.txt", chosen)
    base = ["--vcf", str(masked_vcf), "--allow-extra-chr", "--keep", str(keep_all)]
    run_plink2([*base, "--missing", "variant-only", "--freq"], work_dir / "all")

    def index_of(variant_id: str) -> int:
        return int(variant_id[1:])  # "v12" -> 12

    call_rate = np.zeros(n_input)
    for row in _read_plink_table(work_dir / "all.vmiss"):
        call_rate[index_of(row["ID"])] = 1 - float(row["F_MISS"])
    maf = np.zeros(n_input)
    for row in _read_plink_table(work_dir / "all.afreq"):
        alt_freq = float(row["ALT_FREQS"])
        maf[index_of(row["ID"])] = min(alt_freq, 1 - alt_freq) if np.isfinite(alt_freq) else 0.0

    # Heterozygote excess per sampling group of at least T12 individuals (DECISION,
    # director, 2026-11-21: PLINK 2's exact test with mid-p, counted only when observed
    # heterozygosity is above expected, as PLINK 2's --hwe keep-fewhet does).
    group_of = {r.sample_id: r.sampling_group for r in sheet.records}
    members: dict[str, list[str]] = {}
    for sample in chosen:
        if group_of.get(sample):
            members.setdefault(group_of[sample], []).append(sample)
    hwe_groups = sorted(g for g, s in members.items() if len(s) >= t["min_group_size"])
    het_excess = np.zeros(n_input, dtype=bool)
    for k, group in enumerate(hwe_groups, start=1):
        keep = _write_keep_file(work_dir / f"group{k}.txt", members[group])
        run_plink2(
            ["--vcf", str(masked_vcf), "--allow-extra-chr", "--keep", str(keep), "--hardy", "midp"],
            work_dir / f"hwe_group{k}",
        )
        for row in _read_plink_table(work_dir / f"hwe_group{k}.hardy"):
            p_value = float(row.get("MIDP", row.get("P", "nan")))
            excess = float(row["O(HET_A1)"]) > float(row["E(HET_A1)"])
            if excess and p_value < t["het_excess_p"]:
                het_excess[index_of(row["ID"])] = True

    # Mean raw depth per site over the site-statistic samples, including genotypes masked
    # by T1 (DECISION, director, 2026-11-21); samples without DP are left out of the mean.
    columns = [data.samples.index(s) for s in chosen]
    depth = data.depths[:, columns].astype(float)
    depth[depth == MISSING] = np.nan
    no_depth = np.isnan(depth).all(axis=1)  # a site where no sample has a DP value
    depth[no_depth] = 0.0  # counts as depth 0 (such a site fails the call rate anyway)
    mean_depth = np.nanmean(depth, axis=1)
    median_depth = float(np.median(mean_depth[biallelic]))
    depth_limit = t["max_site_depth_multiplier"] * median_depth

    # Apply the filters in order; each site is counted under the first one it fails.
    tests = [
        (
            "site call rate",
            f"call rate < {t['min_site_call_rate']}",
            call_rate < t["min_site_call_rate"],
        ),
        ("minor allele frequency", f"MAF < {t['min_maf']}", maf < t["min_maf"]),
        (
            "heterozygote excess",
            f"mid-p < {t['het_excess_p']} with excess in any tested group",
            het_excess,
        ),
        (
            "maximum mean depth",
            f"mean depth > {t['max_site_depth_multiplier']} x median ({median_depth:.1f})"
            f" = {depth_limit:.1f}",
            mean_depth > depth_limit,
        ),
    ]
    remaining = biallelic.copy()
    steps = [
        FilterStep(
            "not a biallelic SNP", "REF and ALT one base each (A, C, G, T)", int((~biallelic).sum())
        )
    ]
    for name, threshold, fails in tests:
        removed = remaining & fails
        steps.append(FilterStep(name, threshold, int(removed.sum())))
        remaining &= ~fails

    _write_vcf(filtered_vcf, data, np.flatnonzero(remaining), genotypes)
    return VariantQcResult(
        n_input=n_input,
        n_retained=int(remaining.sum()),
        steps=steps,
        retained=remaining,
        sample_missingness=missingness,
        site_stat_samples=chosen,
        left_out_of_site_statistics=left_out,
        hwe_groups=hwe_groups,
        filtered_vcf=filtered_vcf,
    )
