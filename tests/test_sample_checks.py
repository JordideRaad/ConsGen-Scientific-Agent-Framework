"""Ticket 05: sample checks (missingness flag, mean depth, heterozygosity), through the QC
run seam. Thresholds are the defaults: T7 missingness 0.20, T8 median +/- 3 scaled MAD,
T12 at least 5 individuals per group.
"""

import json

import numpy as np
import pytest
from conftest import DEFAULT_CONFIG

from sciagent.qc import run_qc

HEADER = (
    "##fileformat=VCFv4.2\n"
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">\n'
)
CODE = {0: "0/0", 1: "0/1", 2: "1/1", -1: "./."}


def write_dataset(folder, groups, genotypes, depths=None):
    """Write a VCF and sheet. groups: [(name, n individuals)]; genotypes: sites x samples
    array of ALT counts (0, 1, 2, or -1 for missing); depths: same shape (default 10)."""
    samples, rows = [], []
    for group, n in groups:
        for k in range(1, n + 1):
            samples.append(f"{group}{k}")
            rows.append(f"{group}{k},{group}{k},{group},unknown,b1")
    genotypes = np.asarray(genotypes)
    depths = np.full(genotypes.shape, 10) if depths is None else np.asarray(depths)
    lines = [
        HEADER + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples)
    ]
    for i in range(genotypes.shape[0]):
        cells = [f"{CODE[int(g)]}:{int(d)}" for g, d in zip(genotypes[i], depths[i], strict=True)]
        lines.append(f"1\t{(i + 1) * 100}\t.\tA\tG\t.\tPASS\t.\tGT:DP\t" + "\t".join(cells))
    vcf, sheet = folder / "data.vcf", folder / "samples.csv"
    vcf.write_text("\n".join(lines) + "\n", encoding="utf-8")
    sheet.write_text(
        "sample_id,individual_id,sampling_group,sex,batch\n" + "\n".join(rows) + "\n",
        encoding="utf-8",
    )
    return vcf, sheet


def run(folder, vcf, sheet):
    return run_qc(vcf, sheet, DEFAULT_CONFIG, folder / "out")


def row(result, sample):
    return next(r for r in result.sample_checks.rows if r.sample == sample)


def flags_of(result, sample):
    return [f for f in result.sample_checks.flags if f.sample == sample]


def hwe_genotypes(rng, n_samples, n_sites, low=0.2, high=0.8):
    """Random genotypes in Hardy-Weinberg proportions, ALT frequency between low and high."""
    p = rng.uniform(low, high, size=(n_sites, 1))
    return rng.binomial(2, p, size=(n_sites, n_samples))


def test_heterozygosity_known_answer(tmp_path, plink2):
    # Group "a", 8 individuals, 6 sites. At every site the genotypes are 2 x 0/0, 4 x 0/1,
    # 2 x 1/1, so the ALT frequency is 0.5 and the expected homozygosity per site is
    # 1 - 2(0.5)(0.5) = 0.5. Sample a1 is homozygous at sites 1-4 and heterozygous at
    # sites 5-6: observed homozygotes O = 4, expected E = 6 x 0.5 = 3, so
    # F = (O - E) / (N - E) = (4 - 3) / (6 - 3) = 1/3 (PLINK 2 --het, method of moments).
    first_hom = [0, 0, 1, 1, 1, 1, 2, 2]
    first_het = [1, 0, 0, 1, 1, 1, 2, 2]
    genotypes = [first_hom] * 4 + [first_het] * 2
    depths = np.full((6, 8), 10)
    depths[:, 0] = 20  # a1 has depth 20 everywhere
    vcf, sheet = write_dataset(tmp_path, [("a", 8)], genotypes, depths)

    result = run(tmp_path, vcf, sheet)

    assert row(result, "a1").het_f == pytest.approx(1 / 3, abs=1e-4)
    assert row(result, "a1").mean_depth == pytest.approx(20.0)
    assert row(result, "a2").mean_depth == pytest.approx(10.0)


def test_missingness_above_t7_is_flagged(tmp_path, plink2):
    # 10 individuals, 10 sites. Sample g1 is missing at 3 sites (0.30 > T7 = 0.20); each of
    # those sites still has call rate 9/10 = 0.90, so no site is removed.
    rng = np.random.default_rng(1)
    genotypes = hwe_genotypes(rng, 10, 10, 0.4, 0.6)
    genotypes[:3, 0] = -1
    vcf, sheet = write_dataset(tmp_path, [("g", 10)], genotypes)

    result = run(tmp_path, vcf, sheet)

    assert row(result, "g1").missingness == pytest.approx(0.3)
    flag = next(f for f in flags_of(result, "g1") if f.check == "missingness")
    assert flag.value == pytest.approx(0.3)
    assert flag.threshold == "> 0.2"
    assert not [f for f in flags_of(result, "g2") if f.check == "missingness"]


def test_a_sample_heterozygous_everywhere_is_a_heterozygosity_outlier(tmp_path, plink2):
    # 20 individuals in HWE at 300 sites; sample g1 is heterozygous at every site, as a
    # contaminated library would look. Its F is far below the group's range.
    rng = np.random.default_rng(2)
    genotypes = hwe_genotypes(rng, 20, 300)
    genotypes[:, 0] = 1
    vcf, sheet = write_dataset(tmp_path, [("g", 20)], genotypes)

    result = run(tmp_path, vcf, sheet)

    flag = next(f for f in flags_of(result, "g1") if f.check == "heterozygosity")
    assert flag.value < 0
    assert "more heterozygous" in flag.evidence
    others = [
        f for f in result.sample_checks.flags if f.check == "heterozygosity" and f.sample != "g1"
    ]
    assert others == []


def test_a_group_with_naturally_low_diversity_is_not_flagged(tmp_path, plink2):
    # Two groups of 15 in HWE: "low" with rare ALT alleles (frequency 0.05-0.15) and "high"
    # with common ones (0.4-0.6). Each group is judged against its own allele frequencies,
    # so neither looks inbred or contaminated.
    rng = np.random.default_rng(3)
    low = hwe_genotypes(rng, 15, 400, 0.05, 0.15)
    high = hwe_genotypes(rng, 15, 400, 0.4, 0.6)
    vcf, sheet = write_dataset(tmp_path, [("low", 15), ("high", 15)], np.hstack([low, high]))

    result = run(tmp_path, vcf, sheet)

    assert [f for f in result.sample_checks.flags if f.check == "heterozygosity"] == []
    assert sorted(result.sample_checks.groups_assessed) == ["high", "low"]
    low_f = [r.het_f for r in result.sample_checks.rows if r.group == "low"]
    assert abs(float(np.median(low_f))) < 0.1  # near 0, not strongly positive


def test_a_group_below_t12_is_too_small_to_assess(tmp_path, plink2):
    rng = np.random.default_rng(4)
    genotypes = hwe_genotypes(rng, 23, 100)
    vcf, sheet = write_dataset(tmp_path, [("big", 20), ("tiny", 3)], genotypes)

    result = run(tmp_path, vcf, sheet)

    assert row(result, "tiny1").het_f is None
    assert row(result, "tiny1").het_status == "too small to assess"
    assert result.sample_checks.groups_too_small == ["tiny"]


def test_report_section_5_and_figures(tmp_path, plink2):
    rng = np.random.default_rng(5)
    genotypes = hwe_genotypes(rng, 20, 200)
    genotypes[:, 0] = 1
    vcf, sheet = write_dataset(tmp_path, [("g", 20)], genotypes)

    result = run(tmp_path, vcf, sheet)

    section = (
        result.report_path.read_text(encoding="utf-8")
        .split("## 5. Sample flags")[1]
        .split("## 6.")[0]
    )
    assert "| g1 | g |" in section  # the per-sample table
    assert "heterozygosity" in section
    for figure in result.sample_checks.figures:
        assert figure.exists() and figure.parent == tmp_path / "out"
        assert f"]({figure.name})" in section  # embedded in the report
    assert len(result.sample_checks.figures) == 2
    record = json.loads(result.provenance_path.read_text(encoding="utf-8"))
    roles = {item["role"] for item in record["outputs"]}
    assert {"figure_heterozygosity", "figure_depth"} <= roles
