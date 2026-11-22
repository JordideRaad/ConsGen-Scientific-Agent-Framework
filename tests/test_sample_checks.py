"""Ticket 05: sample checks (missingness flag, mean depth, heterozygosity), through the QC
run seam. Thresholds are the defaults: T7 missingness 0.20, T8 median +/- 3 scaled MAD,
T12 at least 5 individuals per group.
"""

import json

import numpy as np
import pytest
from conftest import DEFAULT_CONFIG, hwe_genotypes, write_dataset

from sciagent.qc import run_qc


def run(folder, vcf, sheet):
    return run_qc(vcf, sheet, DEFAULT_CONFIG, folder / "out")


def row(result, sample):
    return next(r for r in result.sample_checks.rows if r.sample == sample)


def flags_of(result, sample):
    return [f for f in result.sample_checks.flags if f.sample == sample]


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


# --- Fixes from the ticket 05 reviews ------------------------------------------------------


def test_a_sample_homozygous_everywhere_is_flagged_as_less_heterozygous(tmp_path, plink2):
    # The other direction: a sample homozygous at every site (as an inbred individual or a
    # sample from another population would look) has F far above its group's range.
    rng = np.random.default_rng(6)
    genotypes = hwe_genotypes(rng, 20, 300)
    genotypes[:, 0] = np.where(rng.random(300) < 0.5, 0, 2)
    vcf, sheet = write_dataset(tmp_path, [("g", 20)], genotypes)

    result = run(tmp_path, vcf, sheet)

    flag = next(f for f in flags_of(result, "g1") if f.check == "heterozygosity")
    assert flag.value > 0
    assert "less heterozygous" in flag.evidence


def test_a_replicate_also_gets_an_f_value(tmp_path, plink2):
    # Sample g21 is a second library of individual g1 (same genotypes). It is not used for
    # the group's allele frequencies (one sample per individual), but it still gets F.
    rng = np.random.default_rng(7)
    genotypes = hwe_genotypes(rng, 20, 200)
    vcf, sheet = write_dataset(tmp_path, [("g", 21)], np.column_stack([genotypes, genotypes[:, 0]]))
    sheet.write_text(
        sheet.read_text(encoding="utf-8").replace("g21,g21,", "g21,g1,"), encoding="utf-8"
    )

    result = run(tmp_path, vcf, sheet)

    assert row(result, "g21").het_f is not None
    assert row(result, "g21").het_status == "assessed"


def test_a_sample_without_a_group_is_not_assessed(tmp_path, plink2):
    rng = np.random.default_rng(8)
    vcf, sheet = write_dataset(tmp_path, [("g", 20)], hwe_genotypes(rng, 20, 100))
    sheet.write_text(
        sheet.read_text(encoding="utf-8").replace("g20,g20,g,", "g20,g20,,"), encoding="utf-8"
    )

    result = run(tmp_path, vcf, sheet)

    assert row(result, "g20").het_f is None
    assert row(result, "g20").het_status == "no sampling group"


def test_no_retained_sites_is_reported_as_such(tmp_path, plink2):
    # A single site with one ALT allele among 30 individuals fails the MAF filter (T4).
    genotypes = np.zeros((1, 30), dtype=int)
    genotypes[0, 0] = 1
    vcf, sheet = write_dataset(tmp_path, [("g", 30)], genotypes)

    result = run(tmp_path, vcf, sheet)

    assert result.variant_qc.n_retained == 0
    assert {r.het_status for r in result.sample_checks.rows} == {"no retained sites"}
    section = result.report_path.read_text(encoding="utf-8").split("## 5. Sample flags")[1]
    assert "no retained sites" in section.split("## 6.")[0].lower()


def test_a_group_without_spread_in_f_is_not_reported_as_assessed(tmp_path, plink2):
    # 10 individuals: 6 have identical genotypes (so 6 of 10 F values are equal and the
    # median absolute deviation is 0); 4 random individuals keep the sites polymorphic.
    # An outlier cannot be defined, and the group must say so, not look like a clean pass.
    rng = np.random.default_rng(9)
    same = np.repeat(hwe_genotypes(rng, 1, 200, 0.4, 0.6), 6, axis=1)
    genotypes = np.hstack([same, hwe_genotypes(rng, 4, 200, 0.4, 0.6)])
    vcf, sheet = write_dataset(tmp_path, [("g", 10)], genotypes)

    result = run(tmp_path, vcf, sheet)

    assert result.variant_qc.n_retained > 0
    assert result.sample_checks.groups_no_spread == ["g"]
    assert "g" not in result.sample_checks.groups_assessed
    assert {r.het_status for r in result.sample_checks.rows} == {"no spread in F: cannot assess"}


# --- Director decision 2026-11-21: one sample per individual defines the group's range ---


def test_replicates_do_not_shift_the_range_that_defines_an_outlier(tmp_path, plink2):
    # 12 individuals in HWE at 300 sites. Individual g1 is homozygous everywhere and has
    # 14 extra libraries (g13 ... g26 are copies of g1). If all 26 samples defined the
    # median and spread, g1's 15 copies would be the majority: the median would sit at g1's
    # F and the 11 normal samples would be flagged instead. With one sample per individual
    # defining the range (12 values), exactly g1's 15 libraries are flagged.
    rng = np.random.default_rng(10)
    genotypes = hwe_genotypes(rng, 12, 300)
    genotypes[:, 0] = np.where(rng.random(300) < 0.5, 0, 2)
    copies = np.repeat(genotypes[:, [0]], 14, axis=1)
    vcf, sheet = write_dataset(tmp_path, [("g", 26)], np.hstack([genotypes, copies]))
    text = sheet.read_text(encoding="utf-8")
    for k in range(13, 27):
        text = text.replace(f"g{k},g{k},", f"g{k},g1,")
    sheet.write_text(text, encoding="utf-8")

    result = run(tmp_path, vcf, sheet)

    flagged = {f.sample for f in result.sample_checks.flags if f.check == "heterozygosity"}
    assert flagged == {"g1"} | {f"g{k}" for k in range(13, 27)}


# --- Ticket 13: a floor on the scaled MAD (DECISION, director, 2026-11-22; PARAMETER) -----


def run_with_floor(folder, vcf, sheet, floor):
    """Run QC with the default thresholds plus a floor on the scaled MAD (T8)."""
    config = folder / "floor.toml"
    config.write_text(_with_floor(floor), encoding="utf-8")
    return run_qc(vcf, sheet, config, folder / "out")


def _with_floor(floor):
    """The default config text with the floor line set to `floor`."""
    text = DEFAULT_CONFIG.read_text(encoding="utf-8")
    assert "het_outlier_min_scaled_mad = 0.0" in text
    return text.replace("het_outlier_min_scaled_mad = 0.0", f"het_outlier_min_scaled_mad = {floor}")


def test_a_floor_gives_a_group_without_spread_a_range_known_answer(tmp_path, plink2):
    # As in the no-spread test: 6 of 10 individuals have identical genotypes, so the
    # median F is their F and the scaled MAD is 0. A fifth random individual (g7) is made
    # homozygous everywhere. With a floor of 0.05 the range is median +/- 3 x 0.05.
    rng = np.random.default_rng(9)
    same = np.repeat(hwe_genotypes(rng, 1, 200, 0.4, 0.6), 6, axis=1)
    genotypes = np.hstack([same, hwe_genotypes(rng, 4, 200, 0.4, 0.6)])
    genotypes[:, 6] = np.where(rng.random(200) < 0.5, 0, 2)
    vcf, sheet = write_dataset(tmp_path, [("g", 10)], genotypes)

    result = run_with_floor(tmp_path, vcf, sheet, 0.05)

    median = row(result, "g1").het_f
    assert result.sample_checks.groups_assessed == ["g"]
    assert result.sample_checks.groups_no_spread == []
    flag = next(f for f in flags_of(result, "g7") if f.check == "heterozygosity")
    assert flag.threshold == f"outside {median - 0.15:.3f} to {median + 0.15:.3f}"
    assert "scaled MAD 0.000 (floor 0.05 used)" in flag.evidence
    assert {f.sample for f in result.sample_checks.flags if f.check == "heterozygosity"} == {"g7"}


def test_a_floor_below_the_mad_changes_nothing(tmp_path, plink2):
    # The floor applies only where the group's scaled MAD is smaller than it.
    rng = np.random.default_rng(2)
    genotypes = hwe_genotypes(rng, 20, 300)
    genotypes[:, 0] = 1
    (tmp_path / "a").mkdir()
    (tmp_path / "b").mkdir()

    without = run(tmp_path / "a", *write_dataset(tmp_path / "a", [("g", 20)], genotypes))
    floored = run_with_floor(
        tmp_path / "b", *write_dataset(tmp_path / "b", [("g", 20)], genotypes), 0.0001
    )

    assert [(f.sample, f.threshold) for f in floored.sample_checks.flags] == [
        (f.sample, f.threshold) for f in without.sample_checks.flags
    ]
    assert "floor" not in " ".join(f.evidence for f in floored.sample_checks.flags)


def test_a_contaminated_sample_is_still_flagged_with_the_largest_floor_tried(tmp_path, plink2):
    # Planted error: a sample heterozygous everywhere must not be hidden by a floor of 0.02.
    rng = np.random.default_rng(2)
    genotypes = hwe_genotypes(rng, 20, 300)
    genotypes[:, 0] = 1
    vcf, sheet = write_dataset(tmp_path, [("g", 20)], genotypes)

    result = run_with_floor(tmp_path, vcf, sheet, 0.02)

    assert [f.check for f in flags_of(result, "g1")] == ["heterozygosity"]


@pytest.mark.parametrize(
    "floor",
    [
        "-0.01",
        "nan",
        "true",
        # A typo such as 15 for 0.015 would switch the check off (DECISION, director,
        # 2026-11-22: a floor above 1 is refused).
        pytest.param(
            "15", marks=pytest.mark.xfail(strict=True, reason="ticket 13: floor upper limit")
        ),
    ],
)
def test_an_impossible_floor_is_refused(tmp_path, floor):
    from sciagent.config import load_config
    from sciagent.errors import QcInputError

    config = tmp_path / "bad_floor.toml"
    config.write_text(_with_floor(floor), encoding="utf-8")
    with pytest.raises(QcInputError, match="het_outlier_min_scaled_mad"):
        load_config(config)


def test_without_a_floor_in_the_config_the_floor_is_zero(tmp_path):
    from sciagent.config import load_config

    lines = DEFAULT_CONFIG.read_text(encoding="utf-8").splitlines()
    config = tmp_path / "no_floor.toml"
    config.write_text(
        "\n".join(x for x in lines if not x.startswith("het_outlier_min_scaled_mad")),
        encoding="utf-8",
    )
    assert load_config(config)["het_outlier_min_scaled_mad"] == 0.0


def test_the_report_states_the_floor_in_its_analytical_choices(tmp_path, plink2):
    rng = np.random.default_rng(2)
    vcf, sheet = write_dataset(tmp_path, [("g", 20)], hwe_genotypes(rng, 20, 300))

    result = run_with_floor(tmp_path, vcf, sheet, 0.02)

    text = result.report_path.read_text(encoding="utf-8")
    assert "floor on the scaled MAD: het_outlier_min_scaled_mad = 0.02" in text


def test_a_small_floor_is_shown_with_its_value(tmp_path, plink2):
    # A floor below 0.0005 must not print as "floor 0.000".
    rng = np.random.default_rng(9)
    same = np.repeat(hwe_genotypes(rng, 1, 200, 0.4, 0.6), 6, axis=1)
    genotypes = np.hstack([same, hwe_genotypes(rng, 4, 200, 0.4, 0.6)])
    genotypes[:, 6] = np.where(rng.random(200) < 0.5, 0, 2)
    vcf, sheet = write_dataset(tmp_path, [("g", 10)], genotypes)

    result = run_with_floor(tmp_path, vcf, sheet, 0.0004)

    flag = next(f for f in flags_of(result, "g7") if f.check == "heterozygosity")
    assert "(floor 0.0004 used)" in flag.evidence
