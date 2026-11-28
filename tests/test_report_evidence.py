"""Ticket 20: report evidence and fixes, from the scientific reviews (DECISION, director,
2026-11-24, grilling Q1, Q3, Q4, Q5, Q9, Q10). New thresholds: T16 (stricter genotype depth
for the evidence of a heterozygosity flag, DP 10) and T17 (minimum shared sites per pair,
1,000), both PARAMETER. The test config sets T17 to 1 (as T13), so small datasets are assessed.
"""

import re

import numpy as np
import pytest
from conftest import QC_TEST_CONFIG, hwe_genotypes, write_dataset

from sciagent.config import load_config
from sciagent.qc import run_qc


def unlinked(tmp_path, genotypes, depths=None, groups=(("g", 20),)):
    chroms = [f"c{i + 1}" for i in range(genotypes.shape[0])]
    return write_dataset(tmp_path, list(groups), genotypes, depths=depths, chroms=chroms)


def config_with(tmp_path, **settings):
    lines = []
    for line in QC_TEST_CONFIG.read_text(encoding="utf-8").splitlines():
        key = line.split("=")[0].strip()
        lines.append(f"{key} = {settings[key]}" if key in settings else line)
    path = tmp_path / "evidence.toml"
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def section(text, number):
    return text.split(f"## {number}. ")[1].split("\n## ")[0]


def summary(text):
    return section(text, 1)


def report(result):
    return result.report_path.read_text(encoding="utf-8")


# --- T16 and T17 -----------------------------------------------------------------------


def test_t16_and_t17_are_in_the_default_config_with_the_decided_values():
    from conftest import DEFAULT_QC_CONFIG

    t = load_config(DEFAULT_QC_CONFIG)
    assert (t["het_flag_min_depth"], t["min_shared_sites"]) == (10, 1000)


# --- Q1: undeclared duplicates ------------------------------------------------------------


def test_an_undeclared_duplicate_is_named_in_the_sheet_section_and_the_summary(tmp_path, plink2):
    # Planted error: g2 is the same DNA as g1, but the sheet gives it its own individual.
    rng = np.random.default_rng(20)
    genotypes = hwe_genotypes(rng, 20, 300, 0.2, 0.8)
    genotypes[:, 1] = genotypes[:, 0]
    vcf, sheet = unlinked(tmp_path, genotypes)

    text = report(run_qc(vcf, sheet, QC_TEST_CONFIG, tmp_path / "out", pca=False, pdf=False))

    message = "1 undeclared pair is flagged as a duplicate"
    assert message in section(text, 3) and message in summary(text)
    assert "count them as separate individuals" in section(text, 3)
    assert "fix the sample sheet and rerun" in section(text, 3)


def test_declared_replicates_give_no_undeclared_duplicate_message(tmp_path, plink2):
    rng = np.random.default_rng(201)
    genotypes = hwe_genotypes(rng, 20, 300, 0.2, 0.8)
    genotypes[:, 1] = genotypes[:, 0]
    vcf, sheet = unlinked(tmp_path, genotypes)
    sheet.write_text(sheet.read_text(encoding="utf-8").replace("g2,g2,", "g2,g1,"), "utf-8")

    text = report(run_qc(vcf, sheet, QC_TEST_CONFIG, tmp_path / "out", pca=False, pdf=False))

    assert "not declared as replicates" not in text


# --- Q3: the T11 flag text ------------------------------------------------------------------


def with_dropout(tmp_path):
    """g5 keeps 15% of its heterozygous calls (allelic dropout): low H_O, a T11 flag."""
    rng = np.random.default_rng(19)
    genotypes = hwe_genotypes(rng, 20, 300, 0.2, 0.8)
    hets = np.flatnonzero(genotypes[:, 4] == 1)
    lost = hets[int(round(0.15 * len(hets))) :]
    genotypes[lost, 4] = np.where(np.arange(len(lost)) % 2 == 0, 0, 2)
    return unlinked(tmp_path, genotypes)


def test_without_a_heterozygosity_flag_another_source_comes_first(tmp_path, plink2):
    # C3 (DECISION, director, 2026-11-28, ticket 30): explanations are ordered by evidence.
    # With T8 = 50 no sample is flagged for heterozygosity, so low heterozygosity has no
    # supporting flag: a founder from another source population or lineage comes first.
    vcf, sheet = with_dropout(tmp_path)
    text = QC_TEST_CONFIG.read_text(encoding="utf-8")
    config = tmp_path / "wide_t8.toml"
    config.write_text(
        re.sub(r"(?m)^het_outlier_mads = [0-9.]+", "het_outlier_mads = 50.0", text),
        encoding="utf-8",
    )

    result = run_qc(vcf, sheet, config, tmp_path / "out", pca=False, pdf=False)

    assert result.sample_checks.flags == []
    (flag,) = [
        f
        for f in result.pair_checks.flags
        if f.check == "extreme kinship pattern" and f.sample_a == "g5"
    ]
    evidence = flag.evidence
    first = evidence.index("a founder from another source population or lineage")
    assert "(not flagged as less heterozygous)" in evidence
    assert "within its group's range" not in evidence
    assert first < evidence.index("low heterozygosity") < evidence.index("chance")


def test_the_t11_flag_names_low_heterozygosity_first_and_shows_h_o_and_f_hom(tmp_path, plink2):
    vcf, sheet = with_dropout(tmp_path)

    result = run_qc(vcf, sheet, QC_TEST_CONFIG, tmp_path / "out", pca=False, pdf=False)

    # g5's flag (other samples can be flagged by chance near the threshold: ticket 24).
    (flag,) = [
        f
        for f in result.pair_checks.flags
        if f.check == "extreme kinship pattern" and f.sample_a == "g5"
    ]
    evidence = flag.evidence
    assert evidence.index("low heterozygosity") < evidence.index("another source population")
    assert "chance" in evidence and "contamination" not in evidence
    assert re.search(r"H_O 0\.\d{3}", evidence) and re.search(r"F_HOM -?0\.\d{3}", evidence)


# --- Q4: F_HOM at T16 for heterozygosity flags ----------------------------------------------


def test_a_heterozygosity_flag_shows_f_hom_at_the_stricter_depth(tmp_path, plink2):
    # Known answer: g3 is heterozygous at every site, all at DP 7 (kept at T1 = 5, lost at
    # T16 = 10): flagged as more heterozygous, and at DP >= 10 it has no call left.
    # g4's heterozygous calls are at DP 20: its F_HOM at T16 equals its F_HOM.
    rng = np.random.default_rng(202)
    genotypes = hwe_genotypes(rng, 20, 300, 0.2, 0.8)
    genotypes[:, 2] = 1
    depths = np.full(genotypes.shape, 20)
    depths[:, 2] = 7
    vcf, sheet = unlinked(tmp_path, genotypes, depths=depths)

    result = run_qc(vcf, sheet, QC_TEST_CONFIG, tmp_path / "out", pca=False, pdf=False)

    (flag,) = [f for f in result.sample_checks.flags if f.sample == "g3"]
    rows = {r.sample: r for r in result.sample_checks.rows}
    assert rows["g3"].het_f_strict is not None
    assert not rows["g3"].het_f_strict == rows["g3"].het_f  # NaN (no call left) or changed
    assert rows["g4"].het_f_strict == pytest.approx(rows["g4"].het_f, abs=1e-6)
    flags = section(report(result), 5)
    assert (
        "| Sample | Check | Value | Threshold | F_HOM at DP >= 10 | Mean depth | Missingness "
        "| Evidence |" in flags
    )
    assert "No automatic label" in flags or "not labelled" in flags


# --- Q5: shared sites and T17 ------------------------------------------------------------


def test_a_pair_with_too_few_shared_sites_is_not_assessed_and_counts_are_shown(tmp_path, plink2):
    # Planted error: g7 is missing at 90% of the 300 sites, so its pairs rest on 30 sites;
    # with T17 = 50 they are not assessed, and every listed pair shows its shared sites.
    rng = np.random.default_rng(203)
    genotypes = hwe_genotypes(rng, 20, 300, 0.2, 0.8)
    genotypes[30:, 6] = -1
    vcf, sheet = unlinked(tmp_path, genotypes)

    result = run_qc(
        vcf,
        sheet,
        config_with(tmp_path, min_shared_sites=50),
        tmp_path / "out",
        pca=False,
        pdf=False,
    )

    g7 = [p for p in result.pair_checks.pairs if "g7" in (p.sample_a, p.sample_b)]
    assert {p.shared_sites for p in g7} == {30}
    assert {p.degree for p in g7} == {"not assessed"}
    others = [p for p in result.pair_checks.pairs if "g7" not in (p.sample_a, p.sample_b)]
    assert {p.shared_sites for p in others} == {300} and "not assessed" not in {
        p.degree for p in others
    }
    assert "19 pairs rest on fewer than T17 = 50 shared sites" in section(report(result), 7)


# --- Q9: third-degree pairs within a group --------------------------------------------------


def test_a_third_degree_pair_within_a_group_is_listed(tmp_path, plink2):
    # Known answer: g2 copies g1 at 15% of the sites, so its KING-robust kinship is about
    # 0.075 (third degree); it is listed with the lower H_O, not flagged.
    rng = np.random.default_rng(204)
    genotypes = hwe_genotypes(rng, 20, 600, 0.2, 0.8)
    genotypes[:90, 1] = genotypes[:90, 0]
    vcf, sheet = unlinked(tmp_path, genotypes)

    result = run_qc(vcf, sheet, QC_TEST_CONFIG, tmp_path / "out", pca=False, pdf=False)

    (pair,) = [p for p in result.pair_checks.pairs if {p.sample_a, p.sample_b} == {"g1", "g2"}]
    assert pair.degree == "third degree"
    assert pair in result.pair_checks.listed and not pair.flags
    assert "third degree" in section(report(result), 7)


# --- Q10: report text ------------------------------------------------------------------------


def test_the_report_text_carries_the_review_fixes(tmp_path, plink2):
    vcf, sheet = with_dropout(tmp_path)
    text = sheet.read_text(encoding="utf-8").splitlines()
    text = text[:1] + [
        r.replace(",b1", ",b2") if r.startswith(("g1", "g2,")) else r for r in text[1:]
    ]
    sheet.write_text("\n".join(text) + "\n", encoding="utf-8")

    result = run_qc(vcf, sheet, QC_TEST_CONFIG, tmp_path / "out", pdf=False)
    full = report(result)

    # (b) genotype error as a third cause; bins approximate in an inbred population
    assert "genotype error" in section(full, 7) and "approximate" in section(full, 7)
    # (c) section 5 points to section 7's sample-level flags; the summary counts flags
    assert "see section 7" in section(full, 5)
    assert re.search(
        r"Flags: \d+ in the sample checks \(section 5\), \d+ in the pair checks", summary(full)
    )
    # (d) missingness and depth per batch
    assert "| Batch | Samples | Mean missingness | Mean depth |" in section(full, 5)
    # (e) individuals per group tested for heterozygote excess, low-power note below 10
    assert "g (20 individuals)" in section(full, 4)
    # (f) rendering
    assert "Checks not run in this version: ." not in full
    assert (
        "PLINK 2's inbreeding coefficient against the sample's own sampling group (negative"
        not in full
    )
    assert re.search(r"Heterozygosity range of group g: -?0\.\d{3} to -?0\.\d{3}", section(full, 5))
    assert "PCA" in summary(full)
    assert re.search(r"x median \(\d+\.\d{3}\)", section(full, 4))


def test_the_most_negative_table_shows_each_pair_of_individuals_once(tmp_path, plink2):
    # g6 is a declared replicate of g5 (same DNA): their pairs with others would repeat.
    vcf, sheet = with_dropout(tmp_path)
    lines = vcf.read_text(encoding="utf-8").splitlines()
    out = []
    for line in lines:
        if line.startswith("#"):
            out.append(line)
            continue
        cells = line.split("\t")
        cells[9 + 5] = cells[9 + 4]  # g6 := g5
        out.append("\t".join(cells))
    vcf.write_text("\n".join(out) + "\n", encoding="utf-8")
    sheet.write_text(sheet.read_text(encoding="utf-8").replace("g6,g6,", "g6,g5,"), "utf-8")

    result = run_qc(vcf, sheet, QC_TEST_CONFIG, tmp_path / "out", pca=False, pdf=False)

    table = section(report(result), 7).split("| Mean depth |")[1]
    rows = [r for r in table.splitlines()[2:] if r.startswith("|")]
    individual = {"g6": "g5"}
    keys = [
        frozenset(individual.get(c.strip(" `"), c.strip(" `")) for c in r.split("|")[1:3])
        for r in rows
    ]
    assert len(keys) == len(set(keys))


def test_a_small_group_gets_a_low_power_note_for_heterozygote_excess(tmp_path, plink2):
    rng = np.random.default_rng(205)
    genotypes = hwe_genotypes(rng, 26, 300, 0.2, 0.8)
    vcf, sheet = unlinked(tmp_path, genotypes, groups=(("a", 20), ("b", 6)))

    text = report(run_qc(vcf, sheet, QC_TEST_CONFIG, tmp_path / "out", pca=False, pdf=False))

    assert "b (6 individuals)" in section(text, 4)
    assert "low power" in section(text, 4)


def test_the_default_config_describes_t11_as_within_the_group():
    from conftest import DEFAULT_QC_CONFIG

    line = next(
        x
        for x in DEFAULT_QC_CONFIG.read_text(encoding="utf-8").splitlines()
        if x.startswith("extreme_kinship_median")
    )
    assert "to all others" not in line


# --- Review findings (ticket 20) --------------------------------------------------------


def mostly_missing(tmp_path, declare_g8_as_g7=False):
    """g7 is missing at 270 of 300 sites, so its pairs rest on 30 shared sites; g8 is a copy of
    g7's DNA (a duplicate of it), optionally declared as the same individual."""
    rng = np.random.default_rng(206)
    genotypes = hwe_genotypes(rng, 20, 300, 0.2, 0.8)
    genotypes[:, 7] = genotypes[:, 6]
    genotypes[30:, 6] = -1
    vcf, sheet = unlinked(tmp_path, genotypes)
    if declare_g8_as_g7:
        sheet.write_text(sheet.read_text(encoding="utf-8").replace("g8,g8,", "g8,g7,"), "utf-8")
    return vcf, sheet


def test_declared_replicates_below_t17_are_not_comparable_not_discordant(tmp_path, plink2):
    vcf, sheet = mostly_missing(tmp_path, declare_g8_as_g7=True)

    result = run_qc(
        vcf,
        sheet,
        config_with(tmp_path, min_shared_sites=50),
        tmp_path / "out",
        pca=False,
        pdf=False,
    )

    checks = {f.check for f in result.pair_checks.flags if {f.sample_a, f.sample_b} == {"g7", "g8"}}
    assert "replicate discordance" not in checks
    assert "replicates not comparable" in checks


def test_pairs_below_t17_are_named_and_kept_out_of_t11_and_the_negative_table(tmp_path, plink2):
    # Planted error: g8 is an undeclared duplicate of g7, but they share only 30 sites (T17 = 50):
    # the pair is not assessed, yet it must not disappear: section 7 names it with its kinship.
    vcf, sheet = mostly_missing(tmp_path)

    result = run_qc(
        vcf,
        sheet,
        config_with(tmp_path, min_shared_sites=50),
        tmp_path / "out",
        pca=False,
        pdf=False,
    )

    assert "g7" not in result.pair_checks.median_kinship  # every g7 pair is below T17
    text = section(report(result), 7)
    below = text.split("Pairs below T17")[1].split("\n\n")[1]
    assert "| g7 | g8 |" in below or "| `g7` | `g8` |" in below
    negative = text.split("| Mean depth |")[1] if "| Mean depth |" in text else ""
    assert "g7" not in negative


def test_review_text_fixes_in_section_7(tmp_path, plink2):
    vcf, sheet = mostly_missing(tmp_path)

    result = run_qc(
        vcf,
        sheet,
        config_with(tmp_path, min_shared_sites=50),
        tmp_path / "out",
        pca=False,
        pdf=False,
    )

    text = section(report(result), 7)
    assert "0.02 in the simulated data" not in text
    assert "third-degree" in text.split("listed, not flagged")[0][-300:] or "third degree" in text
    assert "1 pairs" not in report(result)


# --- Close pair below T17 (DECISION, director, 2026-11-24) -------------------------------

BELOW_T17 = "possible duplicate on too few shared sites"


def test_an_undeclared_duplicate_below_t17_needs_review(tmp_path, plink2):
    # Known answer: g8 is a copy of g7 (kinship about 0.5) on 30 shared sites, T17 = 50: the
    # pair stays "not assessed", but it gets a "needs review" flag that shows the evidence.
    vcf, sheet = mostly_missing(tmp_path)

    result = run_qc(
        vcf,
        sheet,
        config_with(tmp_path, min_shared_sites=50),
        tmp_path / "out",
        pca=False,
        pdf=False,
    )

    pair = next(p for p in result.pair_checks.pairs if {p.sample_a, p.sample_b} == {"g7", "g8"})
    assert pair.degree == "not assessed"
    found = [f for f in result.pair_checks.flags if f.check == BELOW_T17]
    assert [(f.sample_a, f.sample_b, f.kind) for f in found] == [("g7", "g8", "needs review")]
    assert "duplicate" in found[0].evidence and "30 shared sites" in found[0].evidence
    assert "T17 = 50" in found[0].threshold
    assert BELOW_T17 in pair.flags
    assert f"| {BELOW_T17} | needs review |" in section(report(result), 7)


def test_unrelated_and_declared_pairs_below_t17_get_no_close_pair_flag(tmp_path, plink2):
    # Guard: the other g7 pairs are unrelated (also below T17) and must not be flagged, even the
    # four that reach the first- or second-degree bin by chance on 30 sites (g13, g2, g17, g19;
    # DECISION, director, 2026-11-24: duplicate level only); declared replicates below T17 keep
    # only "replicates not comparable" (they are one individual).
    vcf, sheet = mostly_missing(tmp_path)
    result = run_qc(
        vcf,
        sheet,
        config_with(tmp_path, min_shared_sites=50),
        tmp_path / "undeclared",
        pca=False,
        pdf=False,
    )
    flagged = {
        frozenset((f.sample_a, f.sample_b))
        for f in result.pair_checks.flags
        if f.check == BELOW_T17
    }
    assert flagged == {frozenset(("g7", "g8"))}

    (tmp_path / "declared").mkdir()
    vcf, sheet = mostly_missing(tmp_path / "declared", declare_g8_as_g7=True)
    result = run_qc(
        vcf,
        sheet,
        config_with(tmp_path, min_shared_sites=50),
        tmp_path / "declared_out",
        pca=False,
        pdf=False,
    )
    assert [f for f in result.pair_checks.flags if f.check == BELOW_T17] == []
