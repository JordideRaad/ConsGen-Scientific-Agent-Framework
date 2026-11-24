"""Ticket 19: report clarity (DECISION, director, 2026-11-24).

1. The PCA section comes before the relatedness section (6. PCA, 7. Relatedness).
2. Section 5 lists the possible causes of a heterozygosity flag, per direction.
3. Section 7 explains negative KING-robust kinship (Manichaikul et al. 2010, Eq. 11) and
   shows the 10 most negative pairs with the less heterozygous sample's observed
   heterozygosity (H_O), F_HOM, missingness and mean depth, plus a figure of KING-robust
   against the lower H_O of every pair. Nothing new is flagged.
"""

import json
import re

import numpy as np
import pytest
from conftest import QC_TEST_CONFIG, hwe_genotypes, write_dataset

from sciagent.qc import run_qc


def unlinked(tmp_path, genotypes, groups=(("g", 20),)):
    """A dataset with every site on its own chromosome (no LD between sites)."""
    chroms = [f"c{i + 1}" for i in range(genotypes.shape[0])]
    return write_dataset(tmp_path, list(groups), genotypes, chroms=chroms)


def with_dropout(tmp_path, kept=0.15):
    """20 individuals at 300 sites; g5 keeps only the share `kept` of its heterozygous calls,
    the rest are called homozygous (simulated allelic dropout), so g5 has a low H_O and is
    less heterozygous than its group. kept=0: total dropout, H_O = 0."""
    rng = np.random.default_rng(19)
    genotypes = hwe_genotypes(rng, 20, 300, 0.2, 0.8)
    hets = np.flatnonzero(genotypes[:, 4] == 1)
    lost = hets[int(round(kept * len(hets))) :]
    genotypes[lost, 4] = np.where(np.arange(len(lost)) % 2 == 0, 0, 2)
    return unlinked(tmp_path, genotypes)


def section(text, number):
    """The text of report section `number` (up to the next section)."""
    return text.split(f"## {number}. ")[1].split("\n## ")[0]


# --- 1. Order ------------------------------------------------------------------------------


def test_the_pca_comes_before_the_relatedness_section(tmp_path, plink2):
    vcf, sheet = with_dropout(tmp_path)

    text = run_qc(vcf, sheet, QC_TEST_CONFIG, tmp_path / "out").report_path.read_text("utf-8")

    headings = re.findall(r"^## (.+)$", text, flags=re.M)
    assert headings[5:7] == ["6. Population structure (PCA)", "7. Relatedness"]


# --- 2. Heterozygosity flags explained ----------------------------------------------------


def test_a_heterozygosity_flag_comes_with_its_possible_causes(tmp_path, plink2):
    vcf, sheet = with_dropout(tmp_path)

    result = run_qc(vcf, sheet, QC_TEST_CONFIG, tmp_path / "out")

    assert any(f.sample == "g5" for f in result.sample_checks.flags)
    flags = section(result.report_path.read_text(encoding="utf-8"), 5)
    assert "Possible causes of a heterozygosity flag (ASSUMPTION" in flags
    assert "Less heterozygous than its sampling group" in flags
    assert "allelic dropout" in flags and "inbreeding" in flags
    assert "More heterozygous than its sampling group" in flags
    assert "contamination" in flags and "admixed" in flags
    assert "not F_PED" in flags


def test_without_heterozygosity_flags_no_causes_are_listed(tmp_path, plink2):
    rng = np.random.default_rng(191)
    vcf, sheet = unlinked(tmp_path, hwe_genotypes(rng, 20, 300, 0.2, 0.8))

    result = run_qc(vcf, sheet, QC_TEST_CONFIG, tmp_path / "out")

    assert not [f for f in result.sample_checks.flags if "heterozygosity" in f.check]
    assert "Possible causes" not in section(result.report_path.read_text(encoding="utf-8"), 5)


# --- 3. Observed heterozygosity and negative kinship --------------------------------------


def test_observed_heterozygosity_is_the_share_of_called_sites_that_are_heterozygous(
    tmp_path, plink2
):
    # Known answer: g1 is heterozygous at 30 of its 250 called sites (50 missing) -> 0.12.
    rng = np.random.default_rng(192)
    genotypes = hwe_genotypes(rng, 20, 300, 0.2, 0.8)
    genotypes[:, 0] = 0
    genotypes[:30, 0] = 1
    genotypes[250:, 0] = -1
    vcf, sheet = unlinked(tmp_path, genotypes)

    result = run_qc(vcf, sheet, QC_TEST_CONFIG, tmp_path / "out")

    assert result.variant_qc.n_retained == 300  # precondition: every site is retained
    (g1,) = [r for r in result.sample_checks.rows if r.sample == "g1"]
    assert g1.obs_het == pytest.approx(30 / 250)


def test_the_relatedness_section_explains_negative_kinship(tmp_path, plink2):
    vcf, sheet = with_dropout(tmp_path)

    result = run_qc(vcf, sheet, QC_TEST_CONFIG, tmp_path / "out")

    text = section(result.report_path.read_text(encoding="utf-8"), 7)
    assert "Manichaikul et al. 2010" in text
    assert "an extreme negative value indicates the pair of individuals is drawn from two " in text
    assert "few heterozygous calls" in text


def test_dropout_puts_a_sample_in_the_most_negative_pairs_with_its_high_f_hom(tmp_path, plink2):
    # Planted error: g5 lost 85% of its heterozygous calls (allelic dropout). Its pairs are
    # the most negative, and the table names it as the less heterozygous sample.
    vcf, sheet = with_dropout(tmp_path)

    result = run_qc(vcf, sheet, QC_TEST_CONFIG, tmp_path / "out")

    text = section(result.report_path.read_text(encoding="utf-8"), 7)
    header = (
        "| Sample A | Sample B | KING-robust | Same sampling group | Less heterozygous sample "
        "| H_O | F_HOM | Missingness | Mean depth |"
    )
    assert header in text
    rows = [x for x in text.split(header)[1].splitlines()[2:] if x.startswith("|")]
    assert len(rows) == 10
    cells = rows[0].split("|")
    assert "g5" in (cells[1].strip(" `"), cells[2].strip(" `"))
    (g5_row,) = [r for r in result.sample_checks.rows if r.sample == "g5"]
    assert cells[5].strip(" `") == "g5" and cells[6].strip() == f"{g5_row.obs_het:.3f}"
    assert all("g5" in row for row in rows)  # every one of the 10 involves g5
    (g5,) = [r for r in result.sample_checks.rows if r.sample == "g5"]
    assert g5.het_f == max(r.het_f for r in result.sample_checks.rows)  # the highest F_HOM


def test_across_group_pairs_are_the_most_negative_in_a_structured_simulation(tmp_path, plink2):
    # Known answer: 3 simulated sampling groups; every one of the 10 most negative pairs is
    # across groups, and the table says so.
    from test_simulate import _small_config

    from sciagent.simulate import simulate

    sim = simulate(_small_config(tmp_path), 1, tmp_path / "data")

    result = run_qc(sim.vcf, sim.sample_sheet, QC_TEST_CONFIG, tmp_path / "out")

    text = section(result.report_path.read_text(encoding="utf-8"), 7)
    rows = [x for x in text.split("| Mean depth |")[1].splitlines()[2:] if x.startswith("|")]
    assert len(rows) == 10
    assert all(row.split("|")[4].strip() == "no" for row in rows)


def test_a_figure_shows_kinship_against_the_lower_observed_heterozygosity(tmp_path, plink2):
    vcf, sheet = with_dropout(tmp_path)

    result = run_qc(vcf, sheet, QC_TEST_CONFIG, tmp_path / "out")

    figures = list((tmp_path / "out").glob("*_kinship_heterozygosity.png"))
    assert len(figures) == 1
    assert f"]({figures[0].name})" in section(result.report_path.read_text(encoding="utf-8"), 7)
    record = json.loads(result.provenance_path.read_text(encoding="utf-8"))
    assert "figure_kinship_heterozygosity" in {o["role"] for o in record["outputs"]}


def test_a_sample_without_heterozygous_calls_makes_its_pairs_not_assessed(tmp_path, plink2):
    # Planted error: total dropout. KING-robust divides by the heterozygous calls of the
    # less heterozygous sample, so with none it is not a number (PLINK 2 gives -inf). Such a
    # pair is "not assessed", never "unrelated", and the report names the sample.
    vcf, sheet = with_dropout(tmp_path, kept=0)

    result = run_qc(vcf, sheet, QC_TEST_CONFIG, tmp_path / "out")

    g5_pairs = [p for p in result.pair_checks.pairs if "g5" in (p.sample_a, p.sample_b)]
    assert len(g5_pairs) == 19
    assert {p.degree for p in g5_pairs} == {"not assessed"}
    assert result.pair_checks.degree_counts["not assessed"] == 19
    # Its -inf values do not enter T11's median either (no extreme kinship pattern flag).
    assert not [f for f in result.pair_checks.flags if f.sample_a == "g5" and not f.sample_b]
    text = section(result.report_path.read_text(encoding="utf-8"), 7)
    assert "19 pairs could not be estimated" in text and "`g5`" in text


# --- Review findings (ticket 19) --------------------------------------------------------


def _row(sample, group, obs_het):
    from sciagent.samplechecks import SampleRow

    return SampleRow(sample, group, 0.0, 10.0, 0.0, "assessed", obs_het)


@pytest.mark.parametrize(
    ("a_het", "b_het", "expected"),
    [(0.2, 0.3, "a"), (0.3, 0.2, "b"), (float("nan"), 0.3, "b"), (0.3, float("nan"), "a"),
     (None, 0.3, "b"), (float("nan"), None, None)],
)  # fmt: skip
def test_the_less_heterozygous_sample_does_not_depend_on_the_order(a_het, b_het, expected):
    # Missing (None) or undefined (NaN) H_O never wins, whichever sample comes first.
    from sciagent.samplechecks import less_heterozygous

    a, b = _row("a", "g", a_het), _row("b", "g", b_het)

    low = less_heterozygous(a, b)

    assert (low.sample if low else None) == expected
    assert less_heterozygous(b, a) is low


@pytest.mark.parametrize(
    ("group_a", "group_b", "expected"),
    [("g1", "g1", "yes"), ("g1", "g2", "no"), ("", "", "unknown"), ("g1", "", "unknown")],
)
def test_a_pair_without_a_sampling_group_is_neither_within_nor_across(group_a, group_b, expected):
    from sciagent.samplechecks import same_group

    assert same_group(_row("a", group_a, 0.2), _row("b", group_b, 0.2)) == expected


def test_only_negative_pairs_are_listed_as_most_negative():
    # Known answer: of these pairs only two are negative, in this order; a pair without a
    # finite value, a positive pair and a pair with an unknown sample are left out.
    from sciagent.pairchecks import PairRow
    from sciagent.report import most_negative_pairs

    def pair(a, b, kinship):
        return PairRow(a, b, kinship, "unrelated", None, False, [])

    rows = {s: _row(s, "g", 0.2) for s in ("a", "b", "c", "d")}
    pairs = [
        pair("a", "b", 0.25),
        pair("a", "c", -0.1),
        pair("b", "c", -0.3),
        pair("c", "d", float("-inf")),
        pair("a", "x", -0.9),  # x has no sample-check row
    ]

    assert [(p.sample_a, p.sample_b) for p in most_negative_pairs(pairs, rows)] == [
        ("b", "c"),
        ("a", "c"),
    ]
    assert most_negative_pairs([pair("a", "b", 0.25)], rows) == []


def test_the_diagnostic_says_how_many_of_the_most_negative_pairs_are_across_groups(
    tmp_path, plink2
):
    from test_simulate import _small_config

    from sciagent.simulate import simulate

    sim = simulate(_small_config(tmp_path), 1, tmp_path / "data")

    result = run_qc(sim.vcf, sim.sample_sheet, QC_TEST_CONFIG, tmp_path / "out")

    text = section(result.report_path.read_text(encoding="utf-8"), 7)
    assert "10 of the 10 most negative pairs are across sampling groups." in text


def test_unestimated_pairs_are_counted_by_their_own_cause(tmp_path, plink2):
    vcf, sheet = with_dropout(tmp_path, kept=0)

    result = run_qc(vcf, sheet, QC_TEST_CONFIG, tmp_path / "out")

    text = section(result.report_path.read_text(encoding="utf-8"), 7)
    assert "19 with KING-robust -inf" in text and "0 without a value" in text
    assert "Samples without any heterozygous call: `g5`." in text
    assert "the between-family estimator is used for all pairs" in text  # PLINK 2's documentation
