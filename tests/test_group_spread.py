"""Ticket 26: the spread of the median kinships per sampling group, in section 7 of the report.

Descriptive, without a threshold (DECISION, director, 2026-11-25): per sampling group the number
of median kinships, their centre (median) and scaled MAD, over the site-statistic samples' medians
(the values the relative rule uses), and the number of samples whose median is below T11, over
every sample of the group with a median (what the absolute rule would flag). So a group with
substructure stays visible now that the relative rule (T18 = 3) is the default.
"""

import re

import numpy as np
import pytest
from conftest import ABSOLUTE_RULE_CONFIG, QC_TEST_CONFIG, write_dataset
from test_t11_relative import flagged, shifted_group

from sciagent.qc import run_qc

N_SITES = 2000


def section_7(result):
    return result.report_path.read_text(encoding="utf-8").split("## 7.")[1].split("## 8.")[0]


def spread_row(section, group):
    """The table row of one sampling group in the group spread table."""
    rows = [line for line in section.splitlines() if line.startswith(f"| {group} |")]
    assert len(rows) == 1, rows
    return [cell.strip() for cell in rows[0].strip("|").split("|")]


def test_a_shifted_group_shows_its_centre_spread_and_all_samples_below_t11(tmp_path, plink2):
    # Known answer: the shifted group of ticket 24 (two subpopulations, Wahlund effect: every
    # median between -0.065 and -0.129, and g21 from a third population at about -0.33).
    vcf, sheet = shifted_group(tmp_path)

    result = run_qc(vcf, sheet, QC_TEST_CONFIG, tmp_path / "out", pca=False, pdf=False)

    assert flagged(result) == ["g21"]  # the default relative rule flags only the outlier
    spread = result.pair_checks.group_spread["g"]
    assert spread.n_medians == 21 and spread.n_samples == 21
    assert -0.129 <= spread.centre <= -0.065
    assert spread.n_below_t11 == 21
    # The line shows the same centre and scaled MAD as the relative limit in g21's flag.
    (flag,) = [f for f in result.pair_checks.flags if f.sample_a == "g21"]
    centre, mad = re.search(r"group median (\S+) - k x scaled MAD (\S+)\)", flag.threshold).groups()
    assert spread_row(section_7(result), "g") == ["g", "21", centre, mad, "21 of 21"]


def test_the_group_spread_is_shown_under_the_absolute_rule_too(tmp_path, plink2):
    vcf, sheet = shifted_group(tmp_path)

    result = run_qc(vcf, sheet, ABSOLUTE_RULE_CONFIG, tmp_path / "out", pca=False, pdf=False)

    assert spread_row(section_7(result), "g")[-1] == "21 of 21"


def two_groups_and_a_small_one(tmp_path):
    """Group s: s1-s10 from subpopulation A, s11-s20 from B (drift sd 0.15 from a common base);
    group u: 20 samples of one population (the base); group t: 4 samples, below T12 = 5."""
    rng = np.random.default_rng(26)
    p = rng.uniform(0.2, 0.8, N_SITES)
    pa = np.clip(p + rng.normal(0, 0.15, N_SITES), 0.02, 0.98)
    pb = np.clip(p + rng.normal(0, 0.15, N_SITES), 0.02, 0.98)
    genotypes = np.column_stack(
        [
            rng.binomial(2, pa[:, None], (N_SITES, 10)),
            rng.binomial(2, pb[:, None], (N_SITES, 10)),
            rng.binomial(2, p[:, None], (N_SITES, 20)),
            rng.binomial(2, p[:, None], (N_SITES, 4)),
        ]
    )
    chroms = [f"c{i}" for i in range(N_SITES)]
    return write_dataset(tmp_path, [("s", 20), ("u", 20), ("t", 4)], genotypes, chroms=chroms)


def test_a_substructured_group_shows_a_wider_spread_than_an_undivided_one(tmp_path, plink2):
    # Planted error: group s is two subpopulations under one label; u is one population.
    vcf, sheet = two_groups_and_a_small_one(tmp_path)

    result = run_qc(vcf, sheet, QC_TEST_CONFIG, tmp_path / "out", pca=False, pdf=False)

    spread = result.pair_checks.group_spread
    # Over seeds 20 to 29 of this design the ratio of the scaled MADs was 1.18 to 3.51 (always
    # wider), while the centre (-0.077 to -0.099 against -0.012 to 0.002) and the number below
    # T11 (18 to 20 of 20 against 0 to 1) separate the groups clearly: the spread is the weaker
    # signal, so only "wider" is asserted, with no factor.
    assert spread["s"].scaled_mad > spread["u"].scaled_mad
    assert spread["s"].centre < -0.05 < spread["u"].centre
    assert spread["s"].n_below_t11 >= 15 and spread["u"].n_below_t11 <= 1
    section = section_7(result)
    assert spread_row(section, "s")[1] == "20" and spread_row(section, "u")[1] == "20"
    # The group below T12 says so, rather than disappearing from the table.
    assert "t" not in spread
    assert "fewer than T12" in spread_row(section, "t")[-1]


def test_a_group_without_spread_says_so(tmp_path, plink2):
    # Planted error: five identical samples (kinship 0.5 to each other), so every median is the
    # same and the scaled MAD is 0; the line must say "no spread", not show a spread of 0.
    rng = np.random.default_rng(3)
    one = rng.binomial(2, 0.5, (300, 1))
    vcf, sheet = write_dataset(tmp_path, [("d", 5)], np.repeat(one, 5, axis=1))

    result = run_qc(vcf, sheet, QC_TEST_CONFIG, tmp_path / "out", pca=False, pdf=False)

    assert result.pair_checks.group_spread["d"].scaled_mad == 0
    assert "no spread" in spread_row(section_7(result), "d")[3]


@pytest.mark.xfail(strict=True, reason="ticket 26 review: not built yet")
def test_a_group_with_fewer_than_t12_medians_says_so_in_the_spread_table(tmp_path, plink2):
    # Planted error (bug review): with T17 = 3000 no pair of the 2000-site group is assessed,
    # so the group has no median kinship; its row must give the reason, not '0' and dashes.
    # DECISION (director, 2026-11-24): the relative limit needs T12 medians; the spread uses
    # the same minimum.
    from test_t11_relative import config_with

    vcf, sheet = shifted_group(tmp_path)
    config = config_with(tmp_path, min_shared_sites=3000)

    result = run_qc(vcf, sheet, config, tmp_path / "out", pca=False, pdf=False)

    row = spread_row(section_7(result), "g")
    assert row[1] == "0" and "fewer than T12 median kinships" in row[3]
