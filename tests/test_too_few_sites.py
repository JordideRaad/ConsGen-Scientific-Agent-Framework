"""Ticket 14: too few retained sites -> the sample and pair checks are "too few sites to
assess" and raise no flags (DECISION, director, 2026-11-22). One minimum for all checks,
T13 min_retained_sites (PARAMETER, starting value 1,000), counted over the whole dataset
(ASSUMPTION). Sample-sheet validation and variant QC still run.
"""

import tomllib

import numpy as np
import pytest
from conftest import DEFAULT_QC_CONFIG, QC_TEST_CONFIG, hwe_genotypes, write_dataset

from sciagent.config import load_config
from sciagent.errors import QcInputError
from sciagent.qc import run_qc


def config_with_minimum(tmp_path, minimum):
    """The test config with T13 set to `minimum`."""
    text = QC_TEST_CONFIG.read_text(encoding="utf-8")
    path = tmp_path / f"min_{minimum}.toml"
    path.write_text(
        text.replace("min_retained_sites = 1", f"min_retained_sites = {minimum}"),
        encoding="utf-8",
    )
    return path


def clean_dataset(tmp_path, n_sites):
    """20 individuals in HWE at n_sites sites, all of which pass variant QC."""
    rng = np.random.default_rng(14)
    return write_dataset(tmp_path, [("g", 20)], hwe_genotypes(rng, 20, n_sites, 0.3, 0.7))


def test_the_test_config_differs_from_the_default_only_in_t13():
    with DEFAULT_QC_CONFIG.open("rb") as handle:
        default = tomllib.load(handle)
    with QC_TEST_CONFIG.open("rb") as handle:
        test = tomllib.load(handle)

    assert default["thresholds"]["min_retained_sites"] == 1000
    differing = {
        k for k in default["thresholds"] if default["thresholds"][k] != test["thresholds"][k]
    }
    assert differing == {"min_retained_sites"}


def _rotate_missing(genotypes, sites):
    """Make 6 of the 20 samples missing at each of these sites, a different 6 each time."""
    for site in sites:
        for k in range(6):
            genotypes[site, (site + k) % 20] = -1


@pytest.mark.parametrize("value", ["0", "1.5", "true"])
def test_an_impossible_minimum_is_refused(tmp_path, value):
    text = QC_TEST_CONFIG.read_text(encoding="utf-8")
    path = tmp_path / "bad.toml"
    path.write_text(
        text.replace("min_retained_sites = 1", f"min_retained_sites = {value}"), encoding="utf-8"
    )

    with pytest.raises(QcInputError, match="min_retained_sites"):
        load_config(path)


def test_exactly_the_minimum_is_assessed_and_one_fewer_is_not(tmp_path, plink2):
    # Known answer: 30 sites, all retained. T13 = 30 -> assessed; T13 = 31 -> not.
    vcf, sheet = clean_dataset(tmp_path, 30)

    at = run_qc(vcf, sheet, config_with_minimum(tmp_path, 30), tmp_path / "at")
    above = run_qc(vcf, sheet, config_with_minimum(tmp_path, 31), tmp_path / "above")

    assert at.variant_qc.n_retained == 30  # precondition: every site passes variant QC
    assert at.pair_checks.status == "assessed"
    assert all("too few" not in r.het_status for r in at.sample_checks.rows)
    expected = "too few sites to assess (30 retained, minimum 31)"
    assert above.pair_checks.status == expected
    assert {r.het_status for r in above.sample_checks.rows} == {expected}
    assert above.sample_checks.flags == [] and above.pair_checks.flags == []


def test_one_retained_site_raises_no_sample_or_pair_flags(tmp_path, plink2):
    # Planted error: 40 sites, 39 of them called in only 14 of 20 samples (call rate 0.70
    # < T3), so 1 site is retained. The missing calls rotate over the samples, so no sample
    # passes T6 (0.50) and leaves the site statistics. g2 is an undeclared duplicate of g1 and g3 is
    # heterozygous everywhere. With the default T13 (1,000), nothing may be flagged from
    # one site, and the report must say why.
    rng = np.random.default_rng(15)
    genotypes = hwe_genotypes(rng, 20, 40, 0.3, 0.7)
    genotypes[:, 1] = genotypes[:, 0]
    genotypes[:, 2] = 1
    _rotate_missing(genotypes, range(1, 40))
    vcf, sheet = write_dataset(tmp_path, [("g", 20)], genotypes)

    result = run_qc(vcf, sheet, DEFAULT_QC_CONFIG, tmp_path / "out")

    assert result.variant_qc.n_retained == 1
    assert result.sample_checks.flags == []
    assert result.pair_checks.flags == []
    text = result.report_path.read_text(encoding="utf-8")
    summary = text.split("## 2.")[0]
    assert "Sample checks and pair checks not assessed" in summary
    assert "1 site retained, fewer than T13 min_retained_sites = 1000" in summary
    assert "too few sites to assess (1 retained, minimum 1000)" in text


def test_no_retained_sites_is_still_reported_as_no_retained_sites(tmp_path, plink2):
    # 0 sites keeps its own, more specific wording.
    rng = np.random.default_rng(16)
    genotypes = hwe_genotypes(rng, 20, 20, 0.3, 0.7)
    _rotate_missing(genotypes, range(20))  # every site called in 14 of 20 samples
    vcf, sheet = write_dataset(tmp_path, [("g", 20)], genotypes)

    result = run_qc(vcf, sheet, DEFAULT_QC_CONFIG, tmp_path / "out")

    assert result.variant_qc.n_retained == 0
    assert result.pair_checks.status == "no retained sites"


# --- The eval and the sensitivity analysis (Q5, director, 2026-11-22) ---------------------


@pytest.mark.slow
def test_the_eval_scores_an_unassessable_check_as_not_assessed(tmp_path, plink2):
    # With T13 far above the mini datasets' 600 sites, no duplicate can be checked: each is
    # "not assessed", which counts in the denominator, so the catch rate is 0, not undefined.
    from test_eval import eval_config

    from sciagent.evaluate import run_eval

    result = run_eval(eval_config(tmp_path, qc_config=config_with_minimum(tmp_path, 100000)))

    (case,) = result.cases
    assert (case.caught, case.other_reason, case.missed, case.not_assessed) == (0, 0, 0, 2)
    assert case.catch_rate == 0.0
    assert result.clean.not_assessed_samples == result.clean.samples > 0
    text = result.summary_md.read_text(encoding="utf-8")
    assert "| Not assessed |" in text
    assert (
        f"{result.clean.samples} of {result.clean.samples} clean samples could not be assessed"
        in text
    )


@pytest.mark.slow
def test_the_sensitivity_summary_shows_clean_samples_not_assessed(tmp_path, plink2):
    from test_sensitivity import sensitivity_config

    from sciagent.sensitivity import run_sensitivity

    config = sensitivity_config(tmp_path, [("min_retained_sites", 100000)])

    result = run_sensitivity(config)

    (variant,) = result.variants
    assert variant.clean.not_assessed_samples == variant.clean.samples
    text = result.summary_md.read_text(encoding="utf-8")
    assert "| Clean samples not assessed | 0 |" in text
    assert "not assessed |" in text.split("| undeclared duplicate |")[1].splitlines()[0]


# --- Bug-review fixes (ticket 14) -----------------------------------------------------------

REVIEW_PENDING = pytest.mark.xfail(strict=True, reason="ticket 14 bug-review fixes not built yet")


@REVIEW_PENDING
def test_the_report_does_not_say_all_checks_ran_when_too_few_sites(tmp_path, plink2):
    vcf, sheet = clean_dataset(tmp_path, 30)

    result = run_qc(vcf, sheet, config_with_minimum(tmp_path, 31), tmp_path / "out")

    text = result.report_path.read_text(encoding="utf-8")
    summary = text.split("## 2.")[0]
    assert "All checks in the spec ran." not in summary
    section_5 = text.split("## 5.")[1].split("## 6.")[0]
    assert "No sample was flagged" not in section_5
    assert "Not assessed: too few sites to assess (30 retained, minimum 31)." in section_5
    assert "T1 to T13" in text
