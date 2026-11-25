"""Ticket 24: a relative rule for the extreme kinship pattern (T11), as an option for the
director's measurement (DECISION, director, 2026-11-24, grilling Q2, Q16: measure first, then
decide). T18 `extreme_kinship_relative_mads` = k: 0 (default) keeps the absolute rule
(median kinship below T11 = -0.05); k > 0 replaces it: a sample is flagged when its median
kinship lies below its group's median of the per-sample medians minus k x the scaled MAD, as T8
does for F_HOM. No floor on the scaled MAD (DECISION, director, 2026-11-24); a group whose
medians have no spread is not assessed for the pattern.
"""

from pathlib import Path

import numpy as np
import pytest
from conftest import DEFAULT_QC_CONFIG, QC_TEST_CONFIG, REPO_ROOT, write_dataset

from sciagent.config import THRESHOLD_LABELS, load_config
from sciagent.errors import QcInputError
from sciagent.qc import run_qc

PATTERN = "extreme kinship pattern"


def config_with(tmp_path, drop=(), **settings):
    lines = []
    for line in QC_TEST_CONFIG.read_text(encoding="utf-8").splitlines():
        key = line.split("=")[0].strip()
        if key in drop:
            continue
        lines.append(f"{key} = {settings.pop(key)}" if key in settings else line)
    if settings:  # keys the test config does not have yet: add them to [thresholds]
        at = lines.index("[thresholds]") + 1
        lines[at:at] = [f"{key} = {value}" for key, value in settings.items()]
    path = tmp_path / "t11.toml"
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


# --- T18 in the config ------------------------------------------------------------------


def test_t18_defaults_to_the_relative_rule_at_k_3():
    # Ticket 26 (DECISION, director, 2026-11-25): the relative rule at k = 3 is the
    # default, in the QC config and in the eval's copy of it.
    assert load_config(DEFAULT_QC_CONFIG)["extreme_kinship_relative_mads"] == 3
    assert load_config(REPO_ROOT / "evals" / "qc_eval.toml")["extreme_kinship_relative_mads"] == 3
    assert THRESHOLD_LABELS["extreme_kinship_relative_mads"] == "T18"


def test_a_config_without_t18_keeps_the_absolute_rule(tmp_path):
    # DECISION (director, 2026-11-25, ticket 26): a config without the T18 line keeps
    # the absolute rule, so an older config reproduces its results.
    path = config_with(tmp_path, drop=("extreme_kinship_relative_mads",))
    assert "extreme_kinship_relative_mads" not in path.read_text(encoding="utf-8")

    assert load_config(path)["extreme_kinship_relative_mads"] == 0


def test_a_negative_k_is_refused(tmp_path):
    with pytest.raises(QcInputError, match="extreme_kinship_relative_mads = -1 is not possible"):
        load_config(config_with(tmp_path, extreme_kinship_relative_mads=-1))


# --- The rule (pure function) -----------------------------------------------------------


def test_the_relative_limit_is_a_known_answer():
    # Medians -0.08 ... -0.12 and one at -0.40: median -0.105; absolute deviations 0.025,
    # 0.015, 0.005, 0.005, 0.015, 0.295 -> MAD 0.015, scaled 1.4826 x 0.015 = 0.022239;
    # limit at k = 3: -0.105 - 3 x 0.022239 = -0.171717.
    from sciagent.pairchecks import relative_limit

    limit, centre, scaled_mad = relative_limit([-0.08, -0.09, -0.10, -0.11, -0.12, -0.40], 3.0)

    assert centre == pytest.approx(-0.105)
    assert scaled_mad == pytest.approx(0.022239)
    assert limit == pytest.approx(-0.171717, abs=1e-6)


def test_medians_without_spread_give_no_limit():
    from sciagent.pairchecks import relative_limit

    assert relative_limit([-0.1, -0.1, -0.1, -0.1, -0.1], 3.0) is None


# --- Through the QC run -----------------------------------------------------------------


def shifted_group(tmp_path):
    """One sampling group of 21: g1-g10 from subpopulation A, g11-g20 from subpopulation B
    (allele frequencies drift sd 0.15 from a common base), so every sample's median kinship
    within the group is negative (Wahlund effect: -0.065 to -0.129); g21 comes from a third,
    more distant population (median about -0.33): the true outlier."""
    rng = np.random.default_rng(24)
    n_sites = 2000
    p = rng.uniform(0.2, 0.8, n_sites)

    def drift(sd):
        return np.clip(p + rng.normal(0, sd, n_sites), 0.02, 0.98)

    pa, pb, pc = drift(0.15), drift(0.15), drift(0.3)
    genotypes = np.column_stack(
        [
            rng.binomial(2, pa[:, None], (n_sites, 10)),
            rng.binomial(2, pb[:, None], (n_sites, 10)),
            rng.binomial(2, pc[:, None], (n_sites, 1)),
        ]
    )
    chroms = [f"c{i}" for i in range(n_sites)]
    return write_dataset(tmp_path, [("g", 21)], genotypes, chroms=chroms)


def flagged(result):
    return sorted(
        (f.sample_a for f in result.pair_checks.flags if f.check == PATTERN),
        key=lambda s: int(s[1:]),
    )


def test_a_shifted_group_the_absolute_rule_flags_all_the_relative_rule_only_the_outlier(
    tmp_path, plink2
):
    # Known answer (ticket 24): the group's median kinship is shifted down as a whole.
    vcf, sheet = shifted_group(tmp_path)

    # Ticket 26: the default is now the relative rule, so the absolute rule is set.
    absolute = run_qc(
        vcf,
        sheet,
        config_with(tmp_path, extreme_kinship_relative_mads=0),
        tmp_path / "absolute",
        pca=False,
        pdf=False,
    )
    relative = run_qc(
        vcf,
        sheet,
        config_with(tmp_path, extreme_kinship_relative_mads=3.0),
        tmp_path / "relative",
        pca=False,
        pdf=False,
    )

    assert flagged(absolute) == [f"g{k}" for k in range(1, 22)]
    assert flagged(relative) == ["g21"]
    (flag,) = [f for f in relative.pair_checks.flags if f.check == PATTERN]
    assert "scaled MAD" in flag.threshold and "k = 3" in flag.threshold


def test_the_report_names_the_rule_and_its_values(tmp_path, plink2):
    # Planted error: the report's method notes quoted T11 as -0.05 whatever the config said.
    vcf, sheet = shifted_group(tmp_path)

    absolute = run_qc(
        vcf,
        sheet,
        # Ticket 26: the default is now the relative rule, so the absolute rule is set.
        config_with(tmp_path, extreme_kinship_median=-0.06, extreme_kinship_relative_mads=0),
        tmp_path / "absolute",
        pca=False,
        pdf=False,
    )
    relative = run_qc(
        vcf,
        sheet,
        config_with(tmp_path, extreme_kinship_relative_mads=3.0),
        tmp_path / "relative",
        pca=False,
        pdf=False,
    )

    text = absolute.report_path.read_text(encoding="utf-8")
    assert "T11 (median kinship -0.06)" in text and "-0.05" not in text.split("## 8.")[1]
    text = relative.report_path.read_text(encoding="utf-8")
    choices = text.split("## 8.")[1].split("## 9.")[0]
    assert "relative rule" in choices and "T18" in choices and "k = 3" in choices


def test_the_comparison_config_runs_the_absolute_rule_and_k_2_and_4(monkeypatch):
    # Ticket 26: the baseline is now k = 3, so the comparison varies 0 (absolute), 2, 4.
    from sciagent.sensitivity import load_sensitivity_config

    monkeypatch.chdir(REPO_ROOT)  # the config's paths are relative to the repository root
    config = load_sensitivity_config(Path("evals/t11_rule.toml"))

    variants = [(v["threshold"], v["value"]) for v in config["variants"]]
    assert variants == [("extreme_kinship_relative_mads", k) for k in (0.0, 2.0, 4.0)]


def test_a_group_without_a_relative_limit_is_reported_not_assessed(tmp_path, plink2, monkeypatch):
    # Planted error (review finding): when a group gets no relative limit (no spread, or no
    # median values), it is named as not assessed in section 7 and nothing is flagged.
    import sciagent.pairchecks

    monkeypatch.setattr(sciagent.pairchecks, "relative_limit", lambda medians, k: None)
    vcf, sheet = shifted_group(tmp_path)

    result = run_qc(
        vcf,
        sheet,
        config_with(tmp_path, extreme_kinship_relative_mads=3.0),
        tmp_path / "out",
        pca=False,
        pdf=False,
    )

    assert flagged(result) == []
    assert result.pair_checks.kinship_pattern_no_spread == ["g"]
    section = result.report_path.read_text(encoding="utf-8").split("## 7.")[1].split("## 8.")[0]
    # Since the bug review, a group without enough medians has its own message (T12).
    assert "median kinships have no spread" in section


def test_a_group_with_fewer_than_t12_medians_is_not_assessed(tmp_path, plink2):
    # Planted error (bug review; DECISION, director, 2026-11-24): T17 = 3000 leaves every pair
    # of the 2000-site group not assessed, so no sample has a median kinship. Under the
    # relative rule the group needs at least T12 medians: it is "not assessed (fewer than T12
    # median kinships)", not "no spread", and nothing is flagged.
    vcf, sheet = shifted_group(tmp_path)

    result = run_qc(
        vcf,
        sheet,
        config_with(tmp_path, extreme_kinship_relative_mads=3.0, min_shared_sites=3000),
        tmp_path / "out",
        pca=False,
        pdf=False,
    )

    assert flagged(result) == []
    assert result.pair_checks.kinship_pattern_too_few_medians == ["g"]
    assert result.pair_checks.kinship_pattern_no_spread == []
    section = result.report_path.read_text(encoding="utf-8").split("## 7.")[1].split("## 8.")[0]
    assert "fewer than T12 median kinships" in section
