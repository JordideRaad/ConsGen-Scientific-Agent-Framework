"""Ticket 13: one-at-a-time sensitivity analysis (DECISION G-Q13, G-Q17; director,
2026-11-22). Seam: run_sensitivity(config) -> the eval scores at the baseline thresholds and
at each variant, where a variant changes exactly one threshold of the eval's QC config.

The datasets are simulated once and every QC run uses the same ones, so a change in a
catch rate comes from the threshold alone. A mini eval (2 seeds, small datasets) keeps the
runs short.
"""

import json

import pytest
from test_eval import eval_config

from sciagent.cli import main
from sciagent.errors import QcInputError


def sensitivity_config(tmp_path, variants, eval_path=None):
    """Write a sensitivity config over the mini eval; variants: [(threshold, value)]."""
    eval_path = eval_path or eval_config(tmp_path)
    text = (
        "[sensitivity]\n"
        f"eval_config = '{eval_path.as_posix()}'\n"
        f"work_dir = '{(tmp_path / 'sens_work').as_posix()}'\n"
        f"results_dir = '{(tmp_path / 'sens_results').as_posix()}'\n"
    )
    for threshold, value in variants:
        text += f'\n[[variant]]\nthreshold = "{threshold}"\nvalue = {value}\nnote = "test"\n'
    path = tmp_path / "sensitivity.toml"
    path.write_text(text, encoding="utf-8")
    return path


def _rate(scores, name):
    return next(c for c in scores.cases if c.name == name).catch_rate


@pytest.mark.slow
def test_a_threshold_that_blinds_a_check_is_named_most_sensitive(tmp_path, plink2):
    # Known answer: at king_duplicate_min = 0.499 no duplicate (KING about 0.48) reaches the
    # duplicate bin, so the catch rate falls from 1.0 to 0.0, a change of -1.0. Doubling
    # T4 (MAF 0.02 -> 0.04) leaves the duplicate far above the bin.
    from sciagent.sensitivity import run_sensitivity

    config = sensitivity_config(tmp_path, [("king_duplicate_min", 0.499), ("min_maf", 0.04)])

    result = run_sensitivity(config)

    assert _rate(result.baseline, "undeclared duplicate") == 1.0
    blind, maf = result.variants
    assert (blind.threshold, blind.value) == ("king_duplicate_min", 0.499)
    assert _rate(blind, "undeclared duplicate") == 0.0
    assert _rate(maf, "undeclared duplicate") == 1.0
    top = result.ranking[0]
    assert (top.threshold, top.row, top.value) == (
        "king_duplicate_min",
        "undeclared duplicate",
        0.499,
    )
    assert top.change == pytest.approx(-1.0)


@pytest.mark.slow
def test_datasets_are_simulated_once_and_each_variant_changes_one_threshold(tmp_path, plink2):
    from sciagent.sensitivity import run_sensitivity

    config = sensitivity_config(tmp_path, [("min_maf", 0.01), ("het_outlier_mads", 6.0)])

    result = run_sensitivity(config)

    record = json.loads(result.summary_json.read_text(encoding="utf-8"))
    provenance = record["provenance"]
    # 2 seeds x (1 case + the clean dataset) = 4 datasets; 3 QC runs on each.
    assert provenance["datasets_simulated"] == 4
    assert provenance["qc_runs"] == 12
    base = provenance["baseline"]["thresholds"]
    for variant in provenance["variants"]:
        changed = {k for k, v in variant["thresholds"].items() if base.get(k) != v}
        assert changed == {variant["threshold"]}
        assert len(variant["qc_config"]["sha256"]) == 64


@pytest.mark.slow
def test_the_summary_ranks_thresholds_and_ends_with_the_approval(tmp_path, plink2):
    from sciagent.sensitivity import run_sensitivity

    config = sensitivity_config(tmp_path, [("king_duplicate_min", 0.499)])

    result = run_sensitivity(config)

    text = result.summary_md.read_text(encoding="utf-8")
    assert "## Most sensitive thresholds" in text
    assert "king_duplicate_min" in text
    assert "False-positive share" in text
    assert "Clean samples flagged" in text
    assert text.rstrip().splitlines()[-1].startswith("Date:")
    assert "## Needs director approval" in text


# --- Refused before any work (fast: no simulation, no PLINK 2) ------------------------------


@pytest.mark.parametrize(
    ("variants", "message"),
    [
        ([("min_mfa", 0.04)], "min_mfa"),  # a typo in the threshold name
        ([("min_maf", 0.7)], "min_maf"),  # a MAF above 0.5 is impossible
        ([("min_maf", 0.04), ("min_maf", 0.04)], "more than once"),
        ([("min_maf", 0.02)], "same as the baseline"),  # changes nothing
        ([], r"no \[\[variant\]\]"),
    ],
)
def test_a_bad_variant_is_refused_before_any_work(tmp_path, variants, message):
    from sciagent.sensitivity import run_sensitivity

    config = sensitivity_config(tmp_path, variants)

    with pytest.raises(QcInputError, match=message):
        run_sensitivity(config)
    assert not (tmp_path / "sens_work").exists()


def test_the_command_line_reports_a_bad_config_as_an_input_error(tmp_path, capsys):
    config = sensitivity_config(tmp_path, [("min_mfa", 0.04)])

    code = main(["sensitivity", "--config", str(config)])

    assert code == 2
    assert "min_mfa" in capsys.readouterr().err


# --- Director decisions 2026-11-22 (review of ticket 13): ranking and labels --------------


def _scores(rates, flagged=0, samples=100):
    """Scores with the given catch rates (name -> (caught, scored)) and clean flags."""
    from sciagent.evaluate import CaseResult, CleanResult

    cases = [CaseResult(name, 1, caught, 0, n - caught) for name, (caught, n) in rates.items()]
    return cases, CleanResult(datasets=1, samples=samples, flagged_samples=flagged)


def test_the_ranking_leaves_out_the_control_and_lists_the_three_largest_rows():
    # Known answer. Baseline: duplicate 10/10, contamination 7/10, low depth 10/10,
    # control 0/10, 5 of 100 clean samples flagged. The variant changes the control the
    # most (+1.0), but the control is left out (DECISION, director, 2026-11-22). Remaining
    # changes: contamination +0.3, false-positive share +0.2, duplicate -0.1, low depth 0.
    from sciagent.sensitivity import Scores, VariantResult, rank_thresholds

    rates = {
        "undeclared duplicate": (10, 10),
        "contamination 10%": (7, 10),
        "low depth 4": (10, 10),
        "swap within group (control, unlinked)": (0, 10),
    }
    baseline = Scores(*_scores(rates, flagged=5))
    changed = dict(rates)
    changed |= {
        "undeclared duplicate": (9, 10),
        "contamination 10%": (10, 10),
        "swap within group (control, unlinked)": (10, 10),
    }
    variant = VariantResult(
        *_scores(changed, flagged=25), threshold="het_outlier_mads", value=1.5, note=""
    )

    (entry,) = rank_thresholds(baseline, [variant])

    assert (entry.row, entry.change) == ("contamination 10%", pytest.approx(0.3))
    assert [(r.row, round(r.change, 6)) for r in entry.top_rows] == [
        ("contamination 10%", 0.3),
        ("False-positive share", 0.2),
        ("undeclared duplicate", -0.1),
    ]
    assert entry.label == "T8"


def test_every_threshold_has_a_t_number_label_and_the_floor_is_the_t8_floor():
    from sciagent.config import THRESHOLD_LABELS, THRESHOLD_TYPES

    assert set(THRESHOLD_LABELS) == set(THRESHOLD_TYPES)
    assert THRESHOLD_LABELS["min_genotype_depth"] == "T1"
    assert THRESHOLD_LABELS["extreme_kinship_median"] == "T11"
    assert THRESHOLD_LABELS["het_outlier_min_scaled_mad"] == "T8 floor"


@pytest.mark.slow
def test_the_summary_names_the_floor_as_the_t8_floor(tmp_path, plink2):
    from sciagent.sensitivity import run_sensitivity

    config = sensitivity_config(tmp_path, [("het_outlier_min_scaled_mad", 0.02)])

    text = run_sensitivity(config).summary_md.read_text(encoding="utf-8")

    assert "T8 floor (`het_outlier_min_scaled_mad`)" in text


@pytest.mark.parametrize(
    ("variant_text", "message"),
    [
        pytest.param(
            'threshold = "min_maf"\nvalue = [0.01, 0.04]\nnote = "x"',
            "one number",
        ),
        pytest.param('threshold = "min_maf"\nvalue = true\nnote = "x"', "one number"),
        ('threshold = 4\nvalue = 0.04\nnote = "x"', "unknown threshold"),
        pytest.param('threshold = "min_maf"\nvalue = 0.04\nnote = 1', "note"),
    ],
)
def test_a_badly_typed_variant_is_an_input_error_not_a_crash(tmp_path, variant_text, message):
    from sciagent.sensitivity import run_sensitivity

    config = sensitivity_config(tmp_path, [])
    text = config.read_text(encoding="utf-8") + "\n[[variant]]\n" + variant_text + "\n"
    config.write_text(text, encoding="utf-8")

    with pytest.raises(QcInputError, match=message):
        run_sensitivity(config)


def test_a_path_setting_that_is_not_text_is_an_input_error(tmp_path):
    from sciagent.sensitivity import run_sensitivity

    config = sensitivity_config(tmp_path, [("min_maf", 0.04)])
    text = config.read_text(encoding="utf-8")
    config.write_text(text.replace("work_dir = '", "work_dir = 5\n# '"), encoding="utf-8")

    with pytest.raises(QcInputError, match="work_dir"):
        run_sensitivity(config)


@pytest.mark.slow
def test_variant_folders_are_named_by_threshold_and_value(tmp_path, plink2):
    # Folders named by position would mix runs when the config is reordered.
    from sciagent.sensitivity import run_sensitivity

    config = sensitivity_config(tmp_path, [("min_maf", 0.04)])

    result = run_sensitivity(config)

    seed_folder = tmp_path / "sens_work" / "undeclared_duplicate" / "seed1"
    assert (seed_folder / "qc_baseline").is_dir()
    assert (seed_folder / "qc_min_maf_0.04").is_dir()
    record = json.loads(result.summary_json.read_text(encoding="utf-8"))
    assert "filtered VCF" in record["provenance"]["removed_after_each_run"]


@pytest.mark.xfail(strict=True, reason="ticket 14 decision Q1 not built yet")
def test_a_false_positive_drop_from_unassessed_samples_is_not_ranked():
    # Known answer (DECISION, director, 2026-11-22): the variant leaves every clean sample
    # unassessed, so its false-positive share falls from 0.30 to 0.00. That drop is an
    # artefact and is left out; the catch-rate drop (10/10 to 0/10, -1.0) stays.
    from sciagent.sensitivity import Scores, VariantResult, rank_thresholds

    baseline = Scores(*_scores({"undeclared duplicate": (10, 10)}, flagged=30))
    cases, clean = _scores({"undeclared duplicate": (0, 10)}, flagged=0)
    clean.not_assessed_samples = clean.samples
    variant = VariantResult(cases, clean, threshold="min_genotype_depth", value=10, note="")

    (entry,) = rank_thresholds(baseline, [variant])

    assert [(r.row, r.change) for r in entry.top_rows] == [("undeclared duplicate", -1.0)]
