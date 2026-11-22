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

PENDING = pytest.mark.xfail(strict=True, reason="ticket 13: sensitivity runner not built yet")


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


@PENDING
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


@PENDING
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


@PENDING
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


@PENDING
@pytest.mark.parametrize(
    ("variants", "message"),
    [
        ([("min_mfa", 0.04)], "min_mfa"),  # a typo in the threshold name
        ([("min_maf", 0.7)], "min_maf"),  # a MAF above 0.5 is impossible
        ([("min_maf", 0.04), ("min_maf", 0.04)], "more than once"),
        ([("min_maf", 0.02)], "same as the baseline"),  # changes nothing
        ([], "no [[variant]]"),
    ],
)
def test_a_bad_variant_is_refused_before_any_work(tmp_path, variants, message):
    from sciagent.sensitivity import run_sensitivity

    config = sensitivity_config(tmp_path, variants)

    with pytest.raises(QcInputError, match=message):
        run_sensitivity(config)
    assert not (tmp_path / "sens_work").exists()


@PENDING
def test_the_command_line_reports_a_bad_config_as_an_input_error(tmp_path, capsys):
    config = sensitivity_config(tmp_path, [("min_mfa", 0.04)])

    code = main(["sensitivity", "--config", str(config)])

    assert code == 2
    assert "min_mfa" in capsys.readouterr().err
