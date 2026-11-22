"""Ticket 11: the eval runner (spec seam 3: run_eval(eval_config) -> summary tables).

A mini eval (2 seeds, small simulated datasets) keeps these tests fast. Scoring (DECISION
G-Q15): caught = the expected check flags the planted samples; caught for another reason =
another check flags them; missed = neither. False positives are flags on clean datasets.
"""

import json
import subprocess
import sys

import pytest
from conftest import DEFAULT_CONFIG
from test_simulate import _small_config

from sciagent.errors import QcInputError

NOT_YET = pytest.mark.xfail(strict=True, reason="ticket 11 not implemented yet")


def run_eval(config):
    from sciagent.evaluate import run_eval as run  # the module arrives with ticket 11

    return run(config)


def eval_config(tmp_path, qc_config=DEFAULT_CONFIG, cases=None, seeds=(1, 2)):
    """Write a mini eval config (small datasets) and return its path."""
    sim = _small_config(tmp_path)
    cases = cases or [
        '[[case]]\nname = "undeclared duplicate"\nplanted = { undeclared_duplicate = true }\n'
    ]
    text = (
        "[eval]\n"
        f"sim_config = '{sim.as_posix()}'\n"
        f"qc_config = '{qc_config.as_posix()}'\n"
        f"seeds = {list(seeds)}\n"
        f"work_dir = '{(tmp_path / 'work').as_posix()}'\n"
        f"results_dir = '{(tmp_path / 'results').as_posix()}'\n"
        "workers = 1\n\n" + "\n".join(cases)
    )
    path = tmp_path / "eval.toml"
    path.write_text(text, encoding="utf-8")
    return path


@NOT_YET
def test_an_undeclared_duplicate_is_caught_in_every_dataset(tmp_path, plink2):
    result = run_eval(eval_config(tmp_path))

    (case,) = result.cases
    assert case.name == "undeclared duplicate"
    assert (case.datasets, case.caught, case.other_reason, case.missed) == (2, 2, 0, 0)
    assert case.catch_rate == 1.0
    assert result.clean.datasets == 2


@NOT_YET
def test_a_missed_duplicate_is_scored_as_a_miss(tmp_path, plink2):
    # Planted error for the scorer: raise the duplicate bound above every duplicate's
    # kinship (about 0.48), so QC cannot report the duplicate. The eval must say "missed".
    qc = tmp_path / "qc_blind.toml"
    text = DEFAULT_CONFIG.read_text(encoding="utf-8")
    qc.write_text(
        text.replace("king_duplicate_min = 0.354", "king_duplicate_min = 0.499"), encoding="utf-8"
    )

    result = run_eval(eval_config(tmp_path, qc_config=qc))

    (case,) = result.cases
    assert case.caught == 0
    assert case.caught + case.other_reason + case.missed == 2


@NOT_YET
def test_false_positives_are_counted_on_clean_datasets(tmp_path, plink2):
    result = run_eval(eval_config(tmp_path))

    clean = result.clean
    assert clean.findings >= 0 and clean.needs_review >= 0
    # Every flag on clean data is listed with its dataset, so it can be inspected.
    assert len(clean.flags) == clean.findings + clean.needs_review


@NOT_YET
def test_the_summary_is_written_with_provenance(tmp_path, plink2):
    result = run_eval(eval_config(tmp_path))

    assert result.summary_md.exists() and result.summary_json.exists()
    record = json.loads(result.summary_json.read_text(encoding="utf-8"))
    assert record["cases"][0]["name"] == "undeclared duplicate"
    assert record["cases"][0]["catch_rate"] == 1.0
    assert {"git", "configs", "software", "seeds"} <= set(record["provenance"])
    text = result.summary_md.read_text(encoding="utf-8")
    assert "| undeclared duplicate |" in text


@NOT_YET
def test_an_unknown_planted_error_in_a_case_is_refused(tmp_path):
    config = eval_config(
        tmp_path, cases=['[[case]]\nname = "typo"\nplanted = { duplicat = true }\n']
    )

    with pytest.raises(QcInputError, match="duplicat"):
        run_eval(config)


@NOT_YET
def test_eval_command_smoke(tmp_path, plink2):
    done = subprocess.run(
        [
            sys.executable,
            "-m",
            "sciagent",
            "eval",
            "--config",
            str(eval_config(tmp_path, seeds=(1,))),
        ],
        capture_output=True,
        text=True,
    )

    assert done.returncode == 0, done.stderr
    assert "summary:" in done.stdout
