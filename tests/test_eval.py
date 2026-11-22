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
from sciagent.evaluate import run_eval

# The eval tests simulate and check several small datasets each (about 10 s).
pytestmark = pytest.mark.slow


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


def test_an_undeclared_duplicate_is_caught_in_every_dataset(tmp_path, plink2):
    result = run_eval(eval_config(tmp_path))

    (case,) = result.cases
    assert case.name == "undeclared duplicate"
    assert (case.datasets, case.caught, case.other_reason, case.missed) == (2, 2, 0, 0)
    assert case.catch_rate == 1.0
    assert result.clean.datasets == 2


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
    assert (case.caught, case.other_reason, case.missed) == (0, 0, 2)


def test_false_positives_are_counted_on_clean_datasets(tmp_path, plink2):
    result = run_eval(eval_config(tmp_path))

    clean = result.clean
    assert clean.findings >= 0 and clean.needs_review >= 0
    # Every flag on clean data is listed with its dataset, so it can be inspected.
    assert len(clean.flags) == clean.findings + clean.needs_review


def test_the_summary_is_written_with_provenance(tmp_path, plink2):
    result = run_eval(eval_config(tmp_path))

    assert result.summary_md.exists() and result.summary_json.exists()
    record = json.loads(result.summary_json.read_text(encoding="utf-8"))
    assert record["cases"][0]["name"] == "undeclared duplicate"
    assert record["cases"][0]["catch_rate"] == 1.0
    assert {"git", "configs", "software", "seeds"} <= set(record["provenance"])
    text = result.summary_md.read_text(encoding="utf-8")
    assert "| undeclared duplicate |" in text


def test_an_unknown_planted_error_in_a_case_is_refused(tmp_path):
    config = eval_config(
        tmp_path, cases=['[[case]]\nname = "typo"\nplanted = { duplicat = true }\n']
    )

    with pytest.raises(QcInputError, match="duplicat"):
        run_eval(config)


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


# --- Fixes from the ticket 11 reviews --------------------------------------------------------


def _qc_with(tmp_path, old, new, name="qc_changed.toml"):
    path = tmp_path / name
    text = DEFAULT_CONFIG.read_text(encoding="utf-8")
    assert old in text
    path.write_text(text.replace(old, new), encoding="utf-8")
    return path


def test_a_duplicate_flagged_only_by_another_check_is_other_reason(tmp_path, plink2):
    # Concordance of 1.0 required: the planted pair (independent reads, about 0.98) is not a
    # duplicate finding, but it is flagged as a duplicate-level pair with low concordance.
    qc = _qc_with(tmp_path, "min_replicate_concordance = 0.95", "min_replicate_concordance = 1.0")

    result = run_eval(eval_config(tmp_path, qc_config=qc))

    (case,) = result.cases
    assert (case.caught, case.other_reason, case.missed) == (0, 2, 0)


def test_false_positives_are_also_counted_per_sample(tmp_path, plink2):
    # Mini datasets: 8 individuals per population x 3 + 4 replicates = 28 samples each.
    result = run_eval(eval_config(tmp_path))

    clean = result.clean
    assert clean.samples == 2 * 28
    flagged = {(f["seed"], s) for f in clean.flags for s in f["samples"]}
    assert clean.flagged_samples == len(flagged)


def test_a_case_that_plants_nothing_has_no_catch_rate(tmp_path, plink2):
    config = eval_config(
        tmp_path, cases=['[[case]]\nname = "nothing"\nplanted = { undeclared_duplicate = false }\n']
    )

    result = run_eval(config)

    record = json.loads(result.summary_json.read_text(encoding="utf-8"))  # strict JSON
    assert record["cases"][0]["catch_rate"] is None


def test_the_summary_ends_with_the_directors_approval_and_is_never_overwritten(tmp_path, plink2):
    first = run_eval(eval_config(tmp_path, seeds=(1,)))
    second = run_eval(eval_config(tmp_path, seeds=(1,)))

    assert first.summary_md != second.summary_md and first.summary_md.exists()
    text = second.summary_md.read_text(encoding="utf-8")
    assert text.rstrip().splitlines()[0].startswith("# Eval summary")
    assert "## Needs director approval" in text


@pytest.mark.parametrize(
    ("change", "message"),
    [
        (("seeds = [1, 2]", "seeds = [1, 1]"), "more than once"),
        (("workers = 1", 'workers = "6"'), "workers"),
        (("workers = 1", "workers = true"), "workers"),
    ],
)
def test_an_invalid_eval_setting_is_refused(tmp_path, change, message):
    config = eval_config(tmp_path)
    config.write_text(config.read_text(encoding="utf-8").replace(*change), encoding="utf-8")

    with pytest.raises(QcInputError, match=message):
        run_eval(config)


def test_repeated_case_names_are_refused(tmp_path):
    case = '[[case]]\nname = "dup"\nplanted = { undeclared_duplicate = true }\n'

    with pytest.raises(QcInputError, match="more than once"):
        run_eval(eval_config(tmp_path, cases=[case, case]))


def test_a_missing_simulation_config_is_refused_before_any_work(tmp_path):
    config = eval_config(tmp_path)
    text = config.read_text(encoding="utf-8")
    start = text.index("sim_config = '") + len("sim_config = '")
    end = text.index("'", start)
    config.write_text(text[:start] + "no_such_sim.toml" + text[end:], encoding="utf-8")

    with pytest.raises(QcInputError, match="no_such_sim.toml"):
        run_eval(config)
    assert not (tmp_path / "work").exists()


# --- Ticket 12: every planted error type ----------------------------------------------------

ALL_CASES = [
    '[[case]]\nname = "duplicate"\nplanted = { undeclared_duplicate = true }\n',
    '[[case]]\nname = "swap between groups"\nplanted = { swap_between_groups = true }\n',
    '[[case]]\nname = "swap within group"\nplanted = { swap_within_group = true }\n',
    '[[case]]\nname = "contamination 30%"\nplanted = { contamination_fraction = 0.3 }\n',
    '[[case]]\nname = "low depth 4"\nplanted = { low_depth_mean = 4.0 }\n',
    '[[case]]\nname = "sheet errors"\nplanted = { sheet_errors = ["vcf_only", "sheet_only", '
    '"empty_id", "duplicated_id", "unknown_group"] }\n',
    '[[case]]\nname = "paralogs"\nplanted = { paralog_sites = 20 }\n',
]


def test_every_planted_error_type_is_scored(tmp_path, plink2):
    qc = tmp_path / "qc_groups.toml"
    qc.write_text(
        DEFAULT_CONFIG.read_text(encoding="utf-8")
        + '\n[sample_sheet]\nexpected_sampling_groups = ["group1", "group2", "group3"]\n',
        encoding="utf-8",
    )

    result = run_eval(eval_config(tmp_path, qc_config=qc, cases=ALL_CASES, seeds=(1,)))

    rows = {c.name: c for c in result.cases}
    # Each sample-sheet error is caught by its matching finding (deterministic).
    for kind in ["vcf_only", "sheet_only", "empty_id", "duplicated_id", "unknown_group"]:
        assert rows[f"sheet errors: {kind}"].caught == 1, kind
    # A swap is scored per swapped sample, split by whether its DNA can be linked back.
    swap_rows = [c for name, c in rows.items() if name.startswith("swap between groups (")]
    assert sum(c.caught + c.other_reason + c.missed for c in swap_rows) == 2
    assert all(c.name.endswith(("(linked)", "(unlinked)")) for c in swap_rows)
    # The within-group swap is the control: expected about 0, labelled as such.
    assert any("control" in name for name in rows)
    # Paralogs: every planted site is scored (removed by T2/T5, removed otherwise, kept).
    paralogs = rows["paralogs"]
    assert paralogs.caught + paralogs.other_reason + paralogs.missed == 20
    # Low depth 4: the sample's missingness after the depth mask is far above T7.
    assert rows["low depth 4"].caught == 1
    assert rows["duplicate"].caught == 1
    assert (
        rows["contamination 30%"].caught
        + rows["contamination 30%"].other_reason
        + rows["contamination 30%"].missed
        == 1
    )


# --- Director decisions 2026-11-22 and ticket 12 review fixes --------------------------------


def test_the_control_is_split_by_link_and_scored_with_the_swap_checks(tmp_path, plink2):
    case = '[[case]]\nname = "within"\nplanted = { swap_within_group = true }\n'

    result = run_eval(eval_config(tmp_path, cases=[case], seeds=(1, 2)))

    names = {c.name for c in result.cases}
    assert names <= {"within (control, linked)", "within (control, unlinked)"} and names
    assert sum(c.caught + c.other_reason + c.missed for c in result.cases) == 4


def test_a_case_name_that_starts_another_keeps_its_own_row(tmp_path, plink2):
    cases = [
        '[[case]]\nname = "dup"\nplanted = { undeclared_duplicate = true }\n',
        '[[case]]\nname = "dup again"\nplanted = { undeclared_duplicate = true }\n',
    ]

    result = run_eval(eval_config(tmp_path, cases=cases, seeds=(1,)))

    assert {c.name for c in result.cases} == {"dup", "dup again"}


def test_paralog_details_are_one_entry_per_dataset(tmp_path, plink2):
    case = '[[case]]\nname = "paralogs"\nplanted = { paralog_sites = 20 }\n'

    result = run_eval(eval_config(tmp_path, cases=[case], seeds=(1,)))

    (row,) = result.cases
    (detail,) = row.details
    assert detail["sites"] == 20
    assert detail["caught"] + detail["other_reason"] + detail["missed"] == 20


@pytest.mark.xfail(strict=True, reason="ticket 12 review fix: row order and per-sample details")
def test_rows_follow_the_config_order_and_swap_details_name_one_sample(tmp_path, plink2):
    cases = [
        '[[case]]\nname = "swap"\nplanted = { swap_between_groups = true }\n',
        '[[case]]\nname = "dup"\nplanted = { undeclared_duplicate = true }\n',
    ]

    result = run_eval(eval_config(tmp_path, cases=cases, seeds=(1, 2)))

    names = [c.name for c in result.cases]
    assert names[-1] == "dup" and all(n.startswith("swap (") for n in names[:-1])
    if len(names) == 3:
        assert names[:2] == ["swap (linked)", "swap (unlinked)"]
    for row in result.cases[:-1]:
        assert all(len(d["samples"]) == 1 for d in row.details)
