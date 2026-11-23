"""Ticket 15: Slice 1 close-out (DECISION, director, 2026-11-23).

Q1: `sciagent simulate --seed N --out DIR` writes one clean simulated dataset, so a new user
has something to run `sciagent qc` on. Q2: each eval and sensitivity run clears its own
dataset folders before it starts, so the work folder no longer grows with every run. The
eval and sensitivity summaries are written with LF line endings.
"""

import json

import pytest
from conftest import QC_TEST_CONFIG
from test_simulate import _small_config

from sciagent.cli import main

# --- Q1: sciagent simulate --------------------------------------------------------------


def test_simulate_writes_one_clean_dataset(tmp_path, capsys):
    out = tmp_path / "dataset"

    code = main(
        ["simulate", "--seed", "3", "--out", str(out), "--config", str(_small_config(tmp_path))]
    )

    assert code == 0
    printed = capsys.readouterr().out
    vcf, sheet, truth = (out / f"sim_seed3{s}" for s in (".vcf", "_samples.csv", "_truth.json"))
    assert vcf.is_file() and sheet.is_file() and truth.is_file()
    assert f"vcf: {vcf}" in printed and f"samples: {sheet}" in printed
    record = json.loads(truth.read_text(encoding="utf-8"))
    assert record["seed"] == 3
    assert record["planted_errors"] == []  # clean: nothing planted


def test_simulate_with_the_same_seed_gives_the_same_vcf(tmp_path):
    config = str(_small_config(tmp_path))
    for name in ("a", "b"):
        assert (
            main(["simulate", "--seed", "5", "--out", str(tmp_path / name), "--config", config])
            == 0
        )

    first = (tmp_path / "a" / "sim_seed5.vcf").read_bytes()
    assert first == (tmp_path / "b" / "sim_seed5.vcf").read_bytes()


def test_a_simulated_dataset_runs_through_sciagent_qc(tmp_path, plink2):
    out = tmp_path / "dataset"
    main(["simulate", "--seed", "1", "--out", str(out), "--config", str(_small_config(tmp_path))])

    code = main(
        [
            "qc",
            "--vcf", str(out / "sim_seed1.vcf"),
            "--samples", str(out / "sim_seed1_samples.csv"),
            "--config", str(QC_TEST_CONFIG),
            "--out", str(tmp_path / "qc"),
        ]
    )  # fmt: skip

    assert code == 0
    assert len(list((tmp_path / "qc").glob("qc_*.md"))) == 1


def test_simulate_reports_a_bad_config_as_an_input_error(tmp_path, capsys):
    bad = tmp_path / "bad.toml"
    bad.write_text("[simulation]\nn_sites = -1\n", encoding="utf-8")

    code = main(["simulate", "--seed", "1", "--out", str(tmp_path / "out"), "--config", str(bad)])

    assert code == 2
    assert "error:" in capsys.readouterr().err


# --- Q2 and line endings: the eval -----------------------------------------------------


@pytest.mark.slow
def test_a_second_eval_run_replaces_the_first_and_leaves_other_files_alone(tmp_path, plink2):
    from test_eval import eval_config

    from sciagent.evaluate import run_eval

    config = eval_config(tmp_path, seeds=(1,))
    keep = tmp_path / "work" / "notes.txt"  # in work_dir, but not a dataset folder
    keep.parent.mkdir(parents=True)
    keep.write_text("keep me", encoding="utf-8")

    run_eval(config)
    result = run_eval(config)

    for folder in (tmp_path / "work").glob("*/seed1/qc"):
        assert len(list(folder.glob("qc_*.md"))) == 1, folder
    assert keep.read_text(encoding="utf-8") == "keep me"
    for path in (result.summary_md, result.summary_json):
        assert b"\r\n" not in path.read_bytes(), path


# --- Q2 and line endings: the sensitivity analysis ---------------------------------------


@pytest.mark.slow
def test_a_second_sensitivity_run_replaces_the_first(tmp_path, plink2):
    from test_sensitivity import sensitivity_config

    from sciagent.sensitivity import run_sensitivity

    config = sensitivity_config(tmp_path, [("min_maf", 0.04)])

    run_sensitivity(config)
    result = run_sensitivity(config)

    folders = list((tmp_path / "sens_work").glob("*/seed*/qc_*"))
    assert folders
    for folder in folders:
        assert len(list(folder.glob("qc_*.md"))) == 1, folder
    for path in (result.summary_md, result.summary_json):
        assert b"\r\n" not in path.read_bytes(), path


# --- Review findings (ticket 15) --------------------------------------------------------


@pytest.mark.parametrize("name", ["clean", "Clean!"])
def test_a_case_cannot_share_the_clean_datasets_folder(tmp_path, name):
    # Planted error: a case named "clean" would map to work/clean/seed<N>, the clean
    # dataset's folder, so the two runs would clear and overwrite each other.
    from test_eval import eval_config

    from sciagent.errors import QcInputError
    from sciagent.evaluate import run_eval

    case = f'[[case]]\nname = "{name}"\nplanted = {{ undeclared_duplicate = true }}\n'
    config = eval_config(tmp_path, cases=[case])

    with pytest.raises(QcInputError, match="clean"):
        run_eval(config)
    assert not (tmp_path / "work").exists()


def test_an_eval_work_folder_in_raw_data_is_refused(tmp_path):
    # Raw data is read-only (CLAUDE.md rule 7); the eval clears folders in its work_dir.
    from test_eval import eval_config

    from sciagent.errors import QcInputError
    from sciagent.evaluate import run_eval

    config = eval_config(tmp_path)
    raw = (tmp_path / "data" / "raw").as_posix()
    text = config.read_text(encoding="utf-8").replace((tmp_path / "work").as_posix(), raw)
    config.write_text(text, encoding="utf-8")

    with pytest.raises(QcInputError, match="data/raw"):
        run_eval(config)
    assert not (tmp_path / "data").exists()


def test_a_sensitivity_work_folder_in_raw_data_is_refused(tmp_path):
    from test_sensitivity import sensitivity_config

    from sciagent.errors import QcInputError
    from sciagent.sensitivity import run_sensitivity

    config = sensitivity_config(tmp_path, [("min_maf", 0.04)])
    raw = (tmp_path / "data" / "raw").as_posix()
    text = config.read_text(encoding="utf-8").replace((tmp_path / "sens_work").as_posix(), raw)
    config.write_text(text, encoding="utf-8")

    with pytest.raises(QcInputError, match="data/raw"):
        run_sensitivity(config)
    assert not (tmp_path / "data").exists()


def test_simulate_refuses_a_folder_that_is_not_empty(tmp_path, capsys):
    # A dataset in data/raw/ must not be silently replaced (rule 7).
    out = tmp_path / "dataset"
    out.mkdir()
    (out / "existing.vcf").write_text("keep me", encoding="utf-8")

    code = main(
        ["simulate", "--seed", "1", "--out", str(out), "--config", str(_small_config(tmp_path))]
    )

    assert code == 2
    assert "not empty" in capsys.readouterr().err
    assert [p.name for p in out.iterdir()] == ["existing.vcf"]


# --- Bug-review findings (ticket 15) ----------------------------------------------------

BUG_XFAIL = pytest.mark.xfail(strict=True, reason="ticket 15 bug review: not implemented yet")


@BUG_XFAIL
def test_a_case_folder_that_lands_in_raw_data_is_refused(tmp_path):
    # Planted error: work_dir = <tmp>/data and a case named "raw" would put the dataset
    # folders, which each run clears, in <tmp>/data/raw/.
    from test_eval import eval_config

    from sciagent.errors import QcInputError
    from sciagent.evaluate import run_eval

    case = '[[case]]\nname = "raw"\nplanted = { undeclared_duplicate = true }\n'
    config = eval_config(tmp_path, cases=[case])
    text = config.read_text(encoding="utf-8")
    text = text.replace((tmp_path / "work").as_posix(), (tmp_path / "data").as_posix())
    config.write_text(text, encoding="utf-8")

    with pytest.raises(QcInputError, match="data/raw"):
        run_eval(config)
    assert not (tmp_path / "data").exists()


@BUG_XFAIL
def test_sensitivity_and_eval_may_not_share_a_work_folder(tmp_path):
    # Each clears its own dataset folders, so a shared work_dir would wipe the other's runs.
    from test_eval import eval_config
    from test_sensitivity import sensitivity_config

    from sciagent.errors import QcInputError
    from sciagent.sensitivity import run_sensitivity

    config = sensitivity_config(tmp_path, [("min_maf", 0.04)], eval_path=eval_config(tmp_path))
    text = config.read_text(encoding="utf-8")
    text = text.replace((tmp_path / "sens_work").as_posix(), (tmp_path / "work").as_posix())
    config.write_text(text, encoding="utf-8")

    with pytest.raises(QcInputError, match="work_dir"):
        run_sensitivity(config)


@BUG_XFAIL
@pytest.mark.parametrize("problem", ["out_is_a_file", "negative_seed"])
def test_simulate_reports_a_bad_argument_as_an_input_error(tmp_path, capsys, problem):
    out, seed = tmp_path / "dataset", "1"
    if problem == "out_is_a_file":
        out.write_text("not a folder", encoding="utf-8")
    else:
        seed = "-1"

    code = main(
        ["simulate", "--seed", seed, "--out", str(out), "--config", str(_small_config(tmp_path))]
    )

    assert code == 2
    assert "error:" in capsys.readouterr().err


@BUG_XFAIL
def test_simulate_says_which_errors_were_planted(tmp_path, capsys):
    main(
        [
            "simulate",
            "--seed",
            "1",
            "--out",
            str(tmp_path / "d"),
            "--config",
            str(_small_config(tmp_path)),
        ]
    )

    assert "planted errors: none" in capsys.readouterr().out
