"""The eval's QC config must use exactly the default thresholds; it only adds the list of
expected sampling groups (so that the planted 'unknown sampling group' can be detected)."""

import tomllib

from conftest import REPO_ROOT


def test_the_eval_qc_config_has_the_default_thresholds():
    with (REPO_ROOT / "config" / "qc_default.toml").open("rb") as handle:
        default = tomllib.load(handle)
    with (REPO_ROOT / "evals" / "qc_eval.toml").open("rb") as handle:
        evaluation = tomllib.load(handle)

    assert evaluation["thresholds"] == default["thresholds"]
    assert set(evaluation) - set(default) == {"sample_sheet"}


def test_the_eval_expects_exactly_the_simulated_groups():
    with (REPO_ROOT / "config" / "sim_default.toml").open("rb") as handle:
        simulation = tomllib.load(handle)["simulation"]
    with (REPO_ROOT / "evals" / "qc_eval.toml").open("rb") as handle:
        evaluation = tomllib.load(handle)

    expected = evaluation["sample_sheet"]["expected_sampling_groups"]
    assert expected == simulation["population_names"]
