"""Ticket 25: a sampling group with substructure in the simulation (DECISION, director,
2026-11-25). One population (group3) becomes two subpopulations that split
`subpopulation_split_generations` ago, sampled half and half under the one label "group3";
its relatives live in the first half. Both settings are optional: without them the
simulation is unchanged.
"""

import csv
import json
from pathlib import Path

import numpy as np
import pytest
from conftest import QC_TEST_CONFIG, REPO_ROOT

from sciagent.errors import SimConfigError
from sciagent.qc import run_qc
from sciagent.simulate import simulate

SIM_CONFIG = REPO_ROOT / "config" / "sim_default.toml"


def sim_config(tmp_path, name="sim.toml", extra=None, **changes):
    """The default simulation config with settings changed and optional settings added."""
    lines = []
    for line in SIM_CONFIG.read_text(encoding="utf-8").splitlines():
        key = line.split("=")[0].strip()
        lines.append(f"{key} = {changes[key]}" if key in changes else line)
        if line.strip() == "[simulation]" and extra:
            lines += [f"{k} = {v}" for k, v in extra.items()]
    path = tmp_path / name
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


SMALL = {"n_chromosomes": 4, "snps_per_chromosome": 500}  # 2,000 SNPs, 25 per group
SPLIT_150 = {"subdivided_population": '"group3"', "subpopulation_split_generations": 150}


def truth(result):
    return json.loads(result.truth.read_text(encoding="utf-8"))


# --- Settings ---------------------------------------------------------------------------


def test_without_the_settings_the_simulation_is_unchanged(tmp_path):
    # Guard: an explicit "no subdivision" gives the same dataset as a config without it.
    plain = simulate(sim_config(tmp_path, "plain.toml", **SMALL), 7, tmp_path / "plain")
    off = sim_config(
        tmp_path,
        "off.toml",
        extra={"subdivided_population": '""', "subpopulation_split_generations": 0},
        **SMALL,
    )
    explicit = simulate(off, 7, tmp_path / "off")

    assert plain.vcf.read_bytes() == explicit.vcf.read_bytes()


@pytest.mark.parametrize(
    ("extra", "message"),
    [
        ({"subdivided_population": '"group9"', "subpopulation_split_generations": 50}, "group9"),
        (
            {"subdivided_population": '"group3"', "subpopulation_split_generations": 0},
            "subpopulation_split_generations must be",
        ),
        (
            {"subdivided_population": '"group3"', "subpopulation_split_generations": 200},
            "subpopulation_split_generations must be",
        ),
    ],
)
def test_impossible_substructure_settings_are_refused(tmp_path, extra, message):
    # The last case: the subpopulations cannot split before the groups' own split (at the
    # same time is allowed: DECISION, director, 2026-11-25).
    path = sim_config(tmp_path, extra=extra, split_generations=150)
    with pytest.raises(SimConfigError, match=message):
        simulate(path, 1, tmp_path / "out")


# --- Known answer -----------------------------------------------------------------------


def test_the_halves_hold_half_of_group3_each_and_differ_by_the_expected_fst(tmp_path):
    # Known answer: expected Hudson's F_ST between the halves about t / (2N + t) = 150 / 2150
    # = 0.07 (N = 1,000); accepted 0.03 to 0.12 on 2,000 SNPs. The relatives live in group3_a.
    result = simulate(sim_config(tmp_path, extra=SPLIT_150, **SMALL), 3, tmp_path / "out")

    t = truth(result)
    group3 = [p for p in t["pedigree"] if p["population"] == "group3" and p["sampled"]]
    halves = {
        sub: [p for p in group3 if p["subpopulation"] == sub] for sub in ("group3_a", "group3_b")
    }
    assert sorted(len(v) for v in halves.values()) == [12, 13]
    related = {r["a"] for r in t["relationships"]} | {r["b"] for r in t["relationships"]}
    in_b = {p["individual_id"] for p in halves["group3_b"]}
    assert not related & in_b
    assert 0.03 < t["true_fst"]["group3_a-group3_b"] < 0.12
    with result.sample_sheet.open(encoding="utf-8") as handle:
        labels = {r["sampling_group"] for r in csv.DictReader(handle)}
    assert labels == {"group1", "group2", "group3"}  # one label for both halves


# --- Planted error: the shifted baseline ------------------------------------------------


def test_a_subdivided_group_has_lower_median_kinship_than_an_undivided_one(tmp_path, plink2):
    # Planted error: the substructure shifts group3's median kinships down (pairs across the
    # halves are negative), which is what the absolute T11 rule cannot tell from outliers.
    result = simulate(sim_config(tmp_path, extra=SPLIT_150, **SMALL), 3, tmp_path / "sim")
    qc = run_qc(
        result.vcf, result.sample_sheet, QC_TEST_CONFIG, tmp_path / "qc", pca=False, pdf=False
    )

    medians = qc.pair_checks.median_kinship
    mean = {
        g: np.mean([m for s, m in medians.items() if s.startswith(g)]) for g in ("group1", "group3")
    }
    assert mean["group3"] < mean["group1"] - 0.02


# --- Configs ----------------------------------------------------------------------------


@pytest.mark.parametrize("split", [50, 150])
def test_the_substructure_configs_load(split, monkeypatch):
    from sciagent.evaluate import load_eval_config
    from sciagent.sensitivity import load_sensitivity_config
    from sciagent.simulate import load_sim_config

    monkeypatch.chdir(REPO_ROOT)
    settings = load_sim_config(Path(f"config/sim_substructure_{split}.toml"))
    assert settings["subdivided_population"] == "group3"
    assert settings["subpopulation_split_generations"] == split
    cases = [c["name"] for c in load_eval_config(Path(f"evals/substructure_{split}.toml"))["cases"]]
    assert cases == ["swap between groups", "swap within group"]
    comparison = load_sensitivity_config(Path(f"evals/t11_rule_substructure_{split}.toml"))
    # Ticket 26: the baseline is now k = 3, so the comparison varies 0 (absolute), 2, 4.
    assert [v["value"] for v in comparison["variants"]] == [0.0, 2.0, 4.0]


# --- Review findings (ticket 25) --------------------------------------------------------


def test_relatives_that_need_more_than_half_the_group_are_refused(tmp_path):
    # Planted error (review finding): with 8 individuals per population, a full-sib family of
    # 2 parents and 4 offspring plus a half-sib pair (8 relatives) leaves no founders for the
    # second half; the subdivision cannot balance the halves and must be refused.
    path = sim_config(
        tmp_path,
        extra={"subdivided_population": '"group3"', "subpopulation_split_generations": 50},
        individuals_per_population=8,
        offspring_per_family=4,
    )
    with pytest.raises(SimConfigError, match="half"):
        simulate(path, 1, tmp_path / "out")


def test_a_default_truth_file_does_not_list_the_new_settings(tmp_path):
    # Guard (review finding): without a subdivision the truth file's config is as before.
    result = simulate(sim_config(tmp_path, **SMALL), 7, tmp_path / "out")

    config = truth(result)["config"]
    assert "subdivided_population" not in config
    assert "subpopulation_split_generations" not in config


def test_true_fst_lists_the_groups_and_only_the_halves_as_extra_pair(tmp_path):
    result = simulate(sim_config(tmp_path, extra=SPLIT_150, **SMALL), 3, tmp_path / "out")

    assert set(truth(result)["true_fst"]) == {
        "group1-group2",
        "group1-group3",
        "group2-group3",
        "group3_a-group3_b",
    }


def test_halves_that_split_after_the_groups_can_be_simulated(tmp_path):
    # Planted error (found by the eval run): with the halves splitting 50 generations ago,
    # after the groups' split at 150, msprime needs its events in time order. Known answer:
    # expected F_ST between the halves about 50 / 2050 = 0.024; accepted 0.005 to 0.06.
    extra = {"subdivided_population": '"group3"', "subpopulation_split_generations": 50}
    result = simulate(sim_config(tmp_path, extra=extra, **SMALL), 3, tmp_path / "out")

    assert 0.005 < truth(result)["true_fst"]["group3_a-group3_b"] < 0.06


# --- Bug review (ticket 25): settings refused with a clear message -----------------------


@pytest.mark.parametrize(
    ("extra", "changes", "message"),
    [
        # The pedigree's parents live 1 generation ago: the halves must split before that.
        (
            {"subdivided_population": '"group3"', "subpopulation_split_generations": 1},
            {},
            "subpopulation_split_generations must be more than 1",
        ),
        # Two individuals at least, so that the second half is not empty.
        (
            {"subdivided_population": '"group3"', "subpopulation_split_generations": 50},
            {
                "individuals_per_population": 1,
                "full_sib_families": 0,
                "half_sib_pairs": 0,
                "replicate_pairs": 0,
            },
            "second half",
        ),
        # A split time without a population to split is a mistake, not silently ignored.
        (
            {"subdivided_population": '""', "subpopulation_split_generations": 50},
            {},
            "subdivided_population",
        ),
    ],
)
def test_substructure_settings_that_cannot_work_are_refused(tmp_path, extra, changes, message):
    path = sim_config(tmp_path, extra=extra, **changes)
    with pytest.raises(SimConfigError, match=message):
        simulate(path, 1, tmp_path / "out")
