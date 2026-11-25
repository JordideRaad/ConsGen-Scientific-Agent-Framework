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
MARK = pytest.mark.xfail(strict=True, reason="ticket 25: substructure not built yet")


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


@MARK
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


@MARK
@pytest.mark.parametrize(
    ("extra", "message"),
    [
        ({"subdivided_population": '"group9"', "subpopulation_split_generations": 50}, "group9"),
        (
            {"subdivided_population": '"group3"', "subpopulation_split_generations": 0},
            "subpopulation_split_generations must be",
        ),
        (
            {"subdivided_population": '"group3"', "subpopulation_split_generations": 150},
            "subpopulation_split_generations must be",
        ),
    ],
)
def test_impossible_substructure_settings_are_refused(tmp_path, extra, message):
    # The last case: the subpopulations cannot split at or before the groups' own split.
    path = sim_config(tmp_path, extra=extra, split_generations=150)
    with pytest.raises(SimConfigError, match=message):
        simulate(path, 1, tmp_path / "out")


# --- Known answer -----------------------------------------------------------------------


@MARK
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


@MARK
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


@MARK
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
    assert [v["value"] for v in comparison["variants"]] == [2.0, 3.0, 4.0]
