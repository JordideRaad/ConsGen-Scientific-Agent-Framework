"""CLAUDE.md rule 5 as a test: a clean simulated dataset (default config, no planted
errors) must look clean after the whole QC run. A check that over-flags clean data, or a
known relationship that lands in the wrong bin, fails here.

This is how the extreme-kinship-pattern problem of 2026-11-21 was found (by hand): every
sample of a clean dataset was flagged. This test makes that check automatic.
"""

import json

import numpy as np
import pytest
from conftest import DEFAULT_CONFIG, REPO_ROOT

from sciagent.qc import run_qc
from sciagent.simulate import simulate

SIM_CONFIG = REPO_ROOT / "config" / "sim_default.toml"


@pytest.mark.slow
def test_a_clean_simulated_dataset_looks_clean(tmp_path, plink2):
    sim = simulate(SIM_CONFIG, seed=1, out_dir=tmp_path / "sim")
    truth = json.loads(sim.truth.read_text(encoding="utf-8"))

    result = run_qc(sim.vcf, sim.sample_sheet, DEFAULT_CONFIG, tmp_path / "qc")

    # No findings on clean data: sample sheet, sample checks, pair findings.
    assert result.sample_sheet.findings == []
    assert result.sample_checks.flags == []
    findings = [f for f in result.pair_checks.flags if f.kind == "finding"]
    assert findings == []
    # "Needs review" flags: at most the chance rate (about 5% at T11; 10% allowed).
    n_samples = len(result.sample_missingness)
    assert len(result.pair_checks.flags) <= 0.1 * n_samples

    # Variant QC keeps most sites and removes no site for heterozygote excess or depth
    # (no paralogs were planted).
    v = result.variant_qc
    removed = {step.name: step.removed for step in v.steps}
    assert v.n_retained > 0.5 * v.n_input
    assert removed["heterozygote excess"] <= 0.01 * v.n_input
    assert removed["maximum mean depth"] <= 0.01 * v.n_input

    # F_HOM of each group centres near 0 (within the expected small-sample shift).
    for group in result.sample_checks.groups_assessed:
        values = [r.het_f for r in result.sample_checks.rows if r.group == group]
        assert abs(float(np.median(values))) < 0.05, group

    # Known relationships land where they should (T9 bins).
    pairs = {frozenset((p.sample_a, p.sample_b)): p for p in result.pair_checks.pairs}
    for replicate in truth["replicates"]:
        p = pairs[frozenset(replicate["samples"])]
        assert p.degree == "duplicate" and p.concordance >= 0.95, replicate
    for rel in truth["relationships"]:
        p = pairs[frozenset((f"{rel['a']}_L1", f"{rel['b']}_L1"))]
        if rel["relation"] in ("parent-offspring", "full-sib"):
            assert p.degree == "first degree", rel
        else:  # half-sibs: realised kinship varies; second or third degree
            assert p.degree in ("second degree", "third degree"), rel
