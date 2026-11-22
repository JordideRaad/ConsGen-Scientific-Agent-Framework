"""Ticket 10: read-level planted errors in the simulator (seam 2: simulate).

Contamination: a share of one sample's reads comes from another individual. Paralogs:
some sites are two collapsed copies of a locus (one copy fixed for the ALT allele), read at
double depth. Each test checks that the truth file's account holds in the written data,
comparing against a clean dataset from the same seed.
"""

import json

import numpy as np
import pytest
from test_simulate import _small_config

from sciagent.errors import SimConfigError
from sciagent.simulate import simulate
from sciagent.vcf import read_vcf

# Test-first (director's option A): expected to fail until ticket 10 is implemented.
NOT_YET = pytest.mark.xfail(strict=True, reason="ticket 10 not implemented yet")


def _run(tmp_path, name="sim", **changes):
    result = simulate(_small_config(tmp_path, **changes), seed=1, out_dir=tmp_path / name)
    return result, json.loads(result.truth.read_text(encoding="utf-8"))


def _planted(truth, kind):
    return [e for e in truth["planted_errors"] if e["type"] == kind]


def _het_share(data, column, sites=slice(None)):
    """Share of called (non-missing) genotypes that are heterozygous."""
    genotypes = data.genotypes[sites, column]
    called = genotypes[:, 0] >= 0
    return float((genotypes[called, 0] != genotypes[called, 1]).mean())


@NOT_YET
@pytest.mark.parametrize("fraction", [0.1, 0.3])
def test_a_contaminated_sample_is_more_heterozygous_than_its_clean_self(tmp_path, fraction):
    clean, _ = _run(tmp_path, "clean")
    dirty, truth = _run(tmp_path, "dirty", contamination_fraction=fraction)

    (error,) = _planted(truth, "contamination")
    sample, contaminant = error["samples"]
    assert error["fraction"] == fraction
    before, after = read_vcf(clean.vcf), read_vcf(dirty.vcf)
    column = before.samples.index(sample)
    # Reads from a second individual turn some homozygous sites into heterozygous calls.
    assert _het_share(after, column) > _het_share(before, column) + fraction / 4


@NOT_YET
def test_the_contaminant_is_another_individual_of_the_same_sampling_group(tmp_path):
    _, truth = _run(tmp_path, contamination_fraction=0.3)

    (error,) = _planted(truth, "contamination")
    sample, contaminant = error["samples"]
    info = {s["sample_id"]: s for s in truth["samples"]}
    assert info[sample]["individual_id"] != info[contaminant]["individual_id"]
    assert info[sample]["sampling_group"] == info[contaminant]["sampling_group"]


@NOT_YET
def test_paralog_sites_have_double_depth_and_excess_heterozygotes(tmp_path):
    result, truth = _run(tmp_path, paralog_sites=40)

    (error,) = _planted(truth, "paralog sites")
    data = read_vcf(result.vcf)
    is_paralog = np.zeros(len(data.pos), dtype=bool)
    is_paralog[error["site_rows"]] = True
    assert is_paralog.sum() == 40
    depth_ratio = data.depths[is_paralog].mean() / data.depths[~is_paralog].mean()
    assert depth_ratio == pytest.approx(2.0, rel=0.15)  # two copies, read together
    het = [_het_share(data, j, is_paralog) for j in range(len(data.samples))]
    het_other = [_het_share(data, j, ~is_paralog) for j in range(len(data.samples))]
    assert np.mean(het) > np.mean(het_other) + 0.2  # most individuals look heterozygous


def test_the_default_config_plants_no_read_level_errors(tmp_path):
    _, truth = _run(tmp_path)

    assert not _planted(truth, "contamination") and not _planted(truth, "paralog sites")


@NOT_YET
@pytest.mark.parametrize(
    ("setting", "value"),
    [("contamination_fraction", "0.5"), ("contamination_fraction", "-0.1"),
     ("paralog_sites", "-1"), ("paralog_sites", "601")],
)  # fmt: skip
def test_impossible_read_level_settings_are_refused(tmp_path, setting, value):
    # Contamination must stay a minority of the reads (below 0.5); paralog sites cannot
    # exceed the number of simulated sites (2 x 300 here).
    with pytest.raises(SimConfigError, match=setting):
        _run(tmp_path, **{setting: value})
