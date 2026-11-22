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


@pytest.mark.parametrize("fraction", [0.1, 0.3])
def test_a_contaminated_sample_is_more_heterozygous_than_its_clean_self(tmp_path, fraction):
    clean, _ = _run(tmp_path, "clean")
    dirty, truth = _run(tmp_path, "dirty", contamination_fraction=fraction)

    (error,) = _planted(truth, "contamination")
    sample, contaminant = error["samples"]
    assert error["fraction"] == fraction
    before, after = read_vcf(clean.vcf), read_vcf(dirty.vcf)
    column = before.samples.index(sample)
    # Reads from a second individual turn some homozygous sites into heterozygous calls. At
    # 10% only a few (about 1-2 foreign reads in 15 rarely change a call), at 30% clearly.
    least_rise = {0.1: 0.0, 0.3: 0.05}[fraction]
    assert _het_share(after, column) > _het_share(before, column) + least_rise


def test_the_contaminant_is_another_individual_of_the_same_sampling_group(tmp_path):
    _, truth = _run(tmp_path, contamination_fraction=0.3)

    (error,) = _planted(truth, "contamination")
    sample, contaminant = error["samples"]
    info = {s["sample_id"]: s for s in truth["samples"]}
    assert info[sample]["individual_id"] != info[contaminant]["individual_id"]
    assert info[sample]["sampling_group"] == info[contaminant]["sampling_group"]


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


# --- Fixes from the ticket 10 reviews (expected to fail until implemented) -----------------
REVIEW_FIX = pytest.mark.xfail(strict=True, reason="ticket 10 review fixes not implemented yet")


def _alt_share(result, column, sites):
    """Share of reads showing ALT (from AD) for one sample at the given site rows."""
    lines = [ln.split("\t") for ln in result.vcf.read_text(encoding="utf-8").splitlines()]
    rows = [ln for ln in lines if not ln[0].startswith("#")]
    ref = alt = 0
    for i in np.flatnonzero(sites):
        r, a = (int(x) for x in rows[i][9 + column].split(":")[2].split(","))
        ref, alt = ref + r, alt + a
    return alt / (ref + alt)


@REVIEW_FIX
def test_contamination_known_answer_from_allele_depths(tmp_path):
    # At sites where the sample is truly 0/0 and its contaminant truly 1/1, a read shows ALT
    # with probability f(1 - e) + (1 - f)e = 0.3 x 0.99 + 0.7 x 0.01 = 0.304 (f = 0.3,
    # e = 0.01, the default sequencing error rate).
    result, truth = _run(tmp_path, n_chromosomes=4, contamination_fraction=0.3)
    (error,) = _planted(truth, "contamination")
    samples = read_vcf(result.vcf).samples
    x, y = samples.index(error["samples"][0]), samples.index(error["contaminant"])
    true = np.load(result.true_genotypes)["alt_counts"]
    sites = (true[:, x] == 0) & (true[:, y] == 2)
    assert sites.sum() >= 20
    assert _alt_share(result, x, sites) == pytest.approx(0.304, abs=0.04)


@REVIEW_FIX
def test_paralog_known_answer_from_allele_depths(tmp_path):
    # At a paralog site where the real locus is 0/0, half the reads come from the copy fixed
    # for ALT: ALT share 0.5 x 0.99 + 0.5 x 0.01 = 0.5.
    result, truth = _run(tmp_path, paralog_sites=60)
    (error,) = _planted(truth, "paralog sites")
    true = np.load(result.true_genotypes)["alt_counts"]
    paralog = np.zeros(true.shape[0], dtype=bool)
    paralog[error["site_rows"]] = True
    shares = [_alt_share(result, j, paralog & (true[:, j] == 0)) for j in range(true.shape[1])
              if (paralog & (true[:, j] == 0)).sum() >= 5]  # fmt: skip
    assert np.mean(shares) == pytest.approx(0.5, abs=0.05)
    assert len(error["sites"]) == 60 and all(":" in s for s in error["sites"])  # chrom:pos


@REVIEW_FIX
def test_the_contaminant_is_recorded_apart_and_kept_free_of_other_errors(tmp_path):
    # Only the contaminated sample is "affected"; the contaminant is named separately, and no
    # other planted error may move or change it.
    _, truth = _run(
        tmp_path, contamination_fraction=0.3, swap_between_groups="true",
        swap_within_group="true", undeclared_duplicate="true",
        sheet_errors='["vcf_only", "unknown_group"]',
    )  # fmt: skip
    (error,) = _planted(truth, "contamination")
    assert len(error["samples"]) == 1
    others = {s for e in truth["planted_errors"] if e is not error for s in e["samples"]}
    assert error["contaminant"] not in others


@REVIEW_FIX
def test_the_contaminant_never_carries_the_same_dna(tmp_path):
    # An undeclared duplicate's copy has the same DNA as its source under another ID; it must
    # never be chosen to contaminate that same DNA. Checked over several seeds.
    for seed in range(1, 6):
        result = simulate(
            _small_config(tmp_path, undeclared_duplicate="true", replicate_pairs=8,
                          contamination_fraction=0.3),
            seed=seed, out_dir=tmp_path / f"s{seed}",
        )  # fmt: skip
        truth = json.loads(result.truth.read_text(encoding="utf-8"))
        true = np.load(result.true_genotypes)["alt_counts"]
        samples = read_vcf(result.vcf).samples
        (error,) = _planted(truth, "contamination")
        x, y = samples.index(error["samples"][0]), samples.index(error["contaminant"])
        assert not np.array_equal(true[:, x], true[:, y])


@REVIEW_FIX
def test_a_boolean_is_not_a_number_of_paralog_sites(tmp_path):
    with pytest.raises(SimConfigError, match="paralog_sites"):
        _run(tmp_path, paralog_sites="true")
