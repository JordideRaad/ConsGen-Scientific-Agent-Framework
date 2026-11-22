"""Ticket 09: sample-level planted errors in the simulator (seam 2: simulate).

Every test checks that the truth file's account of a planted error holds in the written
data. Small datasets (8 individuals per population, 2 x 300 SNPs) keep the tests fast.
"""

import csv
import json

import numpy as np
import pytest
from test_simulate import _small_config

from sciagent.errors import SimConfigError
from sciagent.simulate import simulate
from sciagent.vcf import read_vcf


def _run(tmp_path, name="sim", seed=1, **changes):
    result = simulate(_small_config(tmp_path, **changes), seed=seed, out_dir=tmp_path / name)
    truth = json.loads(result.truth.read_text(encoding="utf-8"))
    with open(result.sample_sheet, encoding="utf-8", newline="") as handle:
        sheet = list(csv.DictReader(handle))
    return result, truth, sheet


def _planted(truth, kind):
    return [e for e in truth["planted_errors"] if e["type"] == kind]


def _vcf_columns(result):
    """sample -> its VCF column text (GT:DP:AD for every site), to compare columns exactly."""
    lines = [ln.split("\t") for ln in result.vcf.read_text(encoding="utf-8").splitlines()]
    header = next(ln for ln in lines if ln[0] == "#CHROM")
    rows = [ln for ln in lines if not ln[0].startswith("#")]
    return {name: [row[9 + i] for row in rows] for i, name in enumerate(header[9:])}


def test_the_default_config_plants_nothing(tmp_path):
    _, truth, _ = _run(tmp_path)

    assert truth["planted_errors"] == []


def test_undeclared_duplicate_is_the_same_individual_under_another_id(tmp_path):
    result, truth, sheet = _run(tmp_path, undeclared_duplicate="true")

    (error,) = _planted(truth, "undeclared duplicate")
    source, copy = error["samples"]
    genotypes = np.load(result.true_genotypes)["alt_counts"]
    samples = read_vcf(result.vcf).samples
    assert np.array_equal(genotypes[:, samples.index(source)], genotypes[:, samples.index(copy)])
    individual = {row["sample_id"]: row["individual_id"] for row in sheet}
    assert individual[source] != individual[copy]  # undeclared: different individual IDs
    assert len(samples) == 3 * 8 + 4 + 1


def test_swap_between_groups_exchanges_dna_between_two_labelled_samples(tmp_path):
    # Same seed with and without the swap: the reads are drawn before the swap, so the
    # swapped VCF column of A must equal the unswapped column of B, and the other way round.
    clean, _, _ = _run(tmp_path, "clean")
    swapped, truth, sheet = _run(tmp_path, "swapped", swap_between_groups="true")

    (error,) = _planted(truth, "swap between groups")
    a, b = error["samples"]
    before, after = _vcf_columns(clean), _vcf_columns(swapped)
    assert after[a] == before[b] and after[b] == before[a]
    group = {row["sample_id"]: row["sampling_group"] for row in sheet}
    assert group[a] != group[b]
    # Whether each swapped sample's DNA can be linked back to its true group (a replicate
    # or a first- or second-degree relative there) is recorded for the eval scoring.
    assert set(error["linked_to_true_group"]) == {a, b}
    assert all(isinstance(v, bool) for v in error["linked_to_true_group"].values())


def test_swap_within_a_group_stays_in_one_group(tmp_path):
    _, truth, sheet = _run(tmp_path, swap_within_group="true")

    (error,) = _planted(truth, "swap within group")
    a, b = error["samples"]
    group = {row["sample_id"]: row["sampling_group"] for row in sheet}
    assert group[a] == group[b]


@pytest.mark.parametrize("mean", [4.0, 8.0])
def test_low_depth_sample_has_the_planted_mean_depth(tmp_path, mean):
    result, truth, _ = _run(tmp_path, low_depth_mean=mean)

    (error,) = _planted(truth, "low depth")
    data = read_vcf(result.vcf)
    column = data.samples.index(error["samples"][0])
    # 600 sites: the sample mean is within 15% of the planted mean.
    assert data.depths[:, column].mean() == pytest.approx(mean, rel=0.15)
    assert error["mean_depth"] == mean


def _sheet_error_holds(kind, error, sheet, vcf_samples):
    """Does the written sample sheet show the planted sheet error?"""
    sample = error["samples"][0]
    sheet_ids = [row["sample_id"] for row in sheet]
    if kind == "vcf_only":  # the sample's row was removed
        return sample in vcf_samples and sample not in sheet_ids
    if kind == "sheet_only":  # an extra row for a sample that has no VCF column
        return sample not in vcf_samples and sample in sheet_ids
    if kind == "empty_id":  # the sample's row has an empty sample_id
        return "" in sheet_ids and sample not in sheet_ids
    if kind == "duplicated_id":  # the sample's row appears twice
        return sheet_ids.count(sample) == 2
    if kind == "unknown_group":  # the sample's row names a group that does not exist
        groups = {row["sample_id"]: row["sampling_group"] for row in sheet}
        return groups[sample] == error["group"] and error["group"] not in (
            "group1",
            "group2",
            "group3",
        )
    raise ValueError(kind)


@pytest.mark.parametrize(
    "kind", ["vcf_only", "sheet_only", "empty_id", "duplicated_id", "unknown_group"]
)
def test_each_sample_sheet_error_is_planted_as_recorded(tmp_path, kind):
    result, truth, sheet = _run(tmp_path, sheet_errors=f'["{kind}"]')

    (error,) = _planted(truth, f"sheet error: {kind}")
    assert _sheet_error_holds(kind, error, sheet, read_vcf(result.vcf).samples)


def test_planted_errors_can_be_combined(tmp_path):
    _, truth, _ = _run(
        tmp_path, undeclared_duplicate="true", low_depth_mean=4.0, sheet_errors='["vcf_only"]'
    )

    kinds = {e["type"] for e in truth["planted_errors"]}
    assert kinds == {"undeclared duplicate", "low depth", "sheet error: vcf_only"}


def test_an_unknown_planted_error_is_refused(tmp_path):
    with pytest.raises(SimConfigError, match="sheet_errors"):
        _run(tmp_path, sheet_errors='["typo"]')


def test_a_clean_dataset_is_unchanged_by_the_planted_errors_feature(tmp_path):
    # Choosing which samples get errors uses its own random stream, so a clean dataset is
    # bit-for-bit the same as before ticket 09 for every seed: here, against a dataset with
    # errors switched on, every sample that no error touches has an identical VCF column.
    clean, _, _ = _run(tmp_path, "clean")
    planted, truth, _ = _run(tmp_path, "planted", swap_within_group="true")

    touched = {s for e in truth["planted_errors"] for s in e["samples"]}
    before, after = _vcf_columns(clean), _vcf_columns(planted)
    assert all(before[s] == after[s] for s in before if s not in touched)


# --- Fixes from the ticket 09 reviews ------------------------------------------------------


def test_a_swapped_sample_with_a_replicate_is_linked_to_its_true_group(tmp_path):
    # Every individual has a replicate (replicate_pairs = all 24 individuals), so the DNA in
    # either swapped column can always be linked back through its other library.
    _, truth, _ = _run(tmp_path, replicate_pairs=24, swap_between_groups="true")

    (error,) = _planted(truth, "swap between groups")
    assert set(error["linked_to_true_group"].values()) == {True}


def test_a_swapped_sample_without_relatives_or_replicates_is_not_linked(tmp_path):
    # No families, no half-sibs, no replicates: nothing can link the DNA back.
    _, truth, _ = _run(
        tmp_path,
        full_sib_families=0,
        half_sib_pairs=0,
        replicate_pairs=0,
        swap_between_groups="true",
    )

    (error,) = _planted(truth, "swap between groups")
    assert set(error["linked_to_true_group"].values()) == {False}


def test_a_link_through_a_sample_that_another_error_moved_does_not_count(tmp_path):
    # Every individual has a replicate, but a second swap may take a swapped sample's other
    # library: that link no longer exists. Each recorded link must use an untouched sample.
    result, truth, _ = _run(
        tmp_path, replicate_pairs=24, swap_between_groups="true", swap_within_group="true"
    )

    touched = {s for e in truth["planted_errors"] for s in e["samples"]}
    for error in truth["planted_errors"]:
        for sample, linked in error.get("linked_to_true_group", {}).items():
            via = error["linked_via"][sample]
            assert linked == bool(via)
            assert not set(via) & touched


def test_the_duplicate_has_its_own_reads_and_its_sources_sex(tmp_path):
    result, truth, sheet = _run(tmp_path, undeclared_duplicate="true")

    (error,) = _planted(truth, "undeclared duplicate")
    source, copy = error["samples"]
    columns = _vcf_columns(result)
    assert columns[source] != columns[copy]  # independent reads, not a copied column
    sex = {row["sample_id"]: row["sex"] for row in sheet}
    assert sex[copy] == sex[source]


def test_a_repeated_sheet_error_is_refused(tmp_path):
    with pytest.raises(SimConfigError, match="more than once"):
        _run(tmp_path, sheet_errors='["sheet_only", "sheet_only"]')


@pytest.mark.parametrize("value", ["nan", "inf", "15.0", "-1.0"])
def test_an_impossible_low_depth_is_refused(tmp_path, value):
    # Must be 0 (off) or a finite depth below the normal mean depth (15).
    with pytest.raises(SimConfigError, match="low_depth_mean"):
        _run(tmp_path, low_depth_mean=value)


def test_too_few_samples_for_a_planted_error_gives_a_clear_message(tmp_path):
    # 2 individuals per population, both used by other errors: no partner left in the group.
    with pytest.raises(SimConfigError, match="swap within group"):
        _run(tmp_path, individuals_per_population=2, full_sib_families=0, half_sib_pairs=0,
             replicate_pairs=0, undeclared_duplicate="true", low_depth_mean=4.0,
             swap_between_groups="true", swap_within_group="true")  # fmt: skip


# The planted low depth must be at least 20% below the normal mean depth (15), so at most
# 12 (PARAMETER; DECISION, director, 2026-11-22). The eval levels 4 and 8 stay allowed.
@pytest.mark.parametrize("value", ["12.5", "14.0"])
def test_a_low_depth_less_than_20_percent_below_the_mean_is_refused(tmp_path, value):
    with pytest.raises(SimConfigError, match="20%"):
        _run(tmp_path, low_depth_mean=value)


def test_a_low_depth_exactly_20_percent_below_the_mean_is_allowed(tmp_path):
    _, truth, _ = _run(tmp_path, low_depth_mean=12.0)

    assert _planted(truth, "low depth")[0]["mean_depth"] == 12.0


@pytest.mark.xfail(strict=True, reason="ticket 12 review fix: label route not counted yet")
def test_a_swapped_samples_own_replicate_also_links_it(tmp_path):
    # Every individual has a replicate. A swapped sample's own replicate (same individual,
    # its own DNA) will disagree with the swapped column: a replicate discordance. That is a
    # link too (director, 2026-11-20: "whether the swapped sample has a replicate").
    _, truth, _ = _run(tmp_path, replicate_pairs=24, swap_within_group="true")

    (error,) = _planted(truth, "swap within group")
    for sample in error["samples"]:
        own_replicate = sample[:-1] + ("2" if sample.endswith("1") else "1")
        assert own_replicate in error["linked_via"][sample]
