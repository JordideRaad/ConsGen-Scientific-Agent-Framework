"""Tests for the simulation seam: simulate(sim_config, seed, out_dir) (spec seam 2)."""

import csv
import hashlib
import json

import numpy as np
import pytest
from conftest import REPO_ROOT

from sciagent.errors import SimConfigError
from sciagent.plink import run_plink2
from sciagent.qc import run_qc
from sciagent.simulate import simulate
from sciagent.vcf import MISSING, read_vcf

SIM_CONFIG = REPO_ROOT / "config" / "sim_default.toml"
QC_CONFIG = REPO_ROOT / "config" / "qc_default.toml"


def _changed_config(tmp_path, name="sim_changed.toml", **changes):
    """The default simulation config with the given settings changed (all must exist)."""
    lines = []
    for line in SIM_CONFIG.read_text(encoding="utf-8").splitlines():
        key = line.split("=")[0].strip()
        lines.append(f"{key} = {changes[key]}" if key in changes else line)
    unused = set(changes) - {line.split("=")[0].strip() for line in lines}
    assert not unused, f"settings not in the default config: {unused}"
    path = tmp_path / name
    path.write_text("\n".join(lines), encoding="utf-8")
    return path


def _small_config(tmp_path, **changes):
    """The default config made small (8 individuals per population, 2 x 300 SNPs) for fast tests."""
    small = {"individuals_per_population": 8, "n_chromosomes": 2, "snps_per_chromosome": 300}
    return _changed_config(tmp_path, "sim_small.toml", **(small | changes))


def _depths_and_alt_reads(vcf_path):
    """Read DP and the ALT read count (second AD value) per site and sample from the VCF."""
    dp, alt = [], []
    for line in vcf_path.read_text(encoding="utf-8").splitlines():
        if line.startswith("#"):
            continue
        fields = line.split("\t")
        assert fields[8] == "GT:DP:AD"
        values = [sample.split(":") for sample in fields[9:]]
        dp.append([int(v[1]) for v in values])
        alt.append([int(v[2].split(",")[1]) for v in values])
    return np.array(dp), np.array(alt)


def test_writes_a_vcf_sample_sheet_and_truth_file(tmp_path):
    result = simulate(_small_config(tmp_path), seed=1, out_dir=tmp_path / "sim")

    data = read_vcf(result.vcf)
    assert len(data.samples) == 3 * 8 + 4  # 4 replicate pairs add one sample each
    assert len(data.pos) == 2 * 300
    # Positions are unique within each chromosome and start at 1 or later.
    for chrom in set(data.chrom):
        positions = data.pos[np.array(data.chrom) == chrom]
        assert len(set(positions)) == len(positions)
        assert positions.min() >= 1

    with open(result.sample_sheet, encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    assert [row["sample_id"] for row in rows] == data.samples
    assert {row["sampling_group"] for row in rows} == {"group1", "group2", "group3"}
    assert len({row["individual_id"] for row in rows}) == 3 * 8

    truth = json.loads(result.truth.read_text(encoding="utf-8"))
    assert truth["seed"] == 1
    assert truth["config"]["individuals_per_population"] == 8
    assert {s["sample_id"]: s["sampling_group"] for s in truth["samples"]} == {
        row["sample_id"]: row["sampling_group"] for row in rows
    }
    assert truth["planted_errors"] == []


def test_same_seed_gives_the_same_dataset_and_a_different_seed_does_not(tmp_path):
    config = _small_config(tmp_path)
    first = simulate(config, seed=7, out_dir=tmp_path / "a")
    again = simulate(config, seed=7, out_dir=tmp_path / "b")
    other = simulate(config, seed=8, out_dir=tmp_path / "c")

    assert first.vcf.read_bytes() == again.vcf.read_bytes()
    assert first.sample_sheet.read_bytes() == again.sample_sheet.read_bytes()
    assert first.vcf.read_bytes() != other.vcf.read_bytes()


def test_mean_depth_is_close_to_the_configured_mean(tmp_path):
    result = simulate(_small_config(tmp_path, mean_depth=15.0), seed=2, out_dir=tmp_path / "sim")

    dp, _ = _depths_and_alt_reads(result.vcf)
    # 24 samples x 600 sites = 14,400 depth draws; the sample mean is within 5% of 15
    # with overwhelming probability for a negative binomial with size 5.
    assert dp.mean() == pytest.approx(15.0, rel=0.05)


def test_genotype_calls_at_high_depth_match_the_true_genotypes(tmp_path):
    result = simulate(_small_config(tmp_path), seed=3, out_dir=tmp_path / "sim")

    data = read_vcf(result.vcf)
    dp, _ = _depths_and_alt_reads(result.vcf)
    true_alt_counts = np.load(result.true_genotypes)["alt_counts"]  # sites x samples
    called_alt_counts = (data.genotypes == 1).sum(axis=2)
    high_depth = dp >= 20
    assert high_depth.sum() > 1000  # enough genotypes to make the comparison meaningful
    agreement = (called_alt_counts[high_depth] == true_alt_counts[high_depth]).mean()
    # With 20+ reads and a 1% read error rate, a heterozygote is called as a homozygote
    # only when nearly all reads show one allele: far rarer than 1 in 100.
    assert agreement > 0.99


def test_genotypes_with_zero_depth_are_missing(tmp_path):
    result = simulate(_small_config(tmp_path, mean_depth=2.0), seed=4, out_dir=tmp_path / "sim")

    data = read_vcf(result.vcf)
    dp, _ = _depths_and_alt_reads(result.vcf)
    assert (dp == 0).any()
    assert ((data.genotypes[:, :, 0] == MISSING) == (dp == 0)).all()


@pytest.fixture(scope="module")
def full_dataset(tmp_path_factory):
    """One full-size dataset from the default config, simulated once (about 30 s) and shared
    by the slow tests. Changed for testing only: mean depth 30, so genotype calls hardly
    matter; and more relatives (2 full-sib families and 3 half-sib pairs per population:
    24 parent-offspring, 6 full-sib and 9 half-sib pairs), so that the share of pairs in
    each KING bin is measured on enough pairs to mean something."""
    folder = tmp_path_factory.mktemp("full")
    config = _changed_config(folder, mean_depth=30.0, full_sib_families=2, half_sib_pairs=3)
    return simulate(config, seed=4, out_dir=folder / "sim")


@pytest.mark.slow
def test_groups_differ_by_the_target_amount(tmp_path):
    # The unmodified default config: Hudson's F_ST between each pair of groups, on the
    # true genotypes of unrelated founders, is in the target range (spec: 0.05 to 0.10).
    result = simulate(SIM_CONFIG, seed=4, out_dir=tmp_path / "sim")
    fst = json.loads(result.truth.read_text(encoding="utf-8"))["true_fst"]
    assert len(fst) == 3  # three pairs of groups
    for pair, value in fst.items():
        assert 0.05 <= value <= 0.10, pair


def test_plink2_and_the_qc_run_accept_the_simulated_data(tmp_path, plink2):
    result = simulate(_small_config(tmp_path), seed=6, out_dir=tmp_path / "sim")

    run_plink2(["--vcf", str(result.vcf), "--missing"], tmp_path / "plink")
    qc = run_qc(result.vcf, result.sample_sheet, QC_CONFIG, tmp_path / "qc")
    assert len(qc.sample_missingness) == 3 * 8 + 4


def test_truth_file_records_the_config_checksum_and_git_commit(tmp_path):
    config = _small_config(tmp_path)
    result = simulate(config, seed=1, out_dir=tmp_path / "sim")

    provenance = json.loads(result.truth.read_text(encoding="utf-8"))["provenance"]
    assert provenance["config"]["sha256"] == hashlib.sha256(config.read_bytes()).hexdigest()
    assert "commit" in provenance["git"]
    assert provenance["started"] <= provenance["finished"]


# Planted errors in the simulation config: each must stop with a message naming the problem.
@pytest.mark.parametrize(
    ("changes", "expected_message"),
    [
        ({"mean_depth": 0}, "mean_depth"),
        ({"depth_dispersion": -1.0}, "depth_dispersion"),
        ({"individuals_per_population": 0}, "individuals_per_population"),
        ({"sequencing_error_rate": 0.6}, "sequencing_error_rate"),
        ({"n_chromosomes": 23}, "n_chromosomes"),
        ({"population_names": '["a", "a"]'}, "population_names"),
        ({"population_names": '["ancestral", "b"]'}, "reserved"),
        ({"mean_depth": '"fifteen"'}, "mean_depth"),
    ],
)
def test_impossible_simulation_settings_are_refused(tmp_path, changes, expected_message):
    with pytest.raises(SimConfigError, match=expected_message):
        simulate(_small_config(tmp_path, **changes), seed=1, out_dir=tmp_path / "sim")


def test_unknown_or_missing_simulation_setting_is_refused(tmp_path):
    text = SIM_CONFIG.read_text(encoding="utf-8").replace("mean_depth =", "mean_dept =")
    config = tmp_path / "typo.toml"
    config.write_text(text, encoding="utf-8")

    with pytest.raises(SimConfigError, match="mean_dept"):
        simulate(config, seed=1, out_dir=tmp_path / "sim")


def test_missing_simulation_config_file_is_refused(tmp_path):
    with pytest.raises(SimConfigError, match="no_such.toml"):
        simulate(tmp_path / "no_such.toml", seed=1, out_dir=tmp_path / "sim")


def test_too_few_snps_for_the_request_is_refused(tmp_path):
    # A 10 kb chromosome carries only a handful of SNPs, far fewer than 300.
    config = _small_config(tmp_path, chromosome_length=10_000)

    with pytest.raises(SimConfigError, match="increase chromosome_length"):
        simulate(config, seed=1, out_dir=tmp_path / "sim")


# --- Ticket 08: relatives and replicates ---------------------------------------------------


def _truth(result):
    return json.loads(result.truth.read_text(encoding="utf-8"))


def _pairs(truth, relation):
    return [(r["a"], r["b"]) for r in truth["relationships"] if r["relation"] == relation]


def test_truth_lists_the_planted_relatives_and_replicates(tmp_path):
    # Default design per population: one full-sib family (two sampled parents, two
    # offspring) and one half-sib pair; four replicate pairs over the whole dataset.
    result = simulate(_small_config(tmp_path), seed=1, out_dir=tmp_path / "sim")
    truth = _truth(result)

    assert len(_pairs(truth, "parent-offspring")) == 3 * 4
    assert len(_pairs(truth, "full-sib")) == 3 * 1
    assert len(_pairs(truth, "half-sib")) == 3 * 1
    assert len(truth["replicates"]) == 4

    with open(result.sample_sheet, encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    data = read_vcf(result.vcf)
    assert len(data.samples) == 3 * 8 + 4  # one extra sample per replicate pair
    for replicate in truth["replicates"]:
        individuals = {r["individual_id"] for r in rows if r["sample_id"] in replicate["samples"]}
        assert individuals == {replicate["individual_id"]}


def test_parent_and_offspring_are_never_opposite_homozygotes(tmp_path):
    # Mendelian inheritance: a child carries one allele of each parent, so a parent with
    # two REF alleles cannot have a child with two ALT alleles (true genotypes).
    result = simulate(_small_config(tmp_path), seed=2, out_dir=tmp_path / "sim")
    truth = _truth(result)
    genotypes = np.load(result.true_genotypes)["alt_counts"]
    column = {
        s["individual_id"]: i
        for i, s in enumerate(truth["samples"])
        if s["sample_id"].endswith("_L1")
    }

    for parent, child in _pairs(truth, "parent-offspring"):
        p, c = genotypes[:, column[parent]], genotypes[:, column[child]]
        assert not np.any((p == 0) & (c == 2) | (p == 2) & (c == 0)), (parent, child)


def test_replicates_have_the_same_true_genotypes_and_nearly_the_same_calls(tmp_path):
    result = simulate(_small_config(tmp_path), seed=3, out_dir=tmp_path / "sim")
    truth = _truth(result)
    true_genotypes = np.load(result.true_genotypes)["alt_counts"]
    data = read_vcf(result.vcf)
    called = (data.genotypes == 1).sum(axis=2)
    missing = data.genotypes[:, :, 0] == MISSING

    for replicate in truth["replicates"]:
        a, b = (data.samples.index(s) for s in replicate["samples"])
        assert np.array_equal(true_genotypes[:, a], true_genotypes[:, b])
        both_called = ~missing[:, a] & ~missing[:, b]
        concordance = (called[both_called, a] == called[both_called, b]).mean()
        # Independent reads at mean depth 15 disagree only where one library's reads
        # happen to miss an allele: measured at about 0.98 before any depth mask, above
        # T10 = 0.95. PARAMETER (test pass mark): 0.95, the same as T10, so planted
        # replicates are expected to count as the same individual in ticket 06.
        assert concordance >= 0.95


def test_impossible_pedigree_design_is_refused(tmp_path):
    # Two full-sib families of 2 parents + 2 offspring need 8 individuals, plus a half-sib
    # pair needs 2 more: 10 > 8 individuals per population.
    config = _small_config(tmp_path, full_sib_families=2)

    with pytest.raises(SimConfigError, match="individuals_per_population"):
        simulate(config, seed=1, out_dir=tmp_path / "sim")


def _king_table(vcf, prefix):
    """KING-robust kinship for all sample pairs, by PLINK 2: {(id1, id2): kinship}."""
    run_plink2(["--vcf", str(vcf), "--make-king-table"], prefix)
    lines = prefix.with_suffix(".kin0").read_text(encoding="utf-8").splitlines()
    header = lines[0].lstrip("#").split("\t")
    i1, i2, k = header.index("IID1"), header.index("IID2"), header.index("KINSHIP")
    table = {}
    for line in lines[1:]:
        fields = line.split("\t")
        table[frozenset((fields[i1], fields[i2]))] = float(fields[k])
    return table


# Pass marks for the KING test: PARAMETERs whose values the director set (2026-11-21; the
# half-sib mark was lowered from 70% to 60% the same day, because with 9 pairs one seed
# in five or six had only 6 of 9 in the bin). The half-sib mean must still be in its bin.
# Realised relatedness varies around its expected value, so not every pair lands in its bin.
MIN_SHARE_IN_BIN = {"replicate": 1.0, "parent-offspring": 0.9, "full-sib": 0.9, "half-sib": 0.6}
# Degree bins (T9, Manichaikul et al. 2010): duplicate > 0.354, first degree 0.177 to
# 0.354, second degree 0.0884 to 0.177.
EXPECTED_BIN = {
    "replicate": (0.354, 1.0),
    "parent-offspring": (0.177, 0.354),
    "full-sib": (0.177, 0.354),
    "half-sib": (0.0884, 0.177),
}


@pytest.mark.slow
def test_king_places_simulated_relatives_in_the_expected_degree_bins(
    full_dataset, plink2, tmp_path
):
    truth = _truth(full_dataset)
    king = _king_table(full_dataset.vcf, tmp_path / "king")

    kinships = {relation: [] for relation in EXPECTED_BIN}
    for replicate in truth["replicates"]:
        kinships["replicate"].append(king[frozenset(replicate["samples"])])
    for r in truth["relationships"]:
        kinships[r["relation"]].append(king[frozenset((f"{r['a']}_L1", f"{r['b']}_L1"))])

    for relation, values in kinships.items():
        low, high = EXPECTED_BIN[relation]
        values = np.array(values)
        assert len(values) > 0, relation
        share_in_bin = ((values >= low) & (values <= high)).mean()
        assert share_in_bin >= MIN_SHARE_IN_BIN[relation], (relation, values.round(3))
        assert low <= values.mean() <= high, (relation, values.mean())


def test_sampled_parents_have_their_sex_in_the_sample_sheet(tmp_path):
    result = simulate(_small_config(tmp_path), seed=1, out_dir=tmp_path / "sim")
    truth = _truth(result)
    with open(result.sample_sheet, encoding="utf-8", newline="") as handle:
        sex = {row["individual_id"]: row["sex"] for row in csv.DictReader(handle)}

    fathers = {p["father"] for p in truth["pedigree"] if p["father"]}
    mothers = {p["mother"] for p in truth["pedigree"] if p["mother"]}
    sampled = {p["individual_id"] for p in truth["pedigree"] if p["sampled"]}
    for individual in sampled:
        expected = "M" if individual in fathers else "F" if individual in mothers else "unknown"
        assert sex[individual] == expected, individual


def test_no_families_need_no_offspring_setting(tmp_path):
    config = _small_config(tmp_path, full_sib_families=0, offspring_per_family=0)

    result = simulate(config, seed=1, out_dir=tmp_path / "sim")

    assert not [r for r in _truth(result)["relationships"] if r["relation"] == "full-sib"]
