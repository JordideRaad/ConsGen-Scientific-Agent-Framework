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


def _small_config(tmp_path, **changes):
    """The default simulation config with some values changed, for fast tests."""
    small = {"individuals_per_population": 8, "n_chromosomes": 2, "snps_per_chromosome": 300}
    small.update(changes)
    lines = []
    for line in SIM_CONFIG.read_text(encoding="utf-8").splitlines():
        key = line.split("=")[0].strip()
        lines.append(f"{key} = {small[key]}" if key in small else line)
    path = tmp_path / "sim_small.toml"
    path.write_text("\n".join(lines), encoding="utf-8")
    return path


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
    assert len(data.samples) == 3 * 8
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
    assert len({row["individual_id"] for row in rows}) == 3 * 8  # no replicates yet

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


def test_groups_differ_by_the_target_amount(tmp_path):
    # Full-size default config: Hudson's F_ST between each pair of groups, on the true
    # (simulated) genotypes, is in the target range (spec: about 0.05 to 0.10).
    result = simulate(SIM_CONFIG, seed=5, out_dir=tmp_path / "sim")

    truth = json.loads(result.truth.read_text(encoding="utf-8"))
    fst = truth["true_fst"]
    assert len(fst) == 3  # three pairs of groups
    for pair, value in fst.items():
        assert 0.05 <= value <= 0.10, pair


def test_plink2_and_the_qc_run_accept_the_simulated_data(tmp_path, plink2):
    result = simulate(_small_config(tmp_path), seed=6, out_dir=tmp_path / "sim")

    run_plink2(["--vcf", str(result.vcf), "--missing"], tmp_path / "plink")
    qc = run_qc(result.vcf, result.sample_sheet, QC_CONFIG, tmp_path / "qc")
    assert len(qc.sample_missingness) == 24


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
