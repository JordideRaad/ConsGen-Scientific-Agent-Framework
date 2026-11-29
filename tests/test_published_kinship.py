"""Ticket 31: agreement of a QC report's KING-robust kinships with a published kinship matrix
(`sciagent check kinship`; DECISIONs, director, 2026-11-29).

The published file (Chaille et al. 2024, Dryad): N lines of sample IDs, then an N x N
tab-separated matrix in that order, with -1 on the diagonal and as the missing-data code.
ASSUMPTION (ticket 31): IDs match exactly, or else after removing leading zeros (`24` = `024`).
The report's kinships are compared twice: as the QC run computed them (retained sites, depth
mask), and recomputed with PLINK 2 on the full input VCF (no filters, no depth mask).
"""

import numpy as np
import pytest
from conftest import QC_TEST_CONFIG, hwe_genotypes, write_dataset

from sciagent.plink import plink_number, read_plink_table
from sciagent.qc import run_qc

N_SAMPLES, N_SITES = 20, 300


def report_with_zero_padded_ids(tmp_path, depths=None):
    """20 individuals named 01 ... 020 (group "0") at 300 unlinked sites; every site passes."""
    rng = np.random.default_rng(31)
    genotypes = hwe_genotypes(rng, N_SAMPLES, N_SITES, 0.2, 0.8)
    chroms = [f"c{i}" for i in range(N_SITES)]
    vcf, sheet = write_dataset(tmp_path, [("0", N_SAMPLES)], genotypes, depths, chroms)
    return run_qc(vcf, sheet, QC_TEST_CONFIG, tmp_path / "out", pca=False, pdf=False)


def report_kinships(result):
    """The QC run's own KING-robust values: (sample, sample) -> kinship."""
    (kin0,) = result.report_path.parent.glob("*_work/king.kin0")
    return {
        (row["IID1"], row["IID2"]): plink_number(row["KINSHIP"]) for row in read_plink_table(kin0)
    }


def write_published(path, ids, kinship, missing=()):
    """A published-style matrix: ids without leading zeros, then the matrix (diagonal -1).
    kinship: (a, b) -> value in the report's IDs; missing: pairs written as -1."""
    names = [s.lstrip("0") for s in ids]
    rows = []
    for a in ids:
        cells = []
        for b in ids:
            if a == b or (a, b) in missing or (b, a) in missing:
                cells.append("-1")
            else:
                cells.append(repr(kinship.get((a, b), kinship.get((b, a)))))
        rows.append("\t".join(cells))
    path.write_text("\n".join(names + rows) + "\n", encoding="utf-8")
    return path


def test_a_constant_shift_gives_a_known_agreement(tmp_path, plink2):
    # Known answer: the published values are the report's own plus 0.01, under IDs without
    # leading zeros. So ours - published is -0.01 for every pair, both correlations are 1,
    # and every pair lands in the same T9 bin unless the shift crosses a bin bound.
    from sciagent.published_kinship import compare_published_kinship

    result = report_with_zero_padded_ids(tmp_path)
    ours = report_kinships(result)
    ids = [f"0{k}" for k in range(1, N_SAMPLES + 1)]
    published = write_published(tmp_path / "pub.txt", ids, {p: v + 0.01 for p, v in ours.items()})

    agreement = compare_published_kinship(result.report_path, published)

    qc = agreement.qc
    assert qc.pairs == N_SAMPLES * (N_SAMPLES - 1) // 2
    assert qc.missing_published == 0
    assert qc.median_difference == pytest.approx(-0.01, abs=1e-9)
    assert qc.pearson == pytest.approx(1.0, abs=1e-9)
    assert qc.spearman == pytest.approx(1.0, abs=1e-9)
    assert qc.max_abs_difference == pytest.approx(0.01, abs=1e-9)


def test_the_full_set_comparison_uses_the_input_vcf_without_the_depth_mask(tmp_path, plink2):
    # Known answer: 10% of genotypes have depth 3, below T1 = 5, so the QC run sets them to
    # missing; the full-set recomputation keeps them. With a published matrix equal to the
    # QC run's own values, the QC comparison agrees exactly and the full set does not.
    from sciagent.published_kinship import compare_published_kinship

    depths = np.full((N_SITES, N_SAMPLES), 10)
    depths[np.random.default_rng(7).random(depths.shape) < 0.10] = 3
    result = report_with_zero_padded_ids(tmp_path, depths=depths)
    ids = [f"0{k}" for k in range(1, N_SAMPLES + 1)]
    published = write_published(tmp_path / "pub.txt", ids, report_kinships(result))

    agreement = compare_published_kinship(result.report_path, published)

    assert agreement.qc.max_abs_difference == pytest.approx(0.0, abs=1e-6)
    # Identical values: every pair in the same T9 bin, quartiles of the difference 0, and a
    # perfect rank correlation (spec review, ticket 31).
    assert agreement.qc.same_bin_share == 1.0
    assert agreement.qc.difference_q25 == pytest.approx(0.0, abs=1e-6)
    assert agreement.qc.difference_q75 == pytest.approx(0.0, abs=1e-6)
    assert agreement.qc.spearman == pytest.approx(1.0, abs=1e-9)
    assert agreement.full_set.spearman < 1.0  # the full set rests on other genotypes
    assert agreement.full_set.max_abs_difference > 0.001
    assert agreement.full_set.sites == N_SITES
    assert agreement.qc.sites == result.variant_qc.n_retained
    assert agreement.ids_matched_without_zeros == N_SAMPLES


def test_missing_values_are_counted_and_the_most_different_pair_is_listed_first(tmp_path, plink2):
    # Known answer: two pairs are written as missing (-1), and one pair is 0.2 above our
    # value while the rest equal ours. The missing pairs are counted, not compared, and the
    # 0.2 pair heads the list of largest differences.
    from sciagent.published_kinship import compare_published_kinship

    result = report_with_zero_padded_ids(tmp_path)
    ours = report_kinships(result)
    ids = [f"0{k}" for k in range(1, N_SAMPLES + 1)]
    changed = dict(ours)
    target = ("03", "07") if ("03", "07") in ours else ("07", "03")
    changed[target] += 0.2
    missing = {("01", "02"), ("05", "09")}
    published = write_published(tmp_path / "pub.txt", ids, changed, missing=missing)

    agreement = compare_published_kinship(result.report_path, published)

    assert agreement.qc.missing_published == 2
    assert agreement.qc.pairs == N_SAMPLES * (N_SAMPLES - 1) // 2 - 2
    top = agreement.qc.largest[0]
    assert {top.sample_a, top.sample_b} == {"03", "07"}
    assert top.difference == pytest.approx(-0.2, abs=1e-9)
    assert agreement.qc.median_difference == pytest.approx(0.0, abs=1e-9)


@pytest.mark.parametrize(
    ("damage", "message"),
    [
        ("drop_bird", "not in the published file: 020"),  # a bird missing from the file
        ("unknown_id", "'99' matches no sample"),  # an ID the report does not have
        ("asymmetric", "not symmetric"),
        ("diagonal", "diagonal"),
        ("ragged", "N x N matrix"),
        ("nan_cell", "not a number"),  # review: was misreported as "not symmetric"
    ],
)
def test_a_published_file_that_does_not_fit_stops_with_a_clear_message(
    tmp_path, plink2, damage, message
):
    # Planted errors (ticket 31): each damaged file stops the comparison and says why.
    from sciagent.errors import QcInputError
    from sciagent.published_kinship import compare_published_kinship

    result = report_with_zero_padded_ids(tmp_path)
    ours = report_kinships(result)
    ids = [f"0{k}" for k in range(1, N_SAMPLES + 1)]
    path = tmp_path / "pub.txt"
    if damage == "drop_bird":
        write_published(path, ids[:-1], ours)
    else:
        write_published(path, ids, ours)
        lines = path.read_text(encoding="utf-8").splitlines()
        n = N_SAMPLES
        if damage == "unknown_id":
            lines[n - 1] = "99"
        elif damage == "asymmetric":
            cells = lines[n].split("\t")
            cells[1] = "0.4"
            lines[n] = "\t".join(cells)
        elif damage == "diagonal":
            cells = lines[n].split("\t")
            cells[0] = "0.5"
            lines[n] = "\t".join(cells)
        elif damage == "ragged":
            lines[n + 3] = "\t".join(lines[n + 3].split("\t")[:-1])
        elif damage == "nan_cell":
            cells = lines[n].split("\t")
            cells[1] = "nan"
            lines[n] = "\t".join(cells)
        path.write_text("\n".join(lines) + "\n", encoding="utf-8")

    with pytest.raises(QcInputError, match=message):
        compare_published_kinship(result.report_path, path)


def test_the_check_command_prints_the_agreement_and_writes_a_new_record_only(tmp_path, plink2):
    # CLI (ticket 31): prints both comparisons and the provenance; --out writes a JSON record
    # with the inputs' checksums, and refuses to overwrite an existing file.
    import json
    import subprocess
    import sys

    result = report_with_zero_padded_ids(tmp_path)
    ids = [f"0{k}" for k in range(1, N_SAMPLES + 1)]
    published = write_published(tmp_path / "pub.txt", ids, report_kinships(result))
    out = tmp_path / "agreement.json"
    command = [sys.executable, "-m", "sciagent", "check", "kinship",
               "--report", str(result.report_path), "--published", str(published),
               "--out", str(out)]  # fmt: skip

    done = subprocess.run(command, capture_output=True, text=True)

    assert done.returncode == 0, done.stderr
    assert "QC run (retained sites" in done.stdout and "full input VCF" in done.stdout
    record = json.loads(out.read_text(encoding="utf-8"))
    roles = {i["role"] for i in record["provenance"]["inputs"]}
    assert roles == {"report", "published", "vcf", "king_table", "filtered_vcf"}
    again = subprocess.run(command, capture_output=True, text=True)
    assert again.returncode != 0 and "exists already" in again.stderr


def test_a_changed_input_vcf_stops_the_full_set_comparison(tmp_path, plink2):
    # Code review (ticket 31): the full-set comparison re-reads the input VCF, so it must be
    # the file the QC run read (its SHA-256 in the provenance record), not a replaced one.
    from sciagent.errors import QcInputError
    from sciagent.published_kinship import compare_published_kinship

    result = report_with_zero_padded_ids(tmp_path)
    ids = [f"0{k}" for k in range(1, N_SAMPLES + 1)]
    published = write_published(tmp_path / "pub.txt", ids, report_kinships(result))
    vcf = tmp_path / "data.vcf"
    vcf.write_text(vcf.read_text(encoding="utf-8") + "\n", encoding="utf-8")

    with pytest.raises(QcInputError, match="changed since the QC run"):
        compare_published_kinship(result.report_path, published)


def test_pairs_below_t17_are_left_out_of_the_degree_bin_share(tmp_path, plink2):
    # Code review (ticket 31): as in the report, a pair with fewer than T17 shared sites has
    # no degree. With T17 = 301 and 300 sites, every pair is below it.
    import re

    from sciagent.published_kinship import compare_published_kinship

    rng = np.random.default_rng(31)
    genotypes = hwe_genotypes(rng, N_SAMPLES, N_SITES, 0.2, 0.8)
    vcf, sheet = write_dataset(
        tmp_path, [("0", N_SAMPLES)], genotypes, chroms=[f"c{i}" for i in range(N_SITES)]
    )
    config = tmp_path / "t17.toml"
    config.write_text(
        re.sub(r"(?m)^min_shared_sites = \d+", "min_shared_sites = 301",
               QC_TEST_CONFIG.read_text(encoding="utf-8")),
        encoding="utf-8",
    )  # fmt: skip
    result = run_qc(vcf, sheet, config, tmp_path / "out", pca=False, pdf=False)
    ids = [f"0{k}" for k in range(1, N_SAMPLES + 1)]
    published = write_published(tmp_path / "pub.txt", ids, report_kinships(result))

    agreement = compare_published_kinship(result.report_path, published)

    assert agreement.qc.below_t17 == N_SAMPLES * (N_SAMPLES - 1) // 2
    assert agreement.qc.same_bin_share is None


def test_an_out_file_in_a_missing_folder_is_refused_before_any_work(tmp_path, plink2):
    import subprocess
    import sys

    result = report_with_zero_padded_ids(tmp_path)
    ids = [f"0{k}" for k in range(1, N_SAMPLES + 1)]
    published = write_published(tmp_path / "pub.txt", ids, report_kinships(result))
    command = [sys.executable, "-m", "sciagent", "check", "kinship",
               "--report", str(result.report_path), "--published", str(published),
               "--out", str(tmp_path / "no_such_folder" / "a.json")]  # fmt: skip

    done = subprocess.run(command, capture_output=True, text=True)

    assert done.returncode == 2 and "folder" in done.stderr and "Traceback" not in done.stderr
    assert "Agreement" not in done.stdout  # refused before the comparison ran
