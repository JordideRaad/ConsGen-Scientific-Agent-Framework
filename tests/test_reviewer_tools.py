"""Ticket 21: read-only reviewer tools for level-3 scientific review (director, 2026-11-24).

Each tool reads a finished QC report folder (report, provenance record, filtered VCF and
the `_work/` outputs) and returns a compact summary; none changes a file in it. For the
director's own data they run locally only: the AI reviewer is used on simulated and public
data only (DECISION, director, 2026-11-24, option A).
"""

import json
import shutil

import numpy as np
import pytest
from conftest import QC_TEST_CONFIG, hwe_genotypes, write_dataset

from sciagent.errors import QcInputError
from sciagent.qc import run_qc


def report_with_shallow_hets(tmp_path):
    """20 individuals at 300 unlinked sites, two batches. g1's heterozygous calls all have
    DP 7 (kept at T1 = 5, lost at DP 10); every other genotype has DP 20, except the b2 batch
    (g11-g20) at DP 12. Returns the QC result."""
    rng = np.random.default_rng(21)
    genotypes = hwe_genotypes(rng, 20, 300, 0.2, 0.8)
    depths = np.full(genotypes.shape, 20)
    depths[:, 10:] = 12
    depths[genotypes[:, 0] == 1, 0] = 7
    chroms = [f"c{i + 1}" for i in range(300)]
    vcf, sheet = write_dataset(tmp_path, [("g", 20)], genotypes, depths=depths, chroms=chroms)
    rows = sheet.read_text(encoding="utf-8").splitlines()
    rows = rows[:1] + [
        r.replace(",b1", ",b2") if int(r.split(",")[0][1:]) > 10 else r for r in rows[1:]
    ]
    sheet.write_text("\n".join(rows) + "\n", encoding="utf-8")
    return run_qc(vcf, sheet, QC_TEST_CONFIG, tmp_path / "out", pca=False, pdf=False)


def _sample(result, name):
    (row,) = [r for r in result.sample_checks.rows if r.sample == name]
    return row


def _folder_checksums(folder):
    from sciagent.provenance import sha256

    return {p: sha256(p) for p in sorted(folder.rglob("*")) if p.is_file()}


# --- recompute_sample_stats ---------------------------------------------------------------


def test_recomputed_stats_at_t1_equal_the_report_and_a_stricter_depth_drops_shallow_hets(
    tmp_path, plink2
):
    # Known answer: at the report's own depth mask (T1 = 5) every value equals the report's;
    # at DP >= 10 g1 loses all its heterozygous calls (all at DP 7), so its H_O becomes 0 and
    # its F_HOM rises; g2 (DP 20) is unchanged.
    from sciagent.reviewtools import recompute_sample_stats

    result = report_with_shallow_hets(tmp_path)

    stats = {s.sample: s for s in recompute_sample_stats(result.report_path, min_dp=10)}

    for name in ("g1", "g2"):
        row = _sample(result, name)
        assert stats[name].missingness_report == pytest.approx(row.missingness)
        assert stats[name].obs_het_report == pytest.approx(row.obs_het)
        assert stats[name].f_hom_report == pytest.approx(row.het_f, abs=1e-6)
    assert stats["g1"].obs_het_new == 0.0
    assert stats["g1"].f_hom_new > stats["g1"].f_hom_report
    assert stats["g1"].missingness_new > stats["g1"].missingness_report
    assert stats["g2"].obs_het_new == pytest.approx(stats["g2"].obs_het_report)
    at_t1 = {s.sample: s for s in recompute_sample_stats(result.report_path, min_dp=5)}
    assert at_t1["g1"].obs_het_new == pytest.approx(_sample(result, "g1").obs_het)


def test_a_depth_below_t1_is_refused(tmp_path, plink2):
    # Planted error: below T1 the QC already set those calls to missing; they cannot return.
    from sciagent.reviewtools import recompute_sample_stats

    result = report_with_shallow_hets(tmp_path)

    with pytest.raises(QcInputError, match="T1"):
        recompute_sample_stats(result.report_path, min_dp=3)


# --- pair_overlap -------------------------------------------------------------------------


def test_pair_overlap_recomputes_plinks_king_robust(tmp_path, plink2):
    # Known answer: Manichaikul et al. 2010, Eq. 11, from the shared-site counts, equals the
    # KING-robust value PLINK 2 wrote for the report.
    from sciagent.reviewtools import pair_overlap

    result = report_with_shallow_hets(tmp_path)

    for pair in result.pair_checks.pairs[:5]:
        overlap = pair_overlap(result.report_path, pair.sample_a, pair.sample_b)
        assert overlap.king == pytest.approx(pair.kinship, abs=1e-4)
        assert overlap.king_report == pytest.approx(pair.kinship, abs=1e-9)
        assert overlap.shared_sites <= 300


def test_pair_overlap_shows_how_few_sites_a_kinship_rests_on(tmp_path, plink2):
    # Planted error: g7 is missing at 90% of the sites; its kinship rests on about 30.
    from sciagent.reviewtools import pair_overlap

    rng = np.random.default_rng(211)
    genotypes = hwe_genotypes(rng, 20, 300, 0.2, 0.8)
    genotypes[30:, 6] = -1
    chroms = [f"c{i + 1}" for i in range(300)]
    vcf, sheet = write_dataset(tmp_path, [("g", 20)], genotypes, chroms=chroms)
    result = run_qc(vcf, sheet, QC_TEST_CONFIG, tmp_path / "out", pca=False, pdf=False)

    overlap = pair_overlap(result.report_path, "g7", "g8")

    assert overlap.shared_sites == 30


# --- summarise_by -------------------------------------------------------------------------


def test_summary_by_batch_shows_the_lower_depth_batch(tmp_path, plink2):
    # Known answer: batch b1 (g1-g10) has DP 20 except g1's shallow hets; b2 (g11-g20) DP 12.
    from sciagent.reviewtools import summarise_by

    result = report_with_shallow_hets(tmp_path)

    summary = {s.value: s for s in summarise_by(result.report_path, column="batch").groups}

    assert (summary["b1"].samples, summary["b2"].samples) == (10, 10)
    assert summary["b2"].mean_depth == pytest.approx(12.0)
    assert 19.0 < summary["b1"].mean_depth < 20.0  # g1's DP-7 hets pull it below 20
    assert summary["b1"].mean_missingness == summary["b2"].mean_missingness == 0.0


def test_summary_lists_replicate_copies_side_by_side(tmp_path, plink2):
    from sciagent.reviewtools import summarise_by

    result = report_with_shallow_hets(tmp_path)
    sheet = result.report_path.parent.parent / "samples.csv"
    sheet.write_text(sheet.read_text(encoding="utf-8").replace("g12,g12,", "g12,g11,"), "utf-8")
    result = run_qc(
        sheet.parent / "data.vcf",
        sheet,
        QC_TEST_CONFIG,
        sheet.parent / "out2",
        pca=False,
        pdf=False,
    )

    copies = summarise_by(result.report_path, column="batch").replicate_copies

    assert set(copies) == {"g11"}
    assert [c.sample for c in copies["g11"]] == ["g11", "g12"]


def test_an_unknown_column_is_refused(tmp_path, plink2):
    from sciagent.reviewtools import summarise_by

    result = report_with_shallow_hets(tmp_path)

    with pytest.raises(QcInputError, match="no_such_column"):
        summarise_by(result.report_path, column="no_such_column")


# --- check_provenance ---------------------------------------------------------------------


@pytest.mark.xfail(strict=True, reason="ticket 21 review: not implemented yet")
def test_an_untouched_report_passes_every_provenance_check(tmp_path, plink2):
    from sciagent.reviewtools import check_provenance

    result = report_with_shallow_hets(tmp_path)

    checks = check_provenance(result.report_path)

    assert checks and not [c for c in checks if c.ok is False]
    (git,) = [c for c in checks if c.item.startswith("git")]
    assert git.ok is None  # reported, not compared as a pass


def test_a_changed_input_threshold_or_tool_version_is_reported_by_name(tmp_path, plink2):
    # Planted errors: the VCF changed after the run, the config's T7 changed, and the
    # provenance records another PLINK 2 version than the one installed.
    from sciagent.reviewtools import check_provenance

    result = report_with_shallow_hets(tmp_path)
    vcf = tmp_path / "data.vcf"
    vcf.write_text(vcf.read_text(encoding="utf-8") + "\n", encoding="utf-8")
    config = tmp_path / "config_copy.toml"
    record = json.loads(result.provenance_path.read_text(encoding="utf-8"))
    original = next(i["path"] for i in record["inputs"] if i["role"] == "config")
    shutil.copy(original, config)
    text = config.read_text(encoding="utf-8")
    config.write_text(
        text.replace("max_sample_missingness = 0.20", "max_sample_missingness = 0.30"),
        encoding="utf-8",
    )
    record["inputs"] = [
        dict(i, path=str(config)) if i["role"] == "config" else i for i in record["inputs"]
    ]
    record["software"]["tools"]["plink2"]["version"] = "PLINK v1.0 (planted)"
    result.provenance_path.write_text(json.dumps(record), encoding="utf-8")

    failed = {c.item for c in check_provenance(result.report_path) if not c.ok}

    assert "input vcf" in failed
    assert "input config" in failed and "threshold max_sample_missingness" in failed
    assert "tool plink2 version" in failed


# --- Shared rules -------------------------------------------------------------------------


def test_a_folder_without_provenance_is_refused(tmp_path):
    from sciagent.reviewtools import check_provenance

    report = tmp_path / "qc_x.md"
    report.write_text("# QC report: x\n", encoding="utf-8")

    with pytest.raises(QcInputError, match="provenance"):
        check_provenance(report)


def test_the_tools_change_nothing_in_the_report_folder(tmp_path, plink2):
    from sciagent.reviewtools import (
        check_provenance,
        pair_overlap,
        recompute_sample_stats,
        summarise_by,
    )

    result = report_with_shallow_hets(tmp_path)
    folder = result.report_path.parent
    before = _folder_checksums(folder)

    recompute_sample_stats(result.report_path, min_dp=10)
    pair_overlap(result.report_path, "g1", "g2")
    summarise_by(result.report_path, column="batch")
    check_provenance(result.report_path)

    assert _folder_checksums(folder) == before


def test_the_check_commands_run_and_warn_about_private_data(tmp_path, plink2, capsys):
    from sciagent.cli import main

    result = report_with_shallow_hets(tmp_path)
    report = str(result.report_path)

    for args in (
        ["check", "stats", "--report", report, "--min-dp", "10"],
        ["check", "overlap", "--report", report, "--a", "g1", "--b", "g2"],
        ["check", "summary", "--report", report, "--column", "batch"],
        ["check", "provenance", "--report", report],
    ):
        assert main(args) == 0, args
    out = capsys.readouterr().out
    assert "g1" in out and "b2" in out
    with pytest.raises(SystemExit):
        main(["check", "--help"])
    assert "simulated and public data only" in capsys.readouterr().out


# --- Review findings (ticket 21) --------------------------------------------------------

REVIEW_XFAIL = pytest.mark.xfail(strict=True, reason="ticket 21 review: not implemented yet")


@REVIEW_XFAIL
def test_stats_work_when_plink_renames_the_chromosomes(tmp_path, plink2):
    # PLINK 2 writes "chr1" as "1" in its outputs; the site matching must not depend on it.
    from sciagent.reviewtools import recompute_sample_stats

    rng = np.random.default_rng(212)
    genotypes = hwe_genotypes(rng, 20, 60, 0.2, 0.8)
    chroms = [f"chr{i % 3 + 1}" for i in range(60)]
    chroms.sort(key=lambda c: int(c[3:]))
    vcf, sheet = write_dataset(tmp_path, [("g", 20)], genotypes, chroms=chroms)
    result = run_qc(vcf, sheet, QC_TEST_CONFIG, tmp_path / "out", pca=False, pdf=False)

    stats = {s.sample: s for s in recompute_sample_stats(result.report_path, min_dp=10)}

    assert stats["g1"].f_hom_report == pytest.approx(_sample(result, "g1").het_f, abs=1e-6)


@REVIEW_XFAIL
def test_a_moved_report_folder_is_read_from_where_it_is_now(tmp_path, plink2):
    # The report's own outputs are found next to the report, not at the recorded path.
    from sciagent.reviewtools import check_provenance, recompute_sample_stats

    result = report_with_shallow_hets(tmp_path)
    moved = tmp_path / "moved"
    shutil.copytree(result.report_path.parent, moved)
    shutil.rmtree(result.report_path.parent)
    report = moved / result.report_path.name

    stats = recompute_sample_stats(report, min_dp=10)

    assert len(stats) == 20
    assert not [
        c for c in check_provenance(report) if c.item.startswith("output") and c.ok is False
    ]


@REVIEW_XFAIL
def test_a_missing_plink_or_unreadable_config_is_a_fail_line_not_a_crash(
    tmp_path, plink2, monkeypatch
):
    import sciagent.reviewtools
    from sciagent.errors import ToolNotFoundError
    from sciagent.reviewtools import check_provenance

    result = report_with_shallow_hets(tmp_path)

    def no_plink():
        raise ToolNotFoundError("PLINK 2 not found (planted)")

    monkeypatch.setattr(sciagent.reviewtools, "find_plink2", no_plink)
    record = json.loads(result.provenance_path.read_text(encoding="utf-8"))
    broken = tmp_path / "broken.toml"
    broken.write_text("[thresholds]\nmin_genotype_depth = 'five'\n", encoding="utf-8")
    record["inputs"] = [
        dict(i, path=str(broken)) if i["role"] == "config" else i for i in record["inputs"]
    ]
    result.provenance_path.write_text(json.dumps(record), encoding="utf-8")

    failed = {c.item: c.detail for c in check_provenance(result.report_path) if c.ok is False}

    assert "not found (planted)" in failed["tool plink2 version"]
    assert "config" in " ".join(failed)


@REVIEW_XFAIL
def test_a_malformed_provenance_record_is_an_input_error(tmp_path, plink2):
    from sciagent.reviewtools import check_provenance

    result = report_with_shallow_hets(tmp_path)
    result.provenance_path.write_text('{"inputs": []}', encoding="utf-8")

    with pytest.raises(QcInputError, match="provenance"):
        check_provenance(result.report_path)


@REVIEW_XFAIL
def test_a_threshold_added_to_the_config_after_the_run_is_reported(tmp_path, plink2):
    from sciagent.reviewtools import check_provenance

    result = report_with_shallow_hets(tmp_path)
    record = json.loads(result.provenance_path.read_text(encoding="utf-8"))
    del record["thresholds"]["pca_min_individuals"]  # as if the run predates T15
    result.provenance_path.write_text(json.dumps(record), encoding="utf-8")

    failed = {c.item for c in check_provenance(result.report_path) if c.ok is False}

    assert "threshold pca_min_individuals" in failed


@REVIEW_XFAIL
def test_overlap_refuses_a_sample_with_itself_and_leaves_undefined_kinship_undefined(
    tmp_path, plink2
):
    # A sample without a heterozygous call at the shared sites makes KING-robust undefined
    # (its denominator is 0): None, with the reason, never -inf.
    from sciagent.reviewtools import pair_overlap

    rng = np.random.default_rng(213)
    genotypes = hwe_genotypes(rng, 20, 300, 0.2, 0.8)
    genotypes[genotypes[:, 4] == 1, 4] = 0  # g5: no heterozygous call
    chroms = [f"c{i + 1}" for i in range(300)]
    vcf, sheet = write_dataset(tmp_path, [("g", 20)], genotypes, chroms=chroms)
    result = run_qc(vcf, sheet, QC_TEST_CONFIG, tmp_path / "out", pca=False, pdf=False)

    with pytest.raises(QcInputError, match="itself"):
        pair_overlap(result.report_path, "g5", "g5")
    overlap = pair_overlap(result.report_path, "g5", "g6")
    assert overlap.king is None and "no heterozygous call" in overlap.king_note


@REVIEW_XFAIL
def test_every_check_subcommand_warns_about_private_data(capsys):
    from sciagent.cli import main

    for tool in ("stats", "overlap", "summary", "provenance"):
        with pytest.raises(SystemExit):
            main(["check", tool, "--help"])
        assert "simulated and public data only" in capsys.readouterr().out, tool
