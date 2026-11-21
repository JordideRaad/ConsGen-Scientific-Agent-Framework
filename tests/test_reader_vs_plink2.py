"""Seam 4: our VCF reader and PLINK 2 must read the same VCF the same way (DECISION G-Q12).

Our reader is checked against an established tool rather than against our own
expectations only, so a parsing mistake in our code shows up as a disagreement.
"""

import numpy as np
import pytest
from conftest import TINY_VCF

from sciagent.plink import PlinkError, run_plink2
from sciagent.vcf import MISSING, read_vcf


def _plink_ref_counts(raw_path):
    """Read a PLINK 2 '--export A' file: per sample, the count of the REF allele per site
    (0, 1, 2, or None when missing). Returns (sample names, sites x samples array)."""
    lines = raw_path.read_text(encoding="utf-8").splitlines()
    samples, rows = [], []
    for line in lines[1:]:  # first line is the header
        fields = line.split("\t")
        samples.append(fields[1])  # IID column
        rows.append([None if value == "NA" else int(value) for value in fields[6:]])
    return samples, np.array(rows, dtype=object).T  # transpose to sites x samples


def _plink_missingness(path, id_column):
    """Read a PLINK 2 .smiss or .vmiss file: {id: F_MISS}."""
    lines = path.read_text(encoding="utf-8").splitlines()
    header = lines[0].lstrip("#").split("\t")
    id_index, f_index = header.index(id_column), header.index("F_MISS")
    return {
        fields[id_index]: float(fields[f_index]) for fields in (ln.split("\t") for ln in lines[1:])
    }


def _run_plink_on(vcf_path, out_prefix):
    run_plink2(
        [
            "--vcf", str(vcf_path),
            "--set-missing-var-ids", "@:#",  # name sites CHROM:POS, since the VCF IDs are "."
            "--export", "A",
            "--missing",
        ],
        out_prefix,
    )  # fmt: skip


def _disagreements(ours, prefix):
    """Compare our reading of a VCF with PLINK 2's output files at `prefix`.

    Returns a list of human-readable disagreements; an empty list means full agreement.
    """
    problems = []
    plink_samples, plink_counts = _plink_ref_counts(prefix.with_suffix(".raw"))
    if plink_samples != ours.samples:
        problems.append(f"sample names differ: {plink_samples} vs {ours.samples}")
        return problems

    # Genotypes: count of REF alleles (allele index 0) per site and sample, None if missing.
    missing = ours.genotypes[:, :, 0] == MISSING
    our_counts = (ours.genotypes == 0).sum(axis=2).astype(object)
    our_counts[missing] = None
    for site, sample in zip(*np.nonzero(our_counts != plink_counts), strict=True):
        problems.append(
            f"site {ours.chrom[site]}:{ours.pos[site]}, sample {ours.samples[sample]}: "
            f"ours {our_counts[site, sample]}, PLINK 2 {plink_counts[site, sample]}"
        )

    # Missingness per sample and per site. `missing` has shape (sites, samples): axis 0
    # averages over sites (per sample), axis 1 over samples (per site).
    plink_sample_miss = _plink_missingness(prefix.with_suffix(".smiss"), "IID")
    ours_sample_miss = dict(zip(ours.samples, missing.mean(axis=0), strict=True))
    if plink_sample_miss != pytest.approx(ours_sample_miss):
        problems.append(f"sample missingness: PLINK 2 {plink_sample_miss}, ours {ours_sample_miss}")
    plink_site_miss = _plink_missingness(prefix.with_suffix(".vmiss"), "ID")
    site_ids = [f"{c}:{p}" for c, p in zip(ours.chrom, ours.pos, strict=True)]
    ours_site_miss = dict(zip(site_ids, missing.mean(axis=1), strict=True))
    if plink_site_miss != pytest.approx(ours_site_miss, abs=1e-6):
        problems.append(f"site missingness: PLINK 2 {plink_site_miss}, ours {ours_site_miss}")
    return problems


def test_reader_and_plink2_agree_on_genotypes_and_missingness(tmp_path, plink2):
    vcf_path = tmp_path / "tiny.vcf"
    vcf_path.write_text(TINY_VCF, encoding="utf-8", newline="")
    prefix = tmp_path / "plink"

    _run_plink_on(vcf_path, prefix)

    assert _disagreements(read_vcf(vcf_path), prefix) == []


def test_cross_check_detects_a_misread_genotype_and_a_missed_missing_call(tmp_path, plink2):
    # Planted error: pretend our reader made two mistakes, then check that the comparison
    # with PLINK 2 catches both. This shows the cross-check can fail, not only pass.
    vcf_path = tmp_path / "tiny.vcf"
    vcf_path.write_text(TINY_VCF, encoding="utf-8", newline="")
    prefix = tmp_path / "plink"
    _run_plink_on(vcf_path, prefix)

    misread = read_vcf(vcf_path)
    misread.genotypes[0, 0] = (1, 1)  # site 1, S1: truly 0/0
    misread.genotypes[1, 1] = (0, 0)  # site 2, S2: truly missing (./.)

    problems = _disagreements(misread, prefix)
    assert any("1:100, sample S1" in p for p in problems)
    assert any("1:200, sample S2" in p for p in problems)
    assert any(p.startswith("sample missingness") for p in problems)


def test_plink2_error_quotes_this_runs_log_not_an_old_one(tmp_path, plink2):
    prefix = tmp_path / "plink"
    prefix.with_suffix(".log").write_text("OLD LOG FROM AN EARLIER RUN", encoding="utf-8")

    with pytest.raises(PlinkError) as caught:
        run_plink2(["--vcf", str(tmp_path / "does_not_exist.vcf"), "--missing"], prefix)

    assert "OLD LOG" not in str(caught.value)


def test_half_call_is_refused_by_both_readers(tmp_path, plink2):
    # Planted error: our reader refuses half-calls because PLINK 2 does (DECISION,
    # director, 2026-11-21). If PLINK 2's behaviour ever changed, this test would show it.
    first_data_line = next(ln for ln in TINY_VCF.splitlines() if ln.startswith("1\t100"))
    broken = TINY_VCF.replace(first_data_line, first_data_line.replace("0/1:12", "./1:12"))
    vcf_path = tmp_path / "half_call.vcf"
    vcf_path.write_text(broken, encoding="utf-8", newline="")

    with pytest.raises(PlinkError, match="half-call"):
        _run_plink_on(vcf_path, tmp_path / "plink")
    with pytest.raises(ValueError, match="half-call"):
        read_vcf(vcf_path)
