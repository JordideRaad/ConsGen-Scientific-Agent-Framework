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


def test_reader_and_plink2_agree_on_genotypes_and_missingness(tmp_path, plink2):
    vcf_path = tmp_path / "tiny.vcf"
    vcf_path.write_text(TINY_VCF, encoding="utf-8", newline="")
    prefix = tmp_path / "plink"

    _run_plink_on(vcf_path, prefix)
    ours = read_vcf(vcf_path)

    # Genotypes: count of REF alleles (allele index 0) per site and sample, None if missing.
    plink_samples, plink_counts = _plink_ref_counts(prefix.with_suffix(".raw"))
    assert plink_samples == ours.samples
    missing = ours.genotypes[:, :, 0] == MISSING
    our_counts = (ours.genotypes == 0).sum(axis=2).astype(object)
    our_counts[missing] = None
    assert our_counts.tolist() == plink_counts.tolist()

    # Missingness per sample and per site.
    plink_sample_miss = _plink_missingness(prefix.with_suffix(".smiss"), "IID")
    # missing has shape (sites, samples): axis 0 averages over sites, axis 1 over samples.
    assert plink_sample_miss == pytest.approx(
        dict(zip(ours.samples, missing.mean(axis=0), strict=True))
    )
    plink_site_miss = _plink_missingness(prefix.with_suffix(".vmiss"), "ID")
    site_ids = [f"{c}:{p}" for c, p in zip(ours.chrom, ours.pos, strict=True)]
    assert plink_site_miss == pytest.approx(
        dict(zip(site_ids, missing.mean(axis=1), strict=True)), abs=1e-6
    )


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
