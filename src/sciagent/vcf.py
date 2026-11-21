"""A small VCF reader for diploid SNP data (DECISION G-Q12: our own parser, ADR 0001).

Reads plain or gzipped VCF files. It keeps only what the QC checks need and is
deliberately simple, so that every line can be explained.
"""

import gzip
from dataclasses import dataclass
from pathlib import Path
from typing import TextIO

import numpy as np

from sciagent.errors import QcInputError

MISSING = -1  # code for a missing allele in the genotype array
MAX_ALLELE_INDEX = 127  # largest allele number that fits in the int8 genotype array

FIXED_COLUMNS = ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"]


@dataclass
class VcfData:
    """Genotypes from a VCF.

    samples: sample names, in VCF column order (one name per sequenced library).
    chrom, pos, ref, alt: one entry per site (row of the VCF).
    genotypes: integer array of shape (sites, samples, 2) with the two allele indices of each
        diploid genotype (0 = REF, 1 = first ALT, ...). A missing genotype is (-1, -1).
    """

    samples: list[str]
    chrom: list[str]
    pos: np.ndarray
    ref: list[str]
    alt: list[str]
    genotypes: np.ndarray


class VcfFormatError(QcInputError):
    """The VCF file cannot be read; the message says where and why."""


def _open_text(path: Path) -> TextIO:
    """Open a plain or gzipped (including bgzipped) text file for reading."""
    try:
        with open(path, "rb") as handle:
            magic = handle.read(2)
    except FileNotFoundError:
        raise VcfFormatError(f"VCF file not found: {path}") from None
    if magic == b"\x1f\x8b":  # the first two bytes of every gzip file
        return gzip.open(path, "rt", encoding="utf-8")
    return open(path, encoding="utf-8")


def _parse_genotype(text: str, n_alleles: int, line_number: int) -> tuple[int, int]:
    """Turn a GT value such as '0/1', '1|1' or './.' into two allele indices.

    n_alleles: the number of alleles at the site (REF plus each ALT); a genotype may only
    refer to alleles 0 to n_alleles - 1.
    """
    if text in (".", "./.", ".|."):
        return (MISSING, MISSING)
    alleles = text.replace("|", "/").split("/")
    if len(alleles) != 2:
        raise VcfFormatError(
            f"line {line_number}: genotype '{text}' is not diploid; only diploid data is supported"
        )
    if "." in alleles:
        # A half-call such as './1'. DECISION (director, 2026-11-21): refuse them, as
        # PLINK 2 does by default (--vcf-half-call error), rather than treat them as missing.
        raise VcfFormatError(
            f"line {line_number}: half-call genotype '{text}' (one allele missing) is not supported"
        )
    try:
        first, second = int(alleles[0]), int(alleles[1])
    except ValueError:
        raise VcfFormatError(f"line {line_number}: genotype '{text}' is not valid") from None
    if max(first, second) > MAX_ALLELE_INDEX or min(first, second) < 0:
        raise VcfFormatError(
            f"line {line_number}: allele number in genotype '{text}' is outside 0 to "
            f"{MAX_ALLELE_INDEX}; sites with that many alleles are not supported"
        )
    for allele in (first, second):
        if allele >= n_alleles:
            raise VcfFormatError(
                f"line {line_number}: genotype '{text}' refers to allele {allele}, but the "
                f"site has only {n_alleles} alleles (REF plus ALT)"
            )
    return (first, second)


def read_vcf(path: Path) -> VcfData:
    """Read a VCF file and return its sample names, sites and genotypes.

    Each sample column is one sequenced library (glossary: Sample); each data line is one
    site. Raises VcfFormatError, with the line number, for anything that cannot be read.
    """
    try:
        with _open_text(path) as handle:
            return _parse_lines(handle, path)
    except UnicodeDecodeError:
        raise VcfFormatError(f"{path} is not UTF-8 text; is it a VCF file?") from None
    except (OSError, EOFError) as error:
        # For example a truncated or corrupt gzip file, or a folder instead of a file.
        raise VcfFormatError(f"{path} cannot be read: {error}") from None


def _parse_lines(handle: TextIO, path: Path) -> VcfData:
    """Parse the lines of an open VCF file (see read_vcf)."""
    samples: list[str] | None = None
    chrom, pos, ref, alt, genotype_rows = [], [], [], [], []

    for line_number, line in enumerate(handle, start=1):
        line = line.rstrip("\r\n")
        if line.startswith("##") or not line:
            continue  # meta-information lines and blank lines
        fields = line.split("\t")
        if line.startswith("#CHROM"):
            if samples is not None:
                raise VcfFormatError(
                    f"line {line_number}: second #CHROM header line; were two VCF files "
                    "joined together?"
                )
            if fields[:9] != FIXED_COLUMNS or len(fields) < 10:
                raise VcfFormatError(
                    f"line {line_number}: header must start with the nine standard columns "
                    "followed by at least one sample"
                )
            samples = fields[9:]
            repeated = sorted({name for name in samples if samples.count(name) > 1})
            if repeated:
                raise VcfFormatError(
                    f"line {line_number}: sample names appear more than once in the "
                    f"header: {', '.join(repeated)}"
                )
            continue
        if line.startswith("#"):
            raise VcfFormatError(
                f"line {line_number}: unexpected header line starting with a single '#'"
            )
        if samples is None:
            raise VcfFormatError(f"line {line_number}: data line before the #CHROM header")
        if len(fields) != 9 + len(samples):
            raise VcfFormatError(
                f"line {line_number}: expected {9 + len(samples)} tab-separated columns, "
                f"found {len(fields)}"
            )
        try:
            position = int(fields[1])
        except ValueError:
            raise VcfFormatError(
                f"line {line_number}: POS '{fields[1]}' is not a whole number"
            ) from None
        format_keys = fields[8].split(":")
        if format_keys[0] != "GT":
            raise VcfFormatError(f"line {line_number}: FORMAT must start with GT")

        # ALT is "." when the site has no alternative allele, otherwise a comma list.
        n_alleles = 1 if fields[4] == "." else 1 + len(fields[4].split(","))
        row = []
        for sample_field in fields[9:]:
            # The VCF standard allows trailing FORMAT values to be dropped, so GT is
            # always the first value of the sample field.
            gt_text = sample_field.split(":")[0]
            row.append(_parse_genotype(gt_text, n_alleles, line_number))

        chrom.append(fields[0])
        pos.append(position)
        ref.append(fields[3])
        alt.append(fields[4])
        genotype_rows.append(row)

    if samples is None:
        raise VcfFormatError("no #CHROM header line found; is this a VCF file?")
    if not genotype_rows:
        raise VcfFormatError(f"{path} has a header but no data lines (no sites to check)")

    genotypes = np.array(genotype_rows, dtype=np.int8).reshape(len(genotype_rows), len(samples), 2)
    return VcfData(samples, chrom, np.array(pos, dtype=np.int64), ref, alt, genotypes)
