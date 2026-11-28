"""A small VCF reader for diploid SNP data (DECISION G-Q12: our own parser, ADR 0001).

Reads plain or gzipped VCF files. It keeps only what the QC checks need and is
deliberately simple, so that every line can be explained.
"""

import gzip
import re
from dataclasses import dataclass
from pathlib import Path
from typing import TextIO

import numpy as np

from sciagent.errors import QcInputError

MISSING = -1  # code for a missing allele in the genotype array, or a missing depth
MAX_ALLELE_INDEX = 127  # largest allele number that fits in the int8 genotype array

FIXED_COLUMNS = ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"]


# DECISION (director, 2026-11-28, ticket 30): PLINK 2 assumes human chromosomes, so a CHROM
# of 23-26 is read as X, Y, XY or MT and a number above 26 stops the run. Stacks de novo
# VCFs name each catalog locus by a number. In PLINK 2's working files only, a contig name
# made only of digits gets this prefix; every other file keeps the original names.
PLINK_CONTIG_PREFIX = "loc"


def plink_contig_name(name: str) -> str:
    """The contig name to write in a PLINK 2 working file: "29" -> "loc29", others unchanged."""
    return PLINK_CONTIG_PREFIX + name if name.isdigit() else name


def check_plink_contig_names(chroms: list[str]) -> None:
    """Stop if a prefixed name equals another contig's name (e.g. "29" and "loc29"): PLINK 2
    would then merge two contigs into one."""
    names = set(chroms)
    for name in dict.fromkeys(chroms):
        renamed = plink_contig_name(name)
        if renamed != name and renamed in names:
            raise QcInputError(
                f"contig '{name}' would be named '{renamed}' in PLINK 2's working files, but "
                f"the VCF already has a contig '{renamed}'; rename one of them in a copy of "
                "the VCF (the raw file stays unchanged)"
            )


@dataclass
class VcfData:
    """Genotypes from a VCF.

    samples: sample names, in VCF column order (one name per sequenced library).
    chrom, pos, ref, alt, ids, qual, filter, info: one entry per site (row of the VCF),
        as text exactly as in the file (except pos, a number).
    genotypes: integer array of shape (sites, samples, 2) with the two allele indices of each
        diploid genotype (0 = REF, 1 = first ALT, ...). A missing genotype is (-1, -1).
    depths: integer array of shape (sites, samples) with the read depth (FORMAT/DP) of
        each genotype, or -1 where the VCF gives no DP value.
    meta: the '##' header lines, in order.
    """

    samples: list[str]
    chrom: list[str]
    pos: np.ndarray
    ref: list[str]
    alt: list[str]
    genotypes: np.ndarray
    depths: np.ndarray
    ids: list[str]
    qual: list[str]
    filter: list[str]
    info: list[str]
    meta: list[str]

    def subset(self, keep: np.ndarray) -> "VcfData":
        """The same data at the sites where `keep` is True (one bool per site, in VCF order).
        Every per-site field is filtered, so none can end up with the wrong length. The
        ##contig lines of chromosomes whose sites were all removed are dropped; contigs that
        had no site to begin with keep their line."""
        keep = np.asarray(keep, dtype=bool)
        rows = np.flatnonzero(keep)
        removed_chroms = set(self.chrom) - {self.chrom[i] for i in rows}

        def pick(values: list[str]) -> list[str]:
            return [values[i] for i in rows]

        return VcfData(
            samples=list(self.samples),
            chrom=pick(self.chrom),
            pos=self.pos[keep],
            ref=pick(self.ref),
            alt=pick(self.alt),
            genotypes=self.genotypes[keep],
            depths=self.depths[keep],
            ids=pick(self.ids),
            qual=pick(self.qual),
            filter=pick(self.filter),
            info=pick(self.info),
            meta=[m for m in self.meta if _contig_id(m) not in removed_chroms],
        )


def _contig_id(meta_line: str) -> str | None:
    """The ID of a ##contig header line (wherever ID= sits in its <...> list), or None for
    any other header line."""
    if not meta_line.startswith("##contig=<"):
        return None
    match = re.search(r"[<,]ID=([^,>]+)", meta_line)
    return match.group(1) if match else None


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


def _parse_depth(values: list[str], dp_index: int | None, line_number: int) -> int:
    """The DP value of one sample field, or MISSING when there is none ('.' or dropped)."""
    if dp_index is None or dp_index >= len(values) or values[dp_index] in ("", "."):
        return MISSING
    try:
        depth = int(values[dp_index])
    except ValueError:
        raise VcfFormatError(
            f"line {line_number}: DP '{values[dp_index]}' is not a whole number"
        ) from None
    if depth < 0:
        raise VcfFormatError(f"line {line_number}: DP {depth} is negative")
    return depth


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
    chrom, pos, ref, alt, genotype_rows, depth_rows = [], [], [], [], [], []
    ids, qual, filters, info, meta = [], [], [], [], []

    for line_number, line in enumerate(handle, start=1):
        line = line.rstrip("\r\n")
        if line.startswith("##"):
            meta.append(line)  # meta-information line
            continue
        if not line:
            continue  # blank line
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
        # DP is optional and may sit anywhere in FORMAT after GT.
        dp_index = format_keys.index("DP") if "DP" in format_keys else None
        row, depth_row = [], []
        for sample_field in fields[9:]:
            # The VCF standard allows trailing FORMAT values to be dropped, so GT is
            # always the first value of the sample field.
            values = sample_field.split(":")
            row.append(_parse_genotype(values[0], n_alleles, line_number))
            depth_row.append(_parse_depth(values, dp_index, line_number))

        chrom.append(fields[0])
        pos.append(position)
        ref.append(fields[3])
        alt.append(fields[4])
        ids.append(fields[2])
        qual.append(fields[5])
        filters.append(fields[6])
        info.append(fields[7])
        genotype_rows.append(row)
        depth_rows.append(depth_row)

    if samples is None:
        raise VcfFormatError("no #CHROM header line found; is this a VCF file?")
    if not genotype_rows:
        raise VcfFormatError(f"{path} has a header but no data lines (no sites to check)")

    genotypes = np.array(genotype_rows, dtype=np.int8).reshape(len(genotype_rows), len(samples), 2)
    depths = np.array(depth_rows, dtype=np.int32).reshape(len(depth_rows), len(samples))
    return VcfData(
        samples, chrom, np.array(pos, dtype=np.int64), ref, alt, genotypes, depths,
        ids, qual, filters, info, meta,
    )  # fmt: skip


def write_gt_vcf(path: Path, data: VcfData, counts: np.ndarray, ids: list[str]) -> None:
    """Write a GT-only VCF of the given ALT counts (sites x samples, -1 = missing) with the
    given site IDs, for PLINK 2 (the sample checks at T16, the reviewer tools)."""
    check_plink_contig_names(data.chrom)  # ticket 30: also for the reviewer tools
    code = {MISSING: "./.", 0: "0/0", 1: "0/1", 2: "1/1"}
    header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(data.samples)
    with open(path, "w", encoding="utf-8", newline="\n") as out:
        out.write('##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n')
        out.write(header + "\n")
        for i in range(len(data.pos)):
            cells = "\t".join(code[int(c)] for c in counts[i])
            chrom = plink_contig_name(data.chrom[i])
            site = f"{chrom}\t{data.pos[i]}\t{ids[i]}\t{data.ref[i]}\t{data.alt[i]}"
            out.write(f"{site}\t.\t.\t.\tGT\t{cells}\n")
