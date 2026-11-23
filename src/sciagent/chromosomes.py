"""Chromosome selection: which chromosomes or scaffolds enter the QC (ticket 16; spec: Slice 1
extension; glossary: Chromosome selection).

DECISION (director, 2026-11-23): an optional [chromosomes] table in the QC config with
optional `include` and `exclude` lists. Each entry is an exact name or a wildcard pattern
(`*` any text, `?` one character), matched case-sensitively against the VCF CHROM values.
Include is applied first, then exclude; with neither list every chromosome is kept. An entry
that matches no chromosome in the VCF is an input error, so that a misspelled exclusion (for
example of the Z chromosome of a ZW bird) cannot pass silently. The selection is applied
before variant QC, and the report states how many sites each entry removed.
"""

import tomllib
from dataclasses import dataclass, field, replace
from fnmatch import fnmatchcase
from pathlib import Path

import numpy as np

from sciagent.errors import QcInputError
from sciagent.vcf import VcfData

SELECTION_KEYS = ("include", "exclude")
WILDCARDS = ("*", "?", "[")  # fnmatch also reads [...] as a character set


@dataclass
class SelectionRow:
    """One line of the report's selection table.

    entry: the name or pattern, or "not in the include list" for the sites that no include
        entry matched.
    rule: "include", "exclude, name" or "exclude, pattern".
    chromosomes: how many chromosomes this row removed sites from.
    removed: sites removed by this row (a site is counted under the first row that removes it).
    """

    entry: str
    rule: str
    chromosomes: int
    removed: int


@dataclass
class ChromosomeSelection:
    """The selection from the QC config, and what it did to one VCF.

    include, exclude: the lists from the config (empty when not given).
    n_input: sites in the input VCF; n_selected: sites left for variant QC.
    rows: the sites removed, per entry (see SelectionRow).
    """

    include: list[str] = field(default_factory=list)
    exclude: list[str] = field(default_factory=list)
    n_input: int = 0
    n_selected: int = 0
    rows: list[SelectionRow] = field(default_factory=list)

    @property
    def applied(self) -> bool:
        """Did the config ask for a selection at all?"""
        return bool(self.include or self.exclude)


def load_chromosome_selection(path: Path) -> ChromosomeSelection:
    """Read and check the optional [chromosomes] table of the QC config."""
    with Path(path).open("rb") as handle:
        table = tomllib.load(handle).get("chromosomes", {})
    if not isinstance(table, dict):
        raise QcInputError(f"config file {path}: chromosomes must be a [chromosomes] table")
    unknown = sorted(set(table) - set(SELECTION_KEYS))
    if unknown:
        raise QcInputError(
            f"config file {path}: unknown keys in [chromosomes]: {unknown}; "
            f"allowed: {list(SELECTION_KEYS)}"
        )
    lists = {}
    for key in SELECTION_KEYS:
        entries = table.get(key, [])
        if not isinstance(entries, list):
            raise QcInputError(
                f"config file {path}: [chromosomes] {key} must be a list of names, "
                f'for example {key} = ["CM059454.1"]'
            )
        if not all(isinstance(e, str) for e in entries):
            raise QcInputError(f"config file {path}: [chromosomes] {key} entries must be text")
        if any(not e.strip() for e in entries):
            raise QcInputError(f"config file {path}: [chromosomes] {key} has an empty entry")
        lists[key] = entries
    return ChromosomeSelection(include=lists["include"], exclude=lists["exclude"])


def _is_pattern(entry: str) -> bool:
    return any(w in entry for w in WILDCARDS)


def _matches(entry: str, chromosomes: list[str]) -> list[str]:
    """The chromosomes this entry names: by wildcard pattern, or by exact name."""
    if _is_pattern(entry):
        return [c for c in chromosomes if fnmatchcase(c, entry)]
    return [entry] if entry in chromosomes else []


def select_chromosomes(
    data: VcfData, selection: ChromosomeSelection
) -> tuple[VcfData, ChromosomeSelection]:
    """Keep the sites on the selected chromosomes. Returns the selected data and the
    selection with its counts filled in. Raises QcInputError when an entry matches no
    chromosome in the VCF, or when no site is left."""
    chrom = np.array(data.chrom, dtype=object)
    n_input = len(chrom)
    if not selection.applied:
        return data, replace(selection, n_input=n_input, n_selected=n_input)

    names = list(dict.fromkeys(data.chrom))  # each chromosome once, in VCF order
    unmatched = [
        f"{key} {entry!r}"
        for key, entries in (("include", selection.include), ("exclude", selection.exclude))
        for entry in entries
        if not _matches(entry, names)
    ]
    if unmatched:
        raise QcInputError(
            "chromosome selection: no chromosome in the VCF matches "
            + ", ".join(unmatched)
            + " (names are case-sensitive). Chromosomes in the VCF include: "
            + ", ".join(names[:5])
            + (f" and {len(names) - 5} more" if len(names) > 5 else "")
        )

    keep = np.ones(n_input, dtype=bool)
    rows = []
    if selection.include:
        included = {c for entry in selection.include for c in _matches(entry, names)}
        dropped = [c for c in names if c not in included]
        mask = np.isin(chrom, dropped)
        rows.append(
            SelectionRow("not in the include list", "include", len(dropped), int(mask.sum()))
        )
        keep &= ~mask
    for entry in selection.exclude:
        matched = _matches(entry, names)
        # Counted under the first entry that removes a site, like the variant QC steps.
        mask = keep & np.isin(chrom, matched)
        rule = "exclude, pattern" if _is_pattern(entry) else "exclude, name"
        rows.append(SelectionRow(entry, rule, len(set(chrom[mask])), int(mask.sum())))
        keep &= ~mask

    n_selected = int(keep.sum())
    if n_selected == 0:
        raise QcInputError(
            "chromosome selection leaves no sites: check the include and exclude lists in "
            "the [chromosomes] table of the QC config"
        )
    kept_chroms = set(chrom[keep])
    selected = replace(
        data,
        chrom=[c for c, k in zip(data.chrom, keep, strict=True) if k],
        pos=data.pos[keep],
        ref=[x for x, k in zip(data.ref, keep, strict=True) if k],
        alt=[x for x, k in zip(data.alt, keep, strict=True) if k],
        genotypes=data.genotypes[keep],
        depths=data.depths[keep],
        ids=[x for x, k in zip(data.ids, keep, strict=True) if k],
        qual=[x for x, k in zip(data.qual, keep, strict=True) if k],
        filter=[x for x, k in zip(data.filter, keep, strict=True) if k],
        info=[x for x, k in zip(data.info, keep, strict=True) if k],
        # Drop the ##contig lines of chromosomes that are no longer in the data.
        meta=[m for m in data.meta if not _contig_removed(m, kept_chroms)],
    )
    return selected, replace(selection, n_input=n_input, n_selected=n_selected, rows=rows)


def _contig_removed(meta_line: str, kept: set[str]) -> bool:
    """Is this a ##contig line for a chromosome that the selection removed?"""
    if not meta_line.startswith("##contig=<ID="):
        return False
    contig_id = meta_line[len("##contig=<ID=") :].split(",")[0].rstrip(">")
    return contig_id not in kept
