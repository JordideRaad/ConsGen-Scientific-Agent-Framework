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
from dataclasses import asdict, dataclass, field, replace
from fnmatch import fnmatchcase
from pathlib import Path

import numpy as np

from sciagent.errors import QcInputError
from sciagent.vcf import VcfData

SELECTION_KEYS = ("include", "exclude")
WILDCARDS = ("*", "?")  # the only wildcards (DECISION, director, 2026-11-23)


@dataclass
class SelectionRow:
    """One line of the report's selection table.

    entry: the name or pattern, or "not in the include list" for the sites that no include
        entry matched.
    rule: "include", "exclude, name" or "exclude, pattern".
    chromosomes: how many chromosomes this row removed sites from.
    removed: sites removed by this row (a site is counted under the first row that removes it).
    names: the chromosomes this row removed sites from, in VCF order.
    """

    entry: str
    rule: str
    chromosomes: int
    removed: int
    names: list[str] = field(default_factory=list)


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

    def record(self) -> dict:
        """The selection and its counts, for the provenance record."""
        return asdict(self)


def load_chromosome_selection(path: Path) -> ChromosomeSelection:
    """Read and check the optional [chromosomes] table of the QC config: which chromosomes or
    scaffolds of the dataset's reference may contribute sites (for example, all assembled
    chromosomes except the sex chromosomes of a ZW bird)."""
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
        # fnmatch would also read [...] as a set of characters; "[[]" makes "[" literal.
        pattern = entry.replace("[", "[[]")
        return [c for c in chromosomes if fnmatchcase(c, pattern)]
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
    if not names:
        raise QcInputError(
            "chromosome selection: the VCF has no sites, so there is nothing to select"
        )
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
            SelectionRow(
                "not in the include list", "include", len(dropped), int(mask.sum()), dropped
            )
        )
        keep &= ~mask
    for entry in selection.exclude:
        matched = _matches(entry, names)
        # Counted under the first entry that removes a site, like the variant QC steps.
        mask = keep & np.isin(chrom, matched)
        rule = "exclude, pattern" if _is_pattern(entry) else "exclude, name"
        removed_names = [c for c in names if c in set(chrom[mask])]
        rows.append(SelectionRow(entry, rule, len(removed_names), int(mask.sum()), removed_names))
        keep &= ~mask

    n_selected = int(keep.sum())
    # DECISION (director, 2026-11-23): a selection that leaves no site can only be a config
    # mistake, so it stops the run instead of reporting "no sites".
    if n_selected == 0:
        raise QcInputError(
            "chromosome selection leaves no sites: check the include and exclude lists in "
            "the [chromosomes] table of the QC config"
        )
    selected = data.subset(keep)
    return selected, replace(selection, n_input=n_input, n_selected=n_selected, rows=rows)
