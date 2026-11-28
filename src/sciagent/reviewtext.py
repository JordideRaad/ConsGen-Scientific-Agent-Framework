"""The reviewer tools' compact text (tickets 21 and 27): one function per tool, shared by
`sciagent check` and the MCP server, so that a person and an LLM client see the same output."""

import json
from pathlib import Path

from sciagent.errors import QcInputError
from sciagent.report import summary_file
from sciagent.reviewtools import (
    check_provenance,
    open_report,
    pair_overlap,
    recompute_sample_stats,
    summarise_by,
)

SUMMARY_KEYS = (
    "dataset",
    "samples",
    "sample_checks",
    "pair_checks",
    "not_assessed",
    "open_items",
    "approval",
)


def _number(value: float | None, digits: int = 3) -> str:
    """A value rounded for display; "n/a" for None or NaN (NaN is the only value != itself)."""
    return "n/a" if value is None or value != value else f"{value:.{digits}f}"


def stats_text(report: Path, min_dp: int) -> str:
    """Per sample: missingness, H_O and F_HOM at the report's depth mask -> at `min_dp`."""
    lines = [f"sample\tgroup\tmissingness (T1 -> DP>={min_dp})\tH_O\tF_HOM"]
    for s in recompute_sample_stats(report, min_dp):
        lines.append(
            f"{s.sample}\t{s.group}\t{_number(s.missingness_report)} -> "
            f"{_number(s.missingness_new)}\t{_number(s.obs_het_report)} -> "
            f"{_number(s.obs_het_new)}\t{_number(s.f_hom_report)} -> {_number(s.f_hom_new)}"
        )
    return "\n".join(lines)


def overlap_text(report: Path, sample_a: str, sample_b: str) -> str:
    """The shared sites behind a pair's KING-robust kinship, and the value recomputed."""
    o = pair_overlap(report, sample_a, sample_b)
    return (
        f"{o.sample_a} - {o.sample_b}: shared sites {o.shared_sites}; heterozygous calls "
        f"{o.het_a} / {o.het_b}; double heterozygotes {o.double_het}; opposite homozygotes "
        f"{o.opposite_hom}; KING-robust recomputed {_number(o.king, 4)} ({o.king_note}), "
        f"in the report {_number(o.king_report, 4)}"
    )


def summary_text(report: Path, column: str) -> str:
    """Mean missingness and depth per value of a sample-sheet column, and per replicate copy."""
    result = summarise_by(report, column)
    lines = [f"{result.column}\tsamples\tmean missingness\tmean depth"]
    for g in result.groups:
        lines.append(
            f"{g.value}\t{g.samples}\t{_number(g.mean_missingness)}\t{_number(g.mean_depth, 1)}"
        )
    for individual, copies in result.replicate_copies.items():
        cells = "; ".join(
            f"{c.sample} missingness {_number(c.missingness)}, depth {_number(c.mean_depth, 1)}"
            for c in copies
        )
        lines.append(f"replicates of {individual}: {cells}")
    return "\n".join(lines)


def provenance_text(report: Path) -> str:
    """One line per provenance check: ok, FAIL or note, with the item and the detail."""
    lines = []
    for c in check_provenance(report):
        label = "note" if c.ok is None else "ok  " if c.ok else "FAIL"
        lines.append(f"{label}\t{c.item}\t{c.detail}")
    return "\n".join(lines)


def report_summary_text(report: Path) -> str:
    """A report at a glance, from the summary file `sciagent qc` writes next to it (ticket 27):
    the number of samples, the flags per check with the samples or pairs flagged, the checks
    not assessed, the open items (with their labels), the approval status and the provenance
    record's path. The orientation step before the check tools."""
    folder = open_report(report)  # stops with a clear message without a provenance record
    path = summary_file(folder.report)
    if not path.is_file():
        raise QcInputError(
            f"no summary file next to {folder.report.name} (expected {path.name}); the report "
            "was written before ticket 27: rerun `sciagent qc` to get one"
        )
    rerun = "rerun `sciagent qc` to write a new one"
    try:
        s = json.loads(path.read_text(encoding="utf-8"))
    except json.JSONDecodeError as error:
        raise QcInputError(
            f"summary file {path.name} is not valid JSON ({error}); {rerun}"
        ) from None
    missing = [key for key in SUMMARY_KEYS if key not in s]
    if missing:
        raise QcInputError(
            f"summary file {path.name} lacks {', '.join(missing)} (damaged, or from an older "
            f"version); {rerun}"
        )
    out = [f"dataset: {s['dataset']}", f"samples: {s['samples']}", "sample-check flags:"]
    out += [
        f"  {check}: {e['flags']} ({', '.join(e['samples'])})"
        for check, e in s["sample_checks"].items()
    ] or ["  none"]
    out.append("pair-check flags:")
    out += [
        f"  {check}: {e['flags']} ("
        + "; ".join(
            f"{p['a']}-{p['b']} {p['kind']}" if p["b"] else f"{p['a']} {p['kind']}"
            for p in e["pairs"]
        )
        + ")"
        for check, e in s["pair_checks"].items()
    ] or ["  none"]
    out.append("not assessed (no flags here means not checked, not a pass):")
    out += [f"  {item}" for item in s["not_assessed"]] or ["  none"]
    out.append("open items (section 8 lines that mention ASSUMPTION or PARAMETER):")
    out += [
        f"  [{item['label']}] {item['text'].removeprefix('- ')}" for item in s["open_items"]
    ] or ["  none"]
    out.append(f"approval: {s['approval']}")
    # The record the tools actually opened, not a name read from the summary file.
    record = folder.report.with_name(folder.report.stem + ".provenance.json")
    out.append(f"provenance: {record.resolve()}")
    return "\n".join(out)
