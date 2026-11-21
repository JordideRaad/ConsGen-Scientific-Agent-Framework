"""Write the Markdown QC report (spec: Report, DECISION G-Q16).

This module only formats results; it does no calculations of its own.
"""

from dataclasses import dataclass
from pathlib import Path

NOT_YET = "_Not yet implemented in this version. Nothing has been checked here._"


@dataclass
class ReportInputs:
    """Everything the report shows. Filled in by the QC run."""

    dataset: str
    vcf: Path
    sample_sheet: Path
    config: Path
    n_sites: int
    sample_missingness: dict[str, float]
    thresholds: dict[str, float | int]
    checks_not_run: list[str]


def _cell(text: object) -> str:
    """Make a value safe inside a Markdown table cell: a '|' would start a new column."""
    return str(text).replace("|", "\\|")


def _summary(r: ReportInputs) -> list[str]:
    return [
        f"Dataset `{r.dataset}`: {len(r.sample_missingness)} samples, "
        f"{r.n_sites} sites in the input VCF.",
        "",
        "**This report is incomplete.** This version computes per-sample missingness only; "
        "the sections below say which checks are not yet implemented.",
    ]


def _inputs(r: ReportInputs) -> list[str]:
    return [
        f"- VCF: `{r.vcf}`",
        f"- Sample sheet: `{r.sample_sheet}`",
        f"- Config: `{r.config}`",
        "",
        "Checksums, software versions and the git commit are in the `.provenance.json` file "
        "with the same name as this report.",
    ]


def _sample_sheet(r: ReportInputs) -> list[str]:
    return ["The required columns are present.", "", NOT_YET]


def _variant_qc(r: ReportInputs) -> list[str]:
    return [f"No variant filters were applied: all {r.n_sites} input sites are used.", "", NOT_YET]


def _sample_flags(r: ReportInputs) -> list[str]:
    lines = [
        "Missingness: the share of input sites where the sample's genotype is missing.",
        "",
        "| Sample | Missingness |",
        "|---|---|",
    ]
    lines += [f"| {_cell(name)} | {share:.3f} |" for name, share in r.sample_missingness.items()]
    lines += ["", "Missingness flags (threshold T7), depth and heterozygosity: " + NOT_YET]
    return lines


def _relatedness(r: ReportInputs) -> list[str]:
    return [NOT_YET]


def _choices(r: ReportInputs) -> list[str]:
    lines = [
        "- STANDARD: sample missingness is the share of sites with a missing genotype, as in "
        "PLINK 2 `--missing`.",
        "- DECISION (director, 2026-11-21): half-call genotypes (one allele missing) are "
        "refused, as PLINK 2 does by default (`--vcf-half-call error`).",
        "- Thresholds loaded from the config (not yet used in this version); their labels "
        "are in the spec's threshold table:",
        "",
        "| Threshold | Value |",
        "|---|---|",
    ]
    lines += [f"| `{name}` | {value} |" for name, value in r.thresholds.items()]
    return lines


def _limitations(r: ReportInputs) -> list[str]:
    return [
        "- DECISION (director, 2026-11-21): missingness is computed on all input sites, "
        "before the depth mask and before keeping only biallelic SNPs (ticket 04 changes this).",
        "- Checks not run in this version: " + "; ".join(r.checks_not_run) + ".",
    ]


def _approval(r: ReportInputs) -> list[str]:
    return [
        "This report prepares information only. It does not remove samples or make any "
        "management decision. The director must review it before any result is used.",
        "",
        "- [ ] Inputs and provenance checked",
        "- [ ] Analytical choices and thresholds accepted",
        "- [ ] Findings reviewed",
        "",
        "Approved by: ____________________",
        "",
        "Date: ____________________",
        "",
        "Comments:",
    ]


SECTIONS = [
    ("1. Summary", _summary),
    ("2. Inputs and provenance", _inputs),
    ("3. Sample-sheet validation", _sample_sheet),
    ("4. Variant QC", _variant_qc),
    ("5. Sample flags", _sample_flags),
    ("6. Relatedness", _relatedness),
    ("7. Analytical choices", _choices),
    ("8. Limitations", _limitations),
    ("9. Needs director approval", _approval),
]


def write_report(r: ReportInputs, path: Path) -> Path:
    """Write the report to `path` and return the path."""
    lines = [f"# QC report: {r.dataset}", ""]
    for heading, build in SECTIONS:
        lines += [f"## {heading}", "", *build(r), ""]
    path.write_text("\n".join(lines), encoding="utf-8")
    return path
