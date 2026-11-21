"""Write the Markdown QC report (spec: Report, DECISION G-Q16).

This module only formats results; it does no calculations of its own.
"""

from dataclasses import dataclass
from pathlib import Path

from sciagent.samplesheet import SheetValidation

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
    sheet_check: SheetValidation


def _cell(text: object) -> str:
    """Make a value safe inside a Markdown table cell: a '|' would start a new column."""
    return str(text).replace("|", "\\|")


def _summary(r: ReportInputs) -> list[str]:
    return [
        f"Dataset `{r.dataset}`: {len(r.sample_missingness)} samples, "
        f"{r.n_sites} sites in the input VCF.",
        "",
        "**This report is incomplete.** This version validates the sample sheet and "
        "computes per-sample missingness; the sections below say which checks are not yet "
        "implemented.",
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
    check = r.sheet_check
    lines = ["The required columns are present.", ""]
    if check.findings:
        lines += [
            f"**{len(check.findings)} problem{'' if len(check.findings) == 1 else 's'} found.** "
            "Each needs the director's review; "
            "no sample has been removed.",
            "",
            "| Problem | Where |",
            "|---|---|",
        ]
        lines += [f"| {_cell(f.problem)} | {_cell(f.detail)} |" for f in check.findings]
    else:
        lines.append("No problems found in the sample sheet.")
    lines += ["", "**Declared replicates** (samples sharing an individual_id):", ""]
    if check.replicates:
        lines += [f"- {ind}: {', '.join(names)}" for ind, names in check.replicates.items()]
    else:
        lines.append("- none")
    lines += [
        "",
        "**Individuals per sampling group** (samples in both the sheet and the VCF; "
        "replicates count once):",
        "",
        "| Sampling group | Individuals | HWE and heterozygosity checks |",
        "|---|---|---|",
    ]
    for group, n in check.individuals_per_group.items():
        status = (
            "too small to assess"
            if group in check.too_small_groups
            else "large enough (checks not yet run)"
        )
        lines.append(f"| {_cell(group)} | {n} | {status} |")
    if check.sex_normalised:
        n = sum(check.sex_normalised.values())
        changes = ", ".join(f"{_cell(k)} ({v})" for k, v in check.sex_normalised.items())
        lines += [
            "",
            f"Note: {n} sex value{'' if n == 1 else 's'} {'was' if n == 1 else 'were'} "
            f"normalised to M, F or unknown: {changes}. Not an error, but the source data "
            "uses inconsistent spellings.",
        ]
    for label, counts in (("Sex", check.sex_counts), ("Batch", check.batch_counts)):
        if counts:
            summary = ", ".join(f"{_cell(k)}: {v}" for k, v in counts.items())
            lines += [
                "",
                f"{label} (samples in the VCF): {summary} "
                "(validated only; not tested genetically).",
            ]
    return lines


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
        "- DECISION (director, 2026-11-21): sampling-group size (T12) counts "
        "individuals, so declared replicates count once.",
        "- Thresholds loaded from the config (most not yet used in this version); their labels "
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
