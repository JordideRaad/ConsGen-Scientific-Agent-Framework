"""Write the Markdown QC report (spec: Report, DECISION G-Q16).

This module only formats results; it does no calculations of its own.
"""

import json
import math
from dataclasses import dataclass, field
from pathlib import Path

from sciagent.chromosomes import ChromosomeSelection
from sciagent.dataset import DatasetInfo
from sciagent.guards import too_few_sites
from sciagent.pairchecks import PairChecksResult, degree_bounds
from sciagent.pca import PcaResult, largest_cluster_share, related_clusters
from sciagent.samplechecks import (
    HETEROZYGOSITY_CHECK,
    SampleChecksResult,
    SampleRow,
    less_heterozygous,
    same_group,
)
from sciagent.samplesheet import SampleRecord, SheetValidation
from sciagent.textfiles import write_text_lf
from sciagent.variantqc import VariantQcResult
from sciagent.vcf import PLINK_CONTIG_PREFIX, plink_contig_name

NOT_YET = "_Not yet implemented in this version. Nothing has been checked here._"


@dataclass
class ReportInputs:
    """Everything the report shows. Filled in by the QC run."""

    dataset: str
    vcf: Path
    sample_sheet: Path
    config: Path
    n_sites: int
    chromosome_selection: ChromosomeSelection
    sample_missingness: dict[str, float]
    thresholds: dict[str, float | int]
    checks_not_run: list[str]
    sheet_check: SheetValidation
    variant_qc: VariantQcResult
    sample_checks: SampleChecksResult
    pair_checks: PairChecksResult
    pca: PcaResult | None = None
    sheet_rows: dict[str, SampleRecord] = field(default_factory=dict)  # batch, individual
    # Contig names made only of digits, prefixed in PLINK 2's working files (ticket 30).
    plink_prefixed: list[str] = field(default_factory=list)
    dataset_file: DatasetInfo | None = None  # the dataset file's limitations (ticket 30)
    # True when no two retained sites share a contig (one SNP per RAD locus; ticket 30).
    one_site_per_contig: bool = False


MAX_LISTED_CHROMOSOMES = 10  # names shown for the include row (DECISION, director, 2026-11-23)


def _code(text: object) -> str:
    """Show a name (for example a chromosome) as inline code in a table cell. A name that
    contains a backtick gets a double-backtick fence, so it cannot break the table."""
    text = _cell(text)
    return f"`` {text} ``" if "`" in text else f"`{text}`"


def _cell(text: object) -> str:
    """Make a value safe inside a Markdown table cell: a '|' would start a new column."""
    return str(text).replace("|", "\\|")


def _summary(r: ReportInputs) -> list[str]:
    return (
        [
            f"Dataset `{r.dataset}`: {len(r.sample_missingness)} samples, "
            f"{r.n_sites} sites in the input VCF"
            + (
                f"; {r.chromosome_selection.n_selected} after chromosome selection."
                if r.chromosome_selection.applied
                else "."
            ),
            "",
            "This version validates the sample sheet, runs variant QC, the sample checks "
            "(missingness, depth, F_HOM), a PCA and the pair checks (KING kinship, concordance). "
            + (
                "Checks not run: " + "; ".join(r.checks_not_run) + "."
                if r.checks_not_run
                else ""
                if too_few_sites(r.variant_qc.n_retained, r.thresholds)
                else "All checks in the spec ran."
            ),
            "",
            f"Flags: {len(r.sample_checks.flags)} in the sample checks (section 5), "
            f"{len(r.pair_checks.flags)} in the pair checks (section 7).",
        ]
        + [line for d in _undeclared_duplicates(r) for line in ("", d)]
        + _too_few_sites_line(r)
    )


def _too_few_sites_line(r: ReportInputs) -> list[str]:
    """A summary line when variant QC left fewer sites than T13 (ticket 14)."""
    n, minimum = r.variant_qc.n_retained, r.thresholds["min_retained_sites"]
    if too_few_sites(n, r.thresholds) is None:
        return []
    sites = "site" if n == 1 else "sites"
    return [
        "",
        f"**Sample checks and pair checks not assessed: {n} {sites} retained, fewer than T13 "
        f"min_retained_sites = {minimum}** (PARAMETER, DECISION, director, 2026-11-22). No "
        "sample or pair flags are raised from so few sites.",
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


def _undeclared_duplicates(r: ReportInputs) -> list[str]:
    """Duplicate-level pairs the sheet does not declare as replicates (DECISION, director,
    2026-11-24, Q1): reported, never corrected automatically (CLAUDE.md rule 4)."""
    # Only pairs flagged as duplicates (KING and T19; DECISION, director, 2026-11-28,
    # ticket 30): a duplicate-level pair below T19 is probably close relatives.
    pairs = [p for p in r.pair_checks.pairs if "duplicate" in p.flags]
    if not pairs:
        return []
    n = len(pairs)
    names = "; ".join(f"{_code(p.sample_a)} and {_code(p.sample_b)}" for p in pairs)
    return [
        f"**{n} undeclared pair{'' if n == 1 else 's'} {'is' if n == 1 else 'are'} flagged as "
        f"{'a duplicate' if n == 1 else 'duplicates'}** (KING at duplicate level and "
        f"concordance >= T19; {names}): downstream statistics count them as separate "
        "individuals (allele frequencies, heterozygote excess, F_HOM's median and spread, T11's "
        "medians and the PCA). If they are the same individual, fix the sample sheet and rerun; "
        "nothing is changed automatically."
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
        lines.append("No problems found in the sample sheet itself.")
    if duplicates := _undeclared_duplicates(r):
        lines += [""] + duplicates
    if check.expected_groups is None:
        lines += ["", "Expected sampling groups: not checked (no list in the QC config)."]
    else:
        lines += [
            "",
            "Expected sampling groups: " + ", ".join(_cell(g) for g in check.expected_groups) + ".",
        ]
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
            else "large enough (see sections 4 and 5 for the individuals actually tested)"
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


def _chromosome_selection(r: ReportInputs) -> list[str]:
    """The chromosome selection (ticket 16): the lists from the QC config and the sites each
    entry removed, before variant QC."""
    s = r.chromosome_selection
    if not s.applied:
        return ["Chromosome selection: none (every chromosome is kept).", ""]
    listed = "; ".join(
        f"{key} " + ", ".join(_code(e) for e in entries)
        for key, entries in (("include", s.include), ("exclude", s.exclude))
        if entries
    )
    lines = [
        f"Chromosome selection (DECISION per dataset, QC config [chromosomes]): {listed}. "
        "Applied before variant QC; each site is counted under the first entry that removes it.",
        "",
        "| Entry | Rule | Chromosomes | Sites removed |",
        "|---|---|---|---|",
    ]
    for row in s.rows:
        entry = row.entry if row.rule == "include" else _code(row.entry)
        lines.append(f"| {entry} | {row.rule} | {row.chromosomes} | {row.removed} |")
    for row in s.rows:
        if row.rule == "include" and row.names:
            # DECISION (director, 2026-11-23): one row, then up to 10 names and "and K more".
            shown = ", ".join(_code(n) for n in row.names[:MAX_LISTED_CHROMOSOMES])
            more = len(row.names) - MAX_LISTED_CHROMOSOMES
            lines += [
                "",
                f"Not in the include list: {shown}" + (f" and {more} more." if more > 0 else "."),
            ]
        if row.removed == 0 and row.rule != "include":
            lines += [
                "",
                f"{_code(row.entry)} removed no sites: its chromosomes were already removed "
                "by an earlier entry (it still matches chromosomes in the VCF).",
            ]
    lines += ["", f"{s.n_selected} of {s.n_input} sites go on to variant QC.", ""]
    return lines


def _plink_contig_names(r: ReportInputs) -> list[str]:
    """The prefix given to numeric contig names in PLINK 2's working files (ticket 30), when
    it was used."""
    names = r.plink_prefixed
    if not names:
        return []
    count = (
        "1 contig name made only of digits was"
        if len(names) == 1
        else f"{len(names)} contig names made only of digits were"
    )
    return [
        "Contig names in PLINK 2's working files (DECISION, director, 2026-11-28, ticket 30): "
        f"{count} given the prefix `{PLINK_CONTIG_PREFIX}` (for example {_code(names[0])} -> "
        f"{_code(plink_contig_name(names[0]))}), so that PLINK 2 does not read them as human "
        "chromosomes. The input VCF, the filtered VCF and this report keep the original names; "
        "PLINK 2's own tables in the work folder use the prefixed names.",
        "",
    ]


# Below this, the heterozygote-excess test is said to have low power (DECISION, director,
# 2026-11-24, Q10e; that 10 is where power becomes low is an ASSUMPTION).
LOW_POWER_INDIVIDUALS = 10


def _hwe_size(r: ReportInputs, group: str) -> int:
    """Individuals of a group in the heterozygote-excess test (its site-statistic samples)."""
    rows = r.sheet_rows
    return sum(
        1 for s in r.variant_qc.site_stat_samples if s in rows and rows[s].sampling_group == group
    )


def _low_power_note(r: ReportInputs) -> str:
    small = [g for g in r.variant_qc.hwe_groups if _hwe_size(r, g) < LOW_POWER_INDIVIDUALS]
    if not small:
        return ""
    return (
        f" The test has low power below {LOW_POWER_INDIVIDUALS} individuals, so a site with "
        "excess heterozygotes is unlikely to be detected in: "
        + ", ".join(_cell(g) for g in small)
        + "."
    )


def _variant_qc(r: ReportInputs) -> list[str]:
    v = r.variant_qc
    lines = (
        _chromosome_selection(r)
        + _plink_contig_names(r)
        + [
            "Filters in the order applied; each removed site is counted under the first filter "
            "it fails. Genotypes with depth below T1 (or without depth) were set to missing first.",
            "",
            "| Step | Threshold | Sites removed | Sites remaining |",
            "|---|---|---|---|",
            f"| {'after chromosome selection' if r.chromosome_selection.applied else 'input VCF'}"
            f" | | | {v.n_input} |",
        ]
    )
    remaining = v.n_input
    for step in v.steps:
        remaining -= step.removed
        lines.append(f"| {step.name} | {_cell(step.threshold)} | {step.removed} | {remaining} |")
    lines += [
        "",
        f"**{v.n_retained} of {v.n_input} sites retained.** The filtered variant set "
        f"(`{v.filtered_vcf.name}`) keeps every sample.",
        "",
        f"Site statistics used {len(v.site_stat_samples)} samples (one per individual). "
        "Heterozygote excess was tested in: "
        + (
            ", ".join(f"{_cell(g)} ({_hwe_size(r, g)} individuals)" for g in v.hwe_groups)
            if v.hwe_groups
            else "no group (all too small)"
        )
        + "."
        + _low_power_note(r),
    ]
    lines += [
        "",
        "Sample missingness after the depth mask, over all biallelic SNPs (used for T6):",
        "",
        "| Sample | Missingness |",
        "|---|---|",
    ]
    lines += [f"| {_cell(name)} | {share:.3f} |" for name, share in v.sample_missingness.items()]
    if v.not_pass_counts:
        counts = ", ".join(f"{_cell(k)}: {n}" for k, n in v.not_pass_counts.items())
        lines += [
            "",
            f"Sites the variant caller marked in the FILTER column: {counts}. Reported only; "
            "they were not removed for this (DECISION, director, 2026-11-21).",
        ]
    if v.left_out_of_site_statistics:
        lines += [
            "",
            "Samples left out of the site statistics (every sample is still checked by the "
            "sample and pair checks):",
            "",
            "| Sample | Reason |",
            "|---|---|",
        ]
        lines += [
            f"| {_cell(s)} | {_cell(why)} |" for s, why in v.left_out_of_site_statistics.items()
        ]
    return lines


def _number(value: float | None, digits: int = 3) -> str:
    """A table value: rounded, or a dash when there is none."""
    if value is None or math.isnan(value):
        return "-"
    return f"{value:.{digits}f}"


def _sample_flags(r: ReportInputs) -> list[str]:
    s = r.sample_checks
    by_sample = {row.sample: row for row in s.rows}
    t16 = r.thresholds["het_flag_min_depth"]
    lines = [
        "Sample checks on the retained sites (after variant QC). No sample has been removed.",
        "",
    ]
    if s.flags:
        lines += [
            f"**{len(s.flags)} flag{'' if len(s.flags) == 1 else 's'}.** Each needs the "
            "director's review.",
            "",
            f"| Sample | Check | Value | Threshold | F_HOM at DP >= {t16} | Mean depth | "
            "Missingness | Evidence |",
            "|---|---|---|---|---|---|---|---|",
        ]
        for f in s.flags:
            row = by_sample[f.sample]
            strict = "-"
            if f.check == HETEROZYGOSITY_CHECK:
                no_call = row.het_f_strict is None or not math.isfinite(row.het_f_strict)
                strict = f"no call left at DP >= {t16}" if no_call else _number(row.het_f_strict)
            lines.append(
                f"| {_cell(f.sample)} | {f.check} | {_number(f.value)} | {_cell(f.threshold)} | "
                f"{strict} | {_number(row.mean_depth, 1)} | {_number(row.missingness)} | "
                f"{_cell(f.evidence)} |"
            )
        if any(f.check == HETEROZYGOSITY_CHECK for f in s.flags):
            lines += [
                "",
                f"F_HOM at DP >= {t16} (T16, PARAMETER) is the same F_HOM with genotypes below "
                "that depth set to missing. No automatic label (technical or biological): an "
                "F_HOM that barely changes is not a depth artefact; one that moves was carried "
                "by shallow calls. Nothing here suggests removing a sample.",
            ]
    elif site_status := too_few_sites(r.variant_qc.n_retained, r.thresholds):
        lines.append(f"Not assessed: {site_status}.")  # no flags because nothing was checked
    else:
        lines.append("No sample was flagged by the sample checks.")
    kinship_flags = [f for f in r.pair_checks.flags if not f.sample_b]
    if kinship_flags:
        lines += [
            "",
            f"The pair checks raise {len(kinship_flags)} sample-level flag"
            f"{'' if len(kinship_flags) == 1 else 's'} (extreme kinship pattern): see section 7.",
        ]
    flagged = {f.sample for f in s.flags}
    lines += [
        "",
        "Per sample: missingness and mean depth on the retained sites; F_HOM is the excess "
        "homozygosity relative to the sample's own sampling group (PLINK 2 --het, method of "
        "moments; see the glossary), computed against the allele frequencies of the sample's own "
        "sampling group: negative means more heterozygous than expected, positive less. It is a "
        "QC measure, not an estimate of inbreeding. Without the small-sample correction, the "
        "F_HOM of the samples that define the group's allele frequencies is lowered by roughly "
        "1/(2n) for n individuals (about 0.02 for 25). Replicates and samples left out of site "
        "statistics do not contribute to those frequencies, so their F_HOM is not lowered in the "
        "same way and can sit slightly higher.",
        "",
        "| Sample | Sampling group | Missingness | Mean depth | F_HOM | Heterozygosity check "
        "| Flagged |",
        "|---|---|---|---|---|---|---|",
    ]
    for row in s.rows:
        lines.append(
            f"| {_cell(row.sample)} | {_cell(row.group) or '-'} | {_number(row.missingness)} | "
            f"{_number(row.mean_depth, 1)} | {_number(row.het_f)} | {row.het_status} | "
            f"{'yes' if row.sample in flagged else ''} |"
        )
    if s.groups_no_spread:
        lines += [
            "",
            "No spread in F_HOM (scaled MAD 0), so no outlier can be defined; NOT assessed: "
            + ", ".join(_cell(g) for g in s.groups_no_spread)
            + ".",
        ]
    if s.groups_too_small:
        lines += [
            "",
            "Too small to assess for heterozygosity (fewer than T12 individuals used "
            "for site statistics): " + ", ".join(_cell(g) for g in s.groups_too_small) + ".",
        ]
    lines += [""]
    if s.figures:
        lines += [
            "Figures: a ring and a name mark samples flagged for heterozygosity (first "
            "figure) or missingness (second figure).",
            "",
        ]
    lines += [f"![{figure.stem}]({figure.name})" for figure in s.figures]
    if not too_few_sites(r.variant_qc.n_retained, r.thresholds):
        lines += _group_ranges(r) + _batches(r)
    if any(f.check == HETEROZYGOSITY_CHECK for f in s.flags):
        lines += [""] + HETEROZYGOSITY_CAUSES
    return lines


# Candidate explanations of a heterozygosity flag, with the report columns that help tell
# them apart (ticket 19; DECISION, director, 2026-11-24, to list them; the causes themselves
# are ASSUMPTIONS, not a diagnosis).
HETEROZYGOSITY_CAUSES = [
    "**Possible causes of a heterozygosity flag (ASSUMPTION: candidate explanations, not a "
    "diagnosis).** F_HOM is a QC measure relative to the sample's own sampling group: it is "
    "not F_PED and not an inbreeding estimate.",
    "",
    "- Less heterozygous than its sampling group (high F_HOM):",
    "  - inbreeding (offspring of related parents);",
    "  - low depth or allelic dropout, so heterozygotes are called homozygous (check mean "
    "depth and missingness);",
    "  - degraded DNA (check missingness);",
    "  - a founder from a less diverse source population;",
    "  - in a ZW or XY species, the sex chromosomes, when they were not excluded (check sex "
    "and the chromosome selection in section 4).",
    "- More heterozygous than its sampling group (low F_HOM):",
    "  - contamination: a mixture of two samples' DNA;",
    "  - a hybrid or admixed individual (parents from different source populations);",
    "  - paralogs left after filtering;",
    "  - a batch or library with higher depth (check mean depth and batch).",
]


def _unestimated(r: ReportInputs, rows: dict[str, SampleRow]) -> list[str]:
    """The pairs without a KING-robust value, counted by their own cause: -inf (a sample in
    the pair has no heterozygous call at the sites they share: KING-robust's denominator is
    0) or no value (NaN: no shared called site)."""
    pairs = [p for p in r.pair_checks.pairs if not math.isfinite(p.kinship)]
    if not pairs:
        return []
    minus_inf = sum(1 for p in pairs if p.kinship == -math.inf)
    no_value = len(pairs) - minus_inf
    no_het = sorted(s for s, row in rows.items() if row.obs_het == 0)
    lines = [
        f"{len(pairs)} pairs could not be estimated (degree 'not assessed'): {minus_inf} with "
        "KING-robust -inf (a sample in the pair has no heterozygous call at the sites they "
        f"share, so the denominator is 0) and {no_value} without a value (no shared called "
        "site)."
    ]
    if no_het:
        lines += [
            "",
            "Samples without any heterozygous call: " + ", ".join(_code(s) for s in no_het) + ".",
        ]
    return lines + [""]


def most_negative_pairs(
    pairs: list, rows: dict[str, SampleRow], individual: dict[str, str] | None = None
) -> list:
    """The MOST_NEGATIVE_PAIRS pairs with the lowest KING-robust kinship, most negative
    first: only pairs with a finite, negative kinship and a sample-check row for both. With
    `individual` (sample -> individual_id), each pair of individuals appears once, through its
    most negative pair of samples (DECISION, director, 2026-11-24, Q10a)."""
    negative = sorted(
        (
            p
            for p in pairs
            if math.isfinite(p.kinship)
            and p.degree != "not assessed"  # below T17: not assessed (2026-11-24)
            and p.kinship < 0
            and p.sample_a in rows
            and p.sample_b in rows
        ),
        key=lambda p: p.kinship,
    )
    seen, chosen = set(), []
    for p in negative:
        key = frozenset(((individual or {}).get(s) or s) for s in (p.sample_a, p.sample_b))
        if key not in seen:
            seen.add(key)
            chosen.append(p)
    return chosen[:MOST_NEGATIVE_PAIRS]


def _negative_kinship(r: ReportInputs) -> list[str]:
    """Why KING-robust can be strongly negative, and the 10 most negative pairs (ticket 19)."""
    rows = {row.sample: row for row in r.sample_checks.rows}
    individual = {s: rec.individual_id for s, rec in r.sheet_rows.items()}
    pairs = most_negative_pairs(r.pair_checks.pairs, rows, individual)
    lines = [
        "**Negative kinship.** KING-robust is not a probability and is not bounded at 0. "
        'PLINK 2 uses the between-family estimator for all pairs (PLINK 2 documentation: "the '
        'between-family estimator is used for all pairs"), Manichaikul et al. 2010, Eq. 11: '
        "(N_Aa,Aa - 2 N_AA,aa) / (2 N_Aa(i)) + 1/2 - (N_Aa(i) + N_Aa(j)) / (4 N_Aa(i)), where "
        "N_Aa,Aa counts the sites where both samples are heterozygous, N_AA,aa the sites where "
        "they are opposite homozygotes, and N_Aa(i) the heterozygous calls of the less "
        "heterozygous sample i, all over the sites both samples share. It assumes both samples "
        "come from one homogeneous population. Two things make it strongly negative: many "
        "opposite homozygotes, when the samples come from differentiated groups (Manichaikul "
        'et al. 2010: "an extreme negative value indicates the pair of individuals is drawn '
        'from two distinct populations"); and a sample with few heterozygous calls, which '
        "makes the denominator small (inbreeding, low depth or allelic dropout, or sex "
        "chromosomes in a ZW or XY species). A third, smaller cause lowers every value: genotype "
        "error (miscalled heterozygotes). A negative value "
        'does not mean "less than unrelated". The degree bins assume an outbred population, so '
        "in an inbred one they are approximate (first-degree values above 0.25 are possible).",
        "",
        *_unestimated(r, rows),
    ]
    if not pairs:
        lines.append("No pair has a negative KING-robust kinship.")
    else:
        across = sum(1 for p in pairs if same_group(rows[p.sample_a], rows[p.sample_b]) == "no")
        lines += [
            f"The {len(pairs)} most negative pairs, with the less heterozygous sample and its "
            "sample checks from section 5. Nothing here is a flag. The less heterozygous sample "
            "is the one with the lower observed heterozygosity H_O (glossary) over all retained "
            "sites; KING's i counts heterozygous calls over the pair's shared sites, so the two "
            "can differ when missingness differs (ASSUMPTION: a close enough guide).",
            "",
            f"{across} of the {len(pairs)} most negative pairs are across sampling groups.",
            "",
            "| Sample A | Sample B | KING-robust | Same sampling group | Less heterozygous sample "
            "| H_O | F_HOM | Missingness | Mean depth |",
            "|---|---|---|---|---|---|---|---|---|",
        ]
        for p in pairs:
            a, b = rows[p.sample_a], rows[p.sample_b]
            low = less_heterozygous(a, b)
            if low is None:
                cells = "n/a | n/a | n/a | n/a | n/a"
            else:
                cells = (
                    f"{_code(low.sample)} | {_number(low.obs_het)} | {_number(low.het_f)} | "
                    f"{_number(low.missingness)} | {_number(low.mean_depth, 1)}"
                )
            lines.append(
                f"| {_code(p.sample_a)} | {_code(p.sample_b)} | {p.kinship:.3f} | "
                f"{same_group(a, b)} | {cells} |"
            )
    figure = r.pair_checks.heterozygosity_figure
    if figure:
        lines += [
            "",
            "Figure: every pair, its KING-robust kinship against the lower H_O of its two "
            "samples; colour = within or across sampling groups (grey: a sample without a "
            "sampling group).",
            "",
            f"![{figure.stem}]({figure.name})",
        ]
    return lines


MOST_NEGATIVE_PAIRS = 10  # a display choice, not a threshold (DECISION, director, 2026-11-24)


def _group_ranges(r: ReportInputs) -> list[str]:
    """Each assessed group's heterozygosity range (median +/- T8 x scaled MAD)."""
    ranges = r.sample_checks.group_ranges
    if not ranges:
        return []
    return [""] + [
        f"Heterozygosity range of group {_cell(g)}: {low:.3f} to {high:.3f} (median F_HOM "
        "+/- T8 x scaled MAD; a sample outside it is flagged)."
        for g, (low, high) in ranges.items()
    ]


def _batches(r: ReportInputs) -> list[str]:
    """Missingness and mean depth per batch (DECISION, director, 2026-11-24, Q10d)."""
    rows = r.sheet_rows
    by_batch: dict[str, list[SampleRow]] = {}
    for row in r.sample_checks.rows:
        record = rows.get(row.sample)
        if record and record.batch:
            by_batch.setdefault(record.batch, []).append(row)
    if not by_batch:
        return []

    def mean(values: list[float]) -> float:
        finite = [v for v in values if math.isfinite(v)]
        return sum(finite) / len(finite) if finite else math.nan

    lines = [
        "",
        "Missingness and mean depth per batch (means over the samples of each batch):",
        "",
        "| Batch | Samples | Mean missingness | Mean depth |",
        "|---|---|---|---|",
    ]
    for batch, members in sorted(by_batch.items()):
        lines.append(
            f"| {_cell(batch)} | {len(members)} | "
            f"{_number(mean([m.missingness for m in members]))} | "
            f"{_number(mean([m.mean_depth for m in members]), 1)} |"
        )
    return lines


def _relatedness(r: ReportInputs) -> list[str]:
    p = r.pair_checks
    if p.status != "assessed":
        return [f"Not assessed: {p.status}."]
    lines = [
        "KING-robust kinship (PLINK 2) for every pair of samples on the retained sites, in "
        "degree bins (T9). Concordance is computed for declared replicates and "
        "duplicate-level pairs.",
        "",
        "| Degree | Kinship range | Pairs |",
        "|---|---|---|",
    ]
    lines += [
        f"| {degree} | {degree_bounds(degree, r.thresholds)} | {n} |"
        for degree, n in p.degree_counts.items()
    ]
    t17 = r.thresholds["min_shared_sites"]
    below = [x for x in p.pairs if x.shared_sites < t17 and math.isfinite(x.kinship)]
    if below:
        n = len(below)
        lines += [
            "",
            f"{n} pair{'' if n == 1 else 's'} rest{'s' if n == 1 else ''} on fewer than T17 = "
            f"{t17} shared sites: {'its' if n == 1 else 'their'} kinship is not assessed (degree "
            "'not assessed'), not used for the extreme kinship pattern and not in the tables "
            "below. Pairs below T17, by name, so that none disappears (a kinship at duplicate "
            "level here is flagged 'needs review'; on few sites, first- and second-degree values "
            "arise by chance and are not flagged):",
            "",
            "| Sample | Sample | Kinship | Shared sites |",
            "|---|---|---|---|",
        ]
        lines += [
            f"| {_code(x.sample_a)} | {_code(x.sample_b)} | {_number(x.kinship)} | "
            f"{x.shared_sites} |"
            for x in below[:50]
        ]
        if n > 50:
            lines.append(f"| ... and {n - 50} more | | | |")
    lines.append("")
    if p.flags:
        lines += [
            f"**{len(p.flags)} flag{'' if len(p.flags) == 1 else 's'}.** Findings mean an "
            "error is likely; 'needs review' means it may have another explanation.",
            "",
            "| Sample(s) | Check | Kind | Value | Threshold | Shared sites | Evidence |",
            "|---|---|---|---|---|---|---|",
        ]
        shared = {frozenset((x.sample_a, x.sample_b)): x.shared_sites for x in p.pairs}
        for f in p.flags:
            who = f"{_cell(f.sample_a)} - {_cell(f.sample_b)}" if f.sample_b else _cell(f.sample_a)
            sites = shared.get(frozenset((f.sample_a, f.sample_b)), "-") if f.sample_b else "-"
            lines.append(
                f"| {who} | {f.check} | {f.kind} | {_number(f.value)} | {_cell(f.threshold)} | "
                f"{sites} | {_cell(f.evidence)} |"
            )
    else:
        lines.append("No pair was flagged.")
    lines += [
        "",
        "First- and second-degree pairs within a sampling group, or with a sample of "
        "unknown group, and third-degree pairs within a sampling group (listed, not flagged):",
        "",
    ]
    if p.listed:
        het = {row.sample: row for row in r.sample_checks.rows}
        lines += [
            "| Sample | Sample | Kinship | Degree | Shared sites | Lower H_O |",
            "|---|---|---|---|---|---|",
        ]
        for x in p.listed:
            a, b = het.get(x.sample_a), het.get(x.sample_b)
            low = less_heterozygous(a, b) if a and b else None
            lines.append(
                f"| {_cell(x.sample_a)} | {_cell(x.sample_b)} | {_number(x.kinship)} | "
                f"{x.degree} | {x.shared_sites} | {_number(low.obs_het) if low else '-'} |"
            )
    else:
        lines.append("- none")
    if p.not_in_a_group:
        lines += [
            "",
            "Samples without a sampling group are not assessed for relatives across groups or "
            "for the extreme kinship pattern: "
            + ", ".join(_cell(s) for s in p.not_in_a_group)
            + ".",
        ]
    if p.kinship_pattern_too_small:
        lines += [
            "",
            "Extreme kinship pattern not assessed (fewer than T12 individuals): "
            + ", ".join(_cell(g) for g in p.kinship_pattern_too_small)
            + ".",
        ]
    if p.kinship_pattern_no_spread:
        lines += [
            "",
            "Extreme kinship pattern not assessed (relative rule, T18: the group's median "
            "kinships have no spread, so no outlier can be defined): "
            + ", ".join(_cell(g) for g in p.kinship_pattern_no_spread)
            + ".",
        ]
    if p.kinship_pattern_too_few_medians:
        lines += [
            "",
            "Extreme kinship pattern not assessed (relative rule, T18: fewer than T12 median "
            "kinships, for example when most pairs rest on fewer than T17 shared sites): "
            + ", ".join(_cell(g) for g in p.kinship_pattern_too_few_medians)
            + ".",
        ]
    lines += _group_spread(p, r.thresholds)
    replicates = [x for x in p.pairs if x.declared_replicates]
    if replicates:
        lines += [
            "",
            "Declared replicates:",
            "",
            "| Sample | Sample | Kinship | Concordance |",
            "|---|---|---|---|",
        ]
        lines += [
            f"| {_cell(x.sample_a)} | {_cell(x.sample_b)} | {_number(x.kinship)} | "
            f"{_number(x.concordance)} |"
            for x in replicates
        ]
    if p.figure:
        lines += [
            "",
            "Figure: each dot is one pair of samples; only its horizontal position (the "
            "kinship) has meaning. The dots are spread vertically at random so they do not "
            "hide each other. Rings and names mark flagged pairs (sample-level flags are in "
            "the table above).",
            "",
            f"![{p.figure.stem}]({p.figure.name})",
        ]
    return lines + [""] + _negative_kinship(r)


def _group_spread(p: PairChecksResult, t: dict) -> list[str]:
    """Section 7: per sampling group, the spread of its median kinships (ticket 26;
    descriptive, no threshold), and the groups too small to describe."""
    groups = sorted(set(p.group_spread) | set(p.kinship_pattern_too_small))
    if not groups:
        return []
    t11 = t["extreme_kinship_median"]
    lines = [
        "",
        "Median kinship within each sampling group (descriptive, no threshold; ticket 26). "
        "Medians, centre (their median) and scaled MAD use the site-statistic samples, "
        "as the relative rule (T18) does; 'Below T11' counts every sample of the group "
        f"whose median kinship is below T11 = {t11:g}, which is what the absolute rule would "
        "flag. A low centre, with many samples below T11, can point to substructure within "
        "the group (two subpopulations under one label: the Wahlund effect); the spread then "
        "tends to be wider too, but less reliably. Groups with fewer than T12 median kinships "
        "get no scaled MAD.",
        "",
        "| Sampling group | Medians | Centre | Scaled MAD | Below T11 |",
        "|---|---|---|---|---|",
    ]
    for g in groups:
        s = p.group_spread.get(g)
        if s is None:
            lines.append(f"| {_cell(g)} | - | - | - | not assessed (fewer than T12 individuals) |")
            continue
        # DECISION (director, 2026-11-24): the relative limit needs at least T12 medians; the
        # spread uses the same minimum (ticket 26 bug review).
        if s.n_medians < t["min_group_size"]:
            mad = "- (fewer than T12 median kinships)"
        elif s.scaled_mad == 0:
            mad = "0 (no spread)"
        else:
            mad = _number(s.scaled_mad)
        lines.append(
            f"| {_cell(g)} | {s.n_medians} | {_number(s.centre)} | {mad} | "
            f"{s.n_below_t11} of {s.n_samples} |"
        )
    return lines


def _t11_use(t: dict) -> str:
    """A note when T11 was not applied because the relative rule (T18) replaced it."""
    return "; not applied in this run, T18 > 0" if t["extreme_kinship_relative_mads"] else ""


def _kinship_rule_note(t: dict) -> str:
    """Which rule the extreme kinship pattern used (T11 absolute, or T18 relative)."""
    k = t["extreme_kinship_relative_mads"]
    if k == 0:
        return (
            "- The extreme kinship pattern uses the absolute rule (T11; T18 = 0), not the "
            "default relative rule (T18 = 3; DECISION, director, 2026-11-25, ticket 26)."
        )
    return (
        f"- PARAMETER (tickets 24 and 26; DECISION, director, 2026-11-24 and 2026-11-25; "
        "default k = 3): the extreme kinship pattern "
        f"uses the relative rule (T18: k = {k:g}; no published basis): a sample is flagged "
        "when its median kinship is below its group's median of the per-sample median "
        "kinships minus k x scaled MAD (no floor; at least T12 medians), instead of T11."
    )


def _choices(r: ReportInputs) -> list[str]:
    t = r.thresholds
    lines = [
        "- STANDARD: sample missingness is the share of sites with a missing genotype, as in "
        "PLINK 2 `--missing`.",
        "- DECISION (director, 2026-11-21): half-call genotypes (one allele missing) are "
        "refused, as PLINK 2 does by default (`--vcf-half-call error`).",
        "- STANDARD (as PLINK 2 --snps-only just-acgt --max-alleles 2): a biallelic SNP has "
        "one REF and one ALT base (A, C, G or T).",
        "- T12 for the heterozygote-excess test counts the individuals actually tested "
        "(after T6 exclusions), so a group can be large enough in section 3 but not tested "
        "in section 4.",
        "- DECISION (spec review, 2026-11-20): genotypes with DP below T1, or without DP, "
        "are set to missing.",
        "- DECISION (spec, G-Q8): site statistics leave out samples with missingness above "
        "T6; every sample is still checked.",
        "- DECISION (director, 2026-11-21): site statistics use one sample per individual "
        "(the replicate with the lowest missingness).",
        "- DECISION (director, 2026-11-21): heterozygote excess uses PLINK 2's exact test "
        "(mid-p), per sampling group of at least T12 individuals, counted only when observed "
        "heterozygosity is above expected.",
        "- DECISION (director, 2026-11-21): mean site depth (T2) uses the raw DP of the "
        "site-statistic samples, including genotypes masked by T1.",
        "- DECISION (director, 2026-11-21): heterozygosity is F_HOM, PLINK 2's --het F against the "
        "allele frequencies of the sample's own sampling group (--read-freq, from the "
        "site-statistic samples), without the small-sample correction, so every sample "
        "gets a value.",
        "- STANDARD (Leys et al. 2013; DECISION, director, 2026-11-21): a heterozygosity "
        "outlier lies outside median +/- T8 x scaled MAD (MAD x 1.4826) of its group; the median "
        "and MAD come from one sample per individual (DECISION, director, 2026-11-21).",
        f"- PARAMETER (DECISION, director, 2026-11-22): floor on the scaled MAD: "
        f"het_outlier_min_scaled_mad = {r.thresholds['het_outlier_min_scaled_mad']}; where a "
        "group's scaled MAD is smaller, the floor sets the range (0 = no floor).",
        "- STANDARD (Manichaikul et al. 2010): KING-robust kinship degree bins (T9).",
        "- DECISION (spec review, 2026-11-20): declared replicates need KING at duplicate "
        "level and concordance >= T10; below either they are a replicate discordance.",
        "- PARAMETER (DECISION, director, 2026-11-28, ticket 30): an undeclared pair is a "
        "duplicate only with KING at duplicate level and concordance >= T19 "
        f"({t['duplicate_min_concordance']}); below T19 it is probably close relatives (for "
        "example parent and offspring) and needs review against the pedigree. Its basis "
        "(concordances measured in ticket 30) is in docs/threshold-sources.md; there is no "
        "replicate benchmark for real ddRAD data and no published benchmark yet.",
        "- DECISION (G-Q9): relatives across sampling groups and the extreme kinship pattern "
        "are 'needs review', not findings.",
        f"- ASSUMPTION: T10 (concordance {t['min_replicate_concordance']}) and T11 (median "
        f"kinship {t['extreme_kinship_median']}{_t11_use(t)}) have no published basis.",
        _kinship_rule_note(t),
        "- Declared replicates are one individual, so they are never treated as relatives "
        "across groups; replicates that cannot be compared, undeclared duplicate-level "
        "pairs with low concordance, and pairs on fewer than T17 shared sites whose kinship "
        "is at duplicate level (DECISION, director, 2026-11-24) are "
        "'needs review' so that nothing disappears silently.",
        "- DECISION (director, 2026-11-21): the median kinship for T11 is taken within the "
        "sample's own sampling group, against its site-statistic samples (one per individual, "
        "declared replicates left out), because kinship across groups is negative from "
        "population structure alone.",
        "- DECISION (director, 2026-11-21): duplicate means kinship > 0.354 (Manichaikul et "
        "al. 2010); the other bins include their lower bound.",
        "- DECISION (director, 2026-11-21): sample missingness (T7) and mean depth are "
        "computed on the retained sites; mean depth uses raw DP.",
        "- ASSUMPTION: samples without a usable sample-sheet row are left out of site statistics.",
        "- DECISION (director, 2026-11-21): sampling-group size (T12) counts "
        "individuals, so declared replicates count once.",
        "- DECISION (director, 2026-11-23): the PCA is descriptive (no flags), on the "
        "retained sites after LD pruning (T14, STANDARD method: Anderson et al. 2010; PARAMETER "
        "values), one sample per individual, with allele frequencies from those samples; "
        "relatives are kept.",
        "- DECISION (director, 2026-11-24, ticket 23): a second PCA on unrelated individuals "
        "(no pair at KING-robust >= the T9 second-degree bound; per related cluster the "
        "sample with the lowest missingness), with the relatives projected (PLINK 2 --score); "
        "a not-assessed pair does not link two samples (ASSUMPTION).",
        "- DISPLAY CHOICE (DECISION, director, 2026-11-24): the unrelated PCs' signs are "
        "aligned with the PCs with relatives kept.",
        "- ASSUMPTION (ticket 23): the 'samples between groups' list (nearest group centre on "
        "PC1-PC2 of the unrelated PCA, scores scaled by sqrt(eigenvalue)) is descriptive.",
        "- DECISION (director, 2026-11-23, Q19): with fewer than 50 individuals the PCA still "
        "runs (allele frequencies from the PCA samples, LD pruning with PLINK 2's --bad-ld) and "
        "the report warns; below T15 (PARAMETER) it is not assessed. ASSUMPTION: the PCs are "
        "then less certain.",
        "- DECISION (director, 2026-11-23): when PLINK 2 cannot "
        "compute the PCA, or its step fails, the PCA is not assessed with the reason and the "
        "other checks are still reported.",
        "- Thresholds from the config. This version uses T1 to T19; "
        "their labels "
        "are in the spec's threshold table:",
        "",
        "| Threshold | Value |",
        "|---|---|",
    ]
    lines += [f"| `{name}` | {value} |" for name, value in r.thresholds.items()]
    return lines


def _nothing_pruned(p: PcaResult, r: ReportInputs) -> str:
    """Say when LD pruning removed no sites, and why when the reason is known (ticket 30,
    C6)."""
    if p.n_sites_pruned != p.n_sites_before:
        return ""
    if r.one_site_per_contig:
        return (
            "LD pruning removed no sites: every contig holds one retained site, and PLINK 2 "
            "prunes only within a contig. "
        )
    return "LD pruning removed no sites. "


def _linkage_limitation(r: ReportInputs) -> str:
    """The G-Q7 limitation, worded for one site per contig when that is the case (C6)."""
    if r.one_site_per_contig:
        return (
            "- ASSUMPTION (G-Q7): every contig holds one retained site (for example one SNP "
            "per RAD locus), so no two sites are on the same contig. Whether loci are "
            "physically linked is unknown (no chromosome positions); linkage between loci "
            "can still bias heterozygosity and kinship."
        )
    return (
        "- ASSUMPTION (G-Q7): no pruning for linkage disequilibrium (except for the PCA, T14) "
        "and no thinning to one SNP per RAD locus. Linked SNPs remain and can bias "
        "heterozygosity and kinship."
    )


def _limitations(r: ReportInputs) -> list[str]:
    return (
        [
            _linkage_limitation(r),
            "- Relatives stay in the allele-frequency and HWE calculations (ASSUMPTION, G-Q18).",
        ]
        + (
            ["- Checks not run in this version: " + "; ".join(r.checks_not_run) + "."]
            if r.checks_not_run
            else []
        )
        + _dataset_limitations(r)
    )


def _dataset_limitations(r: ReportInputs) -> list[str]:
    """The limitations from the dataset file, each with its label (ticket 30, D3)."""
    info = r.dataset_file
    if info is None or not info.limitations:
        return []
    lines = ["", f"Dataset limitations (dataset file {_code(info.path.name)}, {info.name}):", ""]
    return lines + [f"- {item.label}: {item.text}" for item in info.limitations]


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


def _pca(r: ReportInputs) -> list[str]:
    """The PCA (ticket 17) and the PCA on unrelated individuals (ticket 23), side by side:
    descriptive only, they raise no flags."""
    p = r.pca
    if p is None:
        return ["Not run: switched off for this run (eval or sensitivity analysis)."]
    t = r.thresholds
    lines = [
        "A first look at the genetic structure: descriptive only, no flags (DECISION, director, "
        "2026-11-23). PLINK 2 `--pca` (standard computation) on the retained sites after LD "
        f"pruning (T14: window {t['pca_ld_window']} SNPs, step {t['pca_ld_step']}, "
        f"r² > {t['pca_ld_max_r2']}), with allele frequencies from the PCA samples.",
        "",
    ]
    if p.left_out:
        lines += [
            "Not in the PCA (one sample per individual, as in the site statistics): "
            + "; ".join(f"{_code(s)} ({_cell(why)})" for s, why in sorted(p.left_out.items()))
            + ".",
            "",
        ]
    if p.status != "assessed":
        return lines + [f"Not assessed: {p.status.removeprefix('not assessed: ')}."]
    if p.warning:
        lines += [f"**Warning: {p.warning}.**", ""]
    lines += [
        f"PCA on {p.n_individuals} individuals and {p.n_sites_pruned} sites "
        f"({p.n_sites_pruned} of {p.n_sites_before} retained sites kept after LD pruning). "
        + _nothing_pruned(p, r)
        + "Close relatives are kept and can pull a PC towards their family.",
        "",
    ]
    unrelated = p.unrelated
    shown = unrelated is not None and unrelated.status == "assessed"
    lines += _unrelated_text(unrelated, p, t)
    lines += _eigen_table(p, unrelated if shown else None)
    if shown:
        lines += _cluster_share_table(p, unrelated)
    for figure in p.figures:
        lines += [f"![{figure.stem}]({figure.name})", ""]
    lines += _coordinates_table(p, unrelated if shown else None)
    if shown:
        lines += ["", *_between_groups(unrelated)]
    return lines


def _unrelated_text(unrelated: PcaResult | None, full: PcaResult, thresholds: dict) -> list[str]:
    """How the unrelated set was chosen, who is projected, and the unrelated PCA's size."""
    if unrelated is None:
        return []
    if unrelated.status != "assessed":
        reason = unrelated.status.removeprefix("not assessed: ")
        return [
            f"Unrelated individuals: not assessed: {reason}. "
            "The PCA with relatives kept is shown alone.",
            "",
        ]
    bound = thresholds["king_second_degree_min"]
    lines = [
        f"**Unrelated individuals** (ticket 23; DECISION, director, 2026-11-24): "
        f"{unrelated.n_individuals} of {full.n_individuals}, with no pair at KING-robust "
        f">= {bound} (T9, second degree or closer) inside the set; from each related "
        "cluster the sample with the lowest missingness (T6, over all biallelic SNPs, "
        "section 4) is kept (ties: first in the VCF). A pair that is not assessed (fewer than "
        "T17 shared sites, or no kinship value) does not count as related (ASSUMPTION). "
        "Pairs at third-degree level or more distant stay in the set (DECISION, director, "
        "2026-11-24), so such a pair can still drive a PC of the unrelated PCA.",
        "",
    ]
    if unrelated.projected:
        lines += [
            f"Projected relatives ({len(unrelated.projected)}; open markers in the figures): "
            + "; ".join(
                f"{_code(s)} (cluster kept as {_code(unrelated.projected_why[s])})"
                for s in unrelated.projected
            )
            + ".",
            "",
        ]
    else:
        lines += ["No related cluster: nothing is projected.", ""]
    if unrelated.warning:
        lines += [f"**Warning (unrelated PCA): {unrelated.warning}.**", ""]
    return lines + [
        f"Unrelated PCA on {unrelated.n_individuals} individuals and "
        f"{unrelated.n_sites_pruned} sites (same steps as above, frequencies from the unrelated "
        "set; sites without a minor allele in the unrelated set are left out, as they have no "
        "variance; ASSUMPTION). Relatives are projected with PLINK 2 `--score` and the PCs' "
        "allele weights (glossary: Projected sample). A projected sample is pulled towards "
        "the origin (projection shrinkage, a known property of projection onto PCs computed "
        "from other samples), so an open marker at the inner edge of its cluster is expected "
        "and does not by itself suggest mixed ancestry.",
        "",
        "DISPLAY CHOICE (DECISION, director, 2026-11-24): the sign of a PC is arbitrary, so "
        "each unrelated PC is flipped where needed to point the same way as the same PC with "
        "relatives kept. The two PCAs need not find the same axes: compare the patterns, not "
        "the PC numbers.",
        "",
    ]


def _eigen_table(full: PcaResult, unrelated: PcaResult | None) -> list[str]:
    """Eigenvalues and shares of total variance, for one PCA or both side by side."""
    if unrelated is None:
        lines = ["| PC | Eigenvalue | Share of total variance |", "|---|---|---|"]
        lines += [
            f"| PC{k} | {value:.3f} | {share:.1%} |"
            for k, (value, share) in enumerate(
                zip(full.eigenvalues, full.variance_share, strict=True), start=1
            )
        ]
    else:
        lines = [
            "| PC | Eigenvalue (all) | Share (all) | Eigenvalue (unrelated) | Share (unrelated) |",
            "|---|---|---|---|---|",
        ]
        for k in range(max(len(full.eigenvalues), len(unrelated.eigenvalues))):
            cells = []
            for pca in (full, unrelated):
                if k < len(pca.eigenvalues):
                    cells += [f"{pca.eigenvalues[k]:.3f}", f"{pca.variance_share[k]:.1%}"]
                else:
                    cells += ["-", "-"]
            lines.append(f"| PC{k + 1} | " + " | ".join(cells) + " |")
    return lines + [
        "",
        "Share of total variance: the eigenvalue divided by the trace of PLINK 2's "
        "variance-standardized relationship matrix (computed in code).",
        "",
    ]


def _cluster_share_table(full: PcaResult, unrelated: PcaResult) -> list[str]:
    """Per PC of the PCA with relatives kept, the related cluster with the largest share of
    the PC's sum of squared scores, next to its even share (descriptive, no threshold)."""
    rows = largest_cluster_share(full, related_clusters(unrelated.projected_why))
    if not rows:
        return []
    lines = [
        "Families can drive PCs when relatives are kept. Per PC (with relatives kept): the "
        "related cluster carrying the largest share of the PC's sum of squared scores, and "
        "the share it would carry if every sample counted the same (descriptive; DECISION, "
        "director, 2026-11-24). A share far above the even share means that family drives "
        "the PC.",
        "",
        "| PC (all) | Related cluster (sample kept) | Samples | Share of the PC | Even share |",
        "|---|---|---|---|---|",
    ]
    lines += [
        f"| PC{r.pc} | {_code(r.cluster)} | {r.size} | {r.share:.1%} | {r.even_share:.1%} |"
        for r in rows
    ]
    return lines + [""]


def _coordinates_table(full: PcaResult, unrelated: PcaResult | None) -> list[str]:
    """PC1 to PC4 per sample: one PCA, or both and a 'Projected' column."""
    groups = full.groups
    n_all = min(4, full.coordinates.shape[1])
    if unrelated is None:
        heads = " | ".join(f"PC{k}" for k in range(1, n_all + 1))
        lines = [f"| Sample | Sampling group | {heads} |", "|---|---|" + "---|" * n_all]
        for sample, scores in zip(full.samples, full.coordinates, strict=True):
            values = " | ".join(f"{v:.3f}" for v in scores[:n_all])
            lines.append(f"| {_code(sample)} | {_cell(groups.get(sample, ''))} | {values} |")
        return lines
    n_u = min(4, unrelated.coordinates.shape[1])
    heads = [f"PC{k} (all)" for k in range(1, n_all + 1)]
    heads += [f"PC{k} (unrelated)" for k in range(1, n_u + 1)]
    lines = [
        "| Sample | Sampling group | " + " | ".join(heads) + " | Projected |",
        "|---|---|" + "---|" * (n_all + n_u) + "---|",
    ]
    projected = set(unrelated.projected)
    for sample, scores in zip(full.samples, full.coordinates, strict=True):
        values = [f"{v:.3f}" for v in scores[:n_all]]
        if sample in unrelated.samples:
            values += [
                f"{v:.3f}" for v in unrelated.coordinates[unrelated.samples.index(sample), :n_u]
            ]
        else:
            values += ["-"] * n_u
        lines.append(
            f"| {_code(sample)} | {_cell(groups.get(sample, ''))} | "
            + " | ".join(values)
            + f" | {'yes' if sample in projected else 'no'} |"
        )
    return lines


def _between_groups(unrelated: PcaResult) -> list[str]:
    """Samples nearer another group's centre (ticket 23; descriptive, not a flag)."""
    lines = [
        "**Samples between groups** (ASSUMPTION; descriptive, not a flag): samples nearer the "
        "centre (mean) of another sampling group's unrelated samples than of their own group's, "
        "on PC1-PC2 of the unrelated PCA, with the PC scores scaled by sqrt(eigenvalue) so each "
        "PC weighs by the variance it explains (DECISION, director, 2026-11-24). A sample swap, "
        "a migrant or admixture can each explain it; the pair checks and the sample sheet say "
        "more.",
        "",
    ]
    if not unrelated.between_groups:
        return lines + ["- none"]
    lines += [
        "| Sample | Own group | Nearer group | Distance to own centre | "
        "Distance to nearer centre | Projected |",
        "|---|---|---|---|---|---|",
    ]
    projected = set(unrelated.projected)
    lines += [
        f"| {_code(x.sample)} | {_cell(x.own_group)} | {_cell(x.nearer_group)} | "
        f"{x.distance_own:.3f} | {x.distance_nearer:.3f} | "
        f"{'yes' if x.sample in projected else 'no'} |"
        for x in unrelated.between_groups
    ]
    return lines


SECTIONS = [
    ("1. Summary", _summary),
    ("2. Inputs and provenance", _inputs),
    ("3. Sample-sheet validation", _sample_sheet),
    ("4. Variant QC", _variant_qc),
    ("5. Sample flags", _sample_flags),
    ("6. Population structure (PCA)", _pca),  # before relatedness (director, 2026-11-24)
    ("7. Relatedness", _relatedness),
    ("8. Analytical choices", _choices),
    ("9. Limitations", _limitations),
    ("10. Needs director approval", _approval),
]


def report_lines(r: ReportInputs) -> list[str]:
    """The report as Markdown lines: the one source for the Markdown and the PDF report."""
    lines = [f"# QC report: {r.dataset}", ""]
    for heading, build in SECTIONS:
        lines += [f"## {heading}", "", *build(r), ""]
    return lines


LABELS = ("DECISION", "STANDARD", "ASSUMPTION", "PARAMETER")  # CLAUDE.md rule 2
OPEN_LABELS = ("ASSUMPTION", "PARAMETER")


def open_label(line: str) -> str:
    """A section 8 line's leading label, and the open labels it also mentions: for example
    "ASSUMPTION" or "DECISION, with PARAMETER part". Shows a settled decision with an open
    part apart from a fully open item (DECISION, director, 2026-11-28)."""
    body = line.removeprefix("- ")
    lead = next((label for label in LABELS if body.startswith(label)), "no leading label")
    parts = [label for label in OPEN_LABELS if label in body and label != lead]
    if not parts:
        return lead
    return f"{lead}, with {' and '.join(parts)} part{'s' if len(parts) > 1 else ''}"


def open_items(r: ReportInputs) -> list[dict]:
    """The section 8 choices that mention ASSUMPTION (not yet validated) or PARAMETER (needs
    sensitivity analysis), verbatim, each with its label (open_label). Broad on purpose: a
    missed open item is worse than an extra line (DECISION, director, 2026-11-28)."""
    return [
        {"label": open_label(line), "text": line}
        for line in _choices(r)
        if any(label in line for label in OPEN_LABELS)
    ]


def not_assessed(r: ReportInputs) -> list[str]:
    """The checks, or parts of checks, that did not run, with the reason, so that a check
    that was not assessed is never read as one that found nothing (CODING_STANDARDS #3)."""
    s, p, v = r.sample_checks, r.pair_checks, r.variant_qc
    items = [f"{check}: not run in this version" for check in r.checks_not_run]
    groups = sorted({row.group for row in s.rows if row.group})
    items += [
        f"heterozygote excess, group {g}: fewer than T12 individuals"
        for g in groups
        if g not in v.hwe_groups
    ]
    if site_status := too_few_sites(v.n_retained, r.thresholds):
        items.append(f"sample checks and pair checks: {site_status}")
    items += [
        f"heterozygosity outliers, group {g}: fewer than T12 individuals"
        for g in s.groups_too_small
    ]
    items += [
        f"heterozygosity outliers, group {g}: no spread (scaled MAD 0)" for g in s.groups_no_spread
    ]
    if p.status != "assessed" and not site_status:  # else already listed above
        items.append(f"pair checks: {p.status}")
    items += [
        f"extreme kinship pattern, group {g}: fewer than T12 individuals"
        for g in p.kinship_pattern_too_small
    ]
    items += [
        f"extreme kinship pattern, group {g}: no spread (scaled MAD 0)"
        for g in p.kinship_pattern_no_spread
    ]
    items += [
        f"extreme kinship pattern, group {g}: fewer than T12 median kinships"
        for g in p.kinship_pattern_too_few_medians
    ]
    if p.not_in_a_group:
        items.append(
            "relatives across groups and extreme kinship pattern: "
            f"{len(p.not_in_a_group)} samples without a sampling group"
        )
    if below := sum(pair.degree == "not assessed" for pair in p.pairs):
        items.append(f"kinship of {below} pairs: fewer than T17 shared sites")
    if r.pca is None:
        items.append("PCA: switched off for this run")
    elif r.pca.status != "assessed":
        items.append(f"PCA: {r.pca.status.removeprefix('not assessed: ')}")
    elif r.pca.unrelated is not None and r.pca.unrelated.status != "assessed":
        reason = r.pca.unrelated.status.removeprefix("not assessed: ")
        items.append(f"PCA on unrelated individuals: {reason}")
    return items


def summary_file(report: Path) -> Path:
    """Where the summary file of the report `report` (its .md file) is: next to it."""
    return report.with_name(report.stem + ".summary.json")


def summary_record(r: ReportInputs, provenance_name: str) -> dict:
    """The report at a glance, for `report_summary` (ticket 27): the number of samples; per
    check the number of flags and the flagged samples or pairs; the checks not assessed; the
    open items; the approval status; and the provenance record's file name. Values and
    evidence stay in the report."""
    sample_checks: dict[str, dict] = {}
    for f in r.sample_checks.flags:
        entry = sample_checks.setdefault(f.check, {"flags": 0, "samples": []})
        entry["flags"] += 1
        if f.sample not in entry["samples"]:
            entry["samples"].append(f.sample)
    pair_checks: dict[str, dict] = {}
    for f in r.pair_checks.flags:
        entry = pair_checks.setdefault(f.check, {"flags": 0, "pairs": []})
        entry["flags"] += 1
        entry["pairs"].append({"a": f.sample_a, "b": f.sample_b, "kind": f.kind})
    return {
        "dataset": r.dataset,
        "samples": len(r.sample_missingness),
        "sample_checks": sample_checks,
        "pair_checks": pair_checks,
        "not_assessed": not_assessed(r),
        "open_items": open_items(r),
        "approval": "pending",  # only the director approves a report (CLAUDE.md rule 4)
        "provenance": provenance_name,
    }


def write_summary(record: dict, path: Path) -> Path:
    """Write the summary record (from summary_record) as JSON to `path`; return the path."""
    write_text_lf(path, json.dumps(record, indent=2) + "\n")
    return path


def write_report(lines: list[str], path: Path) -> Path:
    """Write the report's Markdown lines (from report_lines) to `path`; return the path."""
    write_text_lf(path, "\n".join(lines))
    return path
