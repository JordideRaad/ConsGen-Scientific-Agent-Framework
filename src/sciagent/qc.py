"""The QC run: the main entry point of Slice 1 (spec seam 1)."""

from dataclasses import dataclass
from pathlib import Path

from sciagent.chromosomes import load_chromosome_selection, select_chromosomes
from sciagent.config import load_config, load_expected_groups
from sciagent.dataset import load_dataset
from sciagent.figures import (
    depth_figure,
    heterozygosity_figure,
    kinship_figure,
    kinship_heterozygosity_figure,
    pca_figure,
)
from sciagent.guards import too_few_sites
from sciagent.pairchecks import PairChecksResult, bin_edges, run_pair_checks
from sciagent.pca import PcaResult, not_assessed, run_pca, run_unrelated_pca
from sciagent.pdfreport import write_pdf
from sciagent.plink import find_plink2, plink2_version
from sciagent.provenance import now, sha256, write_provenance
from sciagent.report import (
    ReportInputs,
    report_lines,
    summary_file,
    summary_record,
    write_report,
    write_summary,
)
from sciagent.samplechecks import SampleChecksResult, run_sample_checks
from sciagent.samplesheet import (
    SheetValidation,
    first_rows,
    read_sample_sheet,
    validate_sample_sheet,
)
from sciagent.variantqc import VariantQcResult, run_variant_qc
from sciagent.vcf import check_plink_contig_names, plink_contig_name, read_vcf

# Checks from the spec that this version does not run yet. Listed in the result and the
# report so that a check that did not run is never mistaken for one that found nothing.
CHECKS_NOT_RUN = []


@dataclass
class QcResult:
    """What a QC run found, and where it wrote its files.

    sample_missingness: for each sample (VCF column), the share of biallelic SNPs where
        its genotype is missing after the depth mask (T1), before the site filters.
    report_path: the Markdown report.
    provenance_path: the provenance record (JSON), named after the report.
    checks_not_run: checks from the spec that did not run in this version.
    sample_sheet: sample-sheet findings, declared replicates and group sizes.
    variant_qc: the variant filters, sites removed and the filtered variant set.
    sample_checks: per-sample missingness, depth and heterozygosity on the retained
        sites, with flags and figures.
    pair_checks: KING kinship, concordance and pair flags on the retained sites.
    pca: the PCA (ticket 17), or None when it was switched off for this run.
    pdf_path: the PDF report (ticket 18), or None when it was switched off or failed.
    pdf_error: why the PDF could not be written, or None.
    """

    sample_missingness: dict[str, float]
    report_path: Path
    provenance_path: Path
    checks_not_run: list[str]
    sample_sheet: SheetValidation
    variant_qc: VariantQcResult
    sample_checks: SampleChecksResult
    pair_checks: PairChecksResult
    pca: PcaResult | None = None  # None when switched off (eval, sensitivity analysis)
    pdf_path: Path | None = None  # None when switched off (eval, sensitivity analysis)
    pdf_error: str | None = None  # why there is no PDF, when writing it failed


def dataset_name(vcf: Path) -> str:
    """The VCF file name without .vcf or .vcf.gz, used to name the report."""
    name = vcf.name
    for suffix in (".vcf.gz", ".vcf"):
        if name.endswith(suffix):
            return name[: -len(suffix)]
    return vcf.stem


def _new_report_path(out_dir: Path, name: str, started: str) -> Path:
    """A report path that does not exist yet, so an earlier run is never overwritten.

    qc_<dataset>_<date>.md (and .pdf), then _2, _3, ... for later runs on the same day, so
    no earlier report, PDF or provenance record is replaced. The date comes
    from the same UTC clock as the provenance times.
    """
    base = f"qc_{name}_{started[:10]}"
    path = out_dir / f"{base}.md"
    run = 2
    while (
        path.exists()
        or path.with_suffix(".pdf").exists()
        or path.with_name(path.stem + ".provenance.json").exists()
    ):
        path = out_dir / f"{base}_{run}.md"
        run += 1
    return path


def _pca_figures(
    pca_result: PcaResult, rows: dict, out_dir: Path, stem: str, has_sex: bool
) -> dict[str, Path]:
    """Draw PC1-PC2 and PC1-PC3 (each with both PCAs side by side); role -> figure path."""
    figures = {}
    n_pcs = len(pca_result.eigenvalues)
    for a, b in ((1, 2), (1, 3)):
        if b > n_pcs:
            continue  # that PC does not exist (too few sites or individuals)
        path = out_dir / f"{stem}_pca_{a}_{b}.png"
        figures[f"figure_pca_{a}_{b}"] = pca_figure(pca_result, rows, path, (a, b), has_sex)
    return figures


def _unrelated_pca(variant_qc, pair_checks, pca_result, thresholds, work_dir) -> PcaResult:
    """The PCA on unrelated individuals (ticket 23). As for the first PCA (DECISION,
    director, 2026-11-23, after the ticket 17 review), any failure makes it "not assessed"
    with the reason; here only the unrelated PCA, so the first PCA is still shown. Without
    assessed pair checks no relative can be found, so the unrelated PCA is not run."""
    if pair_checks.status != "assessed":
        reason = f"the pair checks were not assessed ({pair_checks.status})"
        return not_assessed(PcaResult(status="assessed"), reason)
    try:
        return run_unrelated_pca(
            variant_qc.plink_vcf,
            samples=variant_qc.site_stat_samples,
            pairs=pair_checks.pairs,
            missingness=variant_qc.sample_missingness,
            groups=pca_result.groups,
            n_retained=variant_qc.n_retained,
            thresholds=thresholds,
            work_dir=work_dir / "pca_unrelated",
            reference=pca_result,
        )
    except Exception as error:  # noqa: BLE001 (see the docstring)
        failed = PcaResult(status="assessed")
        return not_assessed(failed, f"the step failed ({type(error).__name__}: {error})")


def _one_site_per_contig(chroms: list[str], retained) -> bool:
    """True when no two retained sites share a contig (ticket 30, C6)."""
    kept = [c for c, keep in zip(chroms, retained, strict=True) if keep]
    return bool(kept) and len(set(kept)) == len(kept)


def run_qc(
    vcf: Path,
    sample_sheet: Path,
    config: Path,
    out_dir: Path,
    pca: bool = True,
    pdf: bool = True,
    dataset: Path | None = None,
) -> QcResult:
    """Run QC on a VCF and its sample sheet, using the thresholds in the config file.

    Inputs are only read. All output is written into `out_dir`, which is created if needed.
    pca=False skips the PCA and pdf=False the PDF report (neither is scored): the eval and
    the sensitivity analysis switch both off to save time (DECISION, director, 2026-11-23).
    dataset: an optional dataset file whose limitations the report lists (ticket 30).
    """
    started = now()
    vcf, sample_sheet, config, out_dir = Path(vcf), Path(sample_sheet), Path(config), Path(out_dir)
    dataset = Path(dataset) if dataset is not None else None
    thresholds = load_config(config)
    sheet = read_sample_sheet(sample_sheet)
    dataset_info = load_dataset(dataset) if dataset is not None else None  # ticket 30
    # Chromosome selection first (ticket 16): every later step sees the selected sites only.
    data, chromosome_selection = select_chromosomes(
        read_vcf(vcf), load_chromosome_selection(config)
    )
    check_plink_contig_names(data.chrom)  # ticket 30: before any PLINK 2 working file
    sheet_check = validate_sample_sheet(
        sheet, data.samples, thresholds["min_group_size"], load_expected_groups(config)
    )
    # Then PLINK 2, before anything is written, so a missing or broken tool never leaves a
    # report without its provenance record.
    plink2 = find_plink2()
    tools = {
        "plink2": {
            "version": plink2_version(plink2),
            "path": str(plink2.resolve()),
            "sha256": sha256(plink2),
        }
    }

    out_dir.mkdir(parents=True, exist_ok=True)
    name = dataset_name(vcf)
    report_path = _new_report_path(out_dir, name, started)
    stem = report_path.stem

    work_dir = out_dir / f"{stem}_work"
    try:
        # Variant QC (spec steps 1 to 3). Sample missingness comes from its stage 1.
        variant_qc = run_variant_qc(
            data,
            sheet,
            thresholds,
            work_dir=work_dir,
            filtered_vcf=out_dir / f"{stem}.filtered.vcf",
        )
        # Sample checks on the retained sites (spec step 4), and their figures.
        sample_checks = run_sample_checks(
            variant_qc.plink_vcf,
            depths=data.depths[variant_qc.retained],
            genotypes=variant_qc.retained_genotypes,
            samples=data.samples,
            rows=first_rows(sheet),
            site_stat_samples=variant_qc.site_stat_samples,
            thresholds=thresholds,
            work_dir=work_dir,
        )
        sample_checks.figures = [
            heterozygosity_figure(
                sample_checks.rows,
                sample_checks.flags,
                out_dir / f"{stem}_heterozygosity.png",
                thresholds["max_sample_missingness"],
            ),
            depth_figure(
                sample_checks.rows,
                sample_checks.flags,
                out_dir / f"{stem}_depth.png",
                not_run=too_few_sites(variant_qc.n_retained, thresholds),
            ),
        ]
        # Pair checks on the retained sites, and their figure.
        pair_checks = run_pair_checks(
            variant_qc.plink_vcf,
            genotypes=variant_qc.retained_genotypes,
            samples=data.samples,
            rows=first_rows(sheet),
            site_stat_samples=variant_qc.site_stat_samples,
            thresholds=thresholds,
            work_dir=work_dir,
            sample_stats={r.sample: (r.obs_het, r.het_f) for r in sample_checks.rows},
            het_directions=sample_checks.heterozygosity_flag_directions(),
        )
        pair_checks.figure = kinship_figure(
            pair_checks.pairs,
            pair_checks.flags,
            out_dir / f"{stem}_kinship.png",
            bin_edges(thresholds),
            status=pair_checks.status,
        )
        if pair_checks.status == "assessed":
            pair_checks.heterozygosity_figure = kinship_heterozygosity_figure(
                pair_checks.pairs,
                sample_checks.rows,
                out_dir / f"{stem}_kinship_heterozygosity.png",
            )
        # The PCA (ticket 17), descriptive only; uses the working VCF, so it runs here.
        pca_result = None
        pca_figures: dict[str, Path] = {}
        if pca:
            pca_result = run_pca(
                variant_qc.plink_vcf,
                samples=variant_qc.site_stat_samples,
                left_out=variant_qc.left_out_of_site_statistics,
                n_retained=variant_qc.n_retained,
                thresholds=thresholds,
                work_dir=work_dir,
            )
            rows = first_rows(sheet)
            pca_result.groups = {s: row.sampling_group for s, row in rows.items()}
            try:
                if pca_result.status == "assessed":
                    # Ticket 23: the PCA on unrelated individuals, relatives projected.
                    pca_result.unrelated = _unrelated_pca(
                        variant_qc, pair_checks, pca_result, thresholds, work_dir
                    )
                    has_sex = "sex" in sheet.optional_columns
                    try:
                        pca_figures = _pca_figures(pca_result, rows, out_dir, stem, has_sex)
                    except Exception as error:  # noqa: BLE001 (ticket 23: see below)
                        unrelated = pca_result.unrelated
                        if unrelated is None or unrelated.status != "assessed":
                            raise
                        # Only the unrelated panel may have failed: mark the unrelated PCA
                        # not assessed and draw again (a second failure is the whole PCA's).
                        reason = f"its figure panel failed ({type(error).__name__}: {error})"
                        not_assessed(unrelated, reason)
                        pca_figures = _pca_figures(pca_result, rows, out_dir, stem, has_sex)
                    pca_result.figures = list(pca_figures.values())
            except Exception as error:  # noqa: BLE001 (see the DECISION below)
                # DECISION (director, 2026-11-23, after the ticket 17 review): the PCA is
                # descriptive, so any failure in its step makes it "not assessed" with the
                # reason, and the report of the other checks is still written.
                pca_figures.clear()
                not_assessed(pca_result, f"the PCA step failed ({type(error).__name__}: {error})")
    finally:
        # DECISION (director, 2026-11-21): keep PLINK 2's logs, delete the working VCFs
        # (large; they can be regenerated from the input and the config), also after an error.
        for working_vcf in work_dir.glob("*.vcf"):
            working_vcf.unlink()
    sample_missingness = variant_qc.sample_missingness
    report_inputs = ReportInputs(
        dataset=name,
        vcf=vcf,
        sample_sheet=sample_sheet,
        config=config,
        n_sites=chromosome_selection.n_input,
        chromosome_selection=chromosome_selection,
        dataset_file=dataset_info,
        one_site_per_contig=_one_site_per_contig(data.chrom, variant_qc.retained),
        plink_prefixed=[c for c in dict.fromkeys(data.chrom) if plink_contig_name(c) != c],
        sample_missingness=sample_missingness,
        thresholds=thresholds,
        checks_not_run=CHECKS_NOT_RUN,
        sheet_check=sheet_check,
        variant_qc=variant_qc,
        sample_checks=sample_checks,
        pair_checks=pair_checks,
        pca=pca_result,
        sheet_rows=first_rows(sheet),
    )
    # The report lines are built once: the Markdown and the PDF report (ticket 18) are both
    # made from them, so the two cannot disagree.
    lines = report_lines(report_inputs)
    report_path = write_report(lines, report_path)
    provenance_name = report_path.stem + ".provenance.json"
    summary_path = write_summary(
        summary_record(report_inputs, provenance_name),
        summary_file(report_path),
    )
    pdf_path, pdf_error = None, None
    if pdf:
        # DECISION (director, 2026-11-23, after the ticket 18 review): the
        # PDF is a second view of the
        # same report, so if it cannot be written the Markdown report and its provenance are
        # still written, and the provenance and the command line say why there is no PDF.
        try:
            pdf_path = write_pdf(lines, report_path.with_suffix(".pdf"), figure_dir=out_dir)
        except Exception as error:  # noqa: BLE001 (see the DECISION above)
            report_path.with_suffix(".pdf").unlink(missing_ok=True)
            pdf_error = f"{type(error).__name__}: {error}"
    outputs_extra = {}
    if pdf_path:
        outputs_extra["report_pdf"] = pdf_path
    provenance_path = write_provenance(
        report_path.with_name(provenance_name),
        inputs={"vcf": vcf, "sample_sheet": sample_sheet, "config": config}
        | ({"dataset": dataset} if dataset is not None else {}),
        thresholds=thresholds,
        tools=tools,
        started=started,
        chromosome_selection=chromosome_selection.record(),
        outputs={
            "report_markdown": report_path,
            "report_summary": summary_path,
            "filtered_vcf": variant_qc.filtered_vcf,
            "figure_heterozygosity": sample_checks.figures[0],
            "figure_depth": sample_checks.figures[1],
            "figure_kinship": pair_checks.figure,
            **(
                {"figure_kinship_heterozygosity": pair_checks.heterozygosity_figure}
                if pair_checks.heterozygosity_figure
                else {}
            ),
            **pca_figures,
            **outputs_extra,
        },
        pca=pca_result.record() if pca_result else None,
        pdf_error=pdf_error,
    )
    return QcResult(
        sample_missingness=sample_missingness,
        report_path=report_path,
        pdf_path=pdf_path,
        pdf_error=pdf_error,
        provenance_path=provenance_path,
        checks_not_run=list(CHECKS_NOT_RUN),
        sample_sheet=sheet_check,
        variant_qc=variant_qc,
        sample_checks=sample_checks,
        pair_checks=pair_checks,
        pca=pca_result,
    )
