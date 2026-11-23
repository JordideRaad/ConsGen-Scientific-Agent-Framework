"""Ticket 18: the PDF report (spec: Slice 1 extension, PDF report; DECISION, director,
2026-11-23).

Every `sciagent qc` run also writes a PDF made from the same report content as the Markdown
(one source), with the same sections in the same order: A4 portrait, every table in full,
figures at page width, the approval section last on its own page. Both reports are in the
provenance record with checksums. Off in the eval and the sensitivity analysis.

The PDF's text is read back with pypdf (a test-only dependency) and compared with the
Markdown: every section heading and every table row (its first cell) must be in the PDF.
"""

import json
import re

import numpy as np
import pytest
from conftest import QC_TEST_CONFIG, hwe_genotypes, write_dataset

from sciagent.qc import run_qc


def flagged_dataset(tmp_path):
    """20 individuals at 300 unlinked sites, with flags to render: g2 is an undeclared
    duplicate of g1 (a pair flag) and g3 is heterozygous everywhere (a sample flag)."""
    rng = np.random.default_rng(18)
    genotypes = hwe_genotypes(rng, 20, 300, 0.2, 0.8)
    genotypes[:, 1] = genotypes[:, 0]
    genotypes[:, 2] = 1
    chroms = [f"c{i + 1}" for i in range(300)]
    return write_dataset(tmp_path, [("g", 20)], genotypes, chroms=chroms)


def pdf_pages(path):
    """The text of each page of a PDF."""
    from pypdf import PdfReader

    return [page.extract_text() or "" for page in PdfReader(path).pages]


def _plain(text):
    """Markdown cell or heading text without markup and without any whitespace."""
    text = text.replace("\\|", "|").replace("**", "").replace("`", "")
    return re.sub(r"\s+", "", text)


def missing_from_pdf(markdown, pdf_text):
    """The headings and table rows (by their first cell) of the Markdown that the PDF text
    does not contain. Whitespace is ignored, because the PDF wraps long cells."""
    flat = re.sub(r"\s+", "", pdf_text)
    missing = []
    for line in markdown.splitlines():
        if line.startswith("#"):
            wanted = line.lstrip("#").strip()
        elif line.startswith("|") and not set(line) <= set("|-: "):
            # A row by its first cell and the start of its second: a sample can appear in
            # several tables, so the first cell alone would not show a dropped row. Only
            # the start of the second cell, because a long cell wraps onto more lines.
            cells = re.split(r"(?<!\\)\|", line)[1:-1]
            wanted = cells[0].strip() + (_plain(cells[1])[:8] if len(cells) > 1 else "")
        else:
            continue
        if wanted and _plain(wanted) not in flat:
            missing.append(wanted)
    return missing


# --- The PDF from a QC run --------------------------------------------------------------


def test_the_pdf_has_every_heading_and_table_row_of_the_markdown(tmp_path, plink2):
    vcf, sheet = flagged_dataset(tmp_path)

    result = run_qc(vcf, sheet, QC_TEST_CONFIG, tmp_path / "out")

    markdown = result.report_path.read_text(encoding="utf-8")
    assert result.pdf_path == result.report_path.with_suffix(".pdf")
    assert result.pair_checks.flags and result.sample_checks.flags  # there are flags to show
    assert missing_from_pdf(markdown, "\n".join(pdf_pages(result.pdf_path))) == []


def test_the_pdf_is_a4_with_its_figures_and_the_approval_on_its_own_page(tmp_path, plink2):
    from pypdf import PdfReader

    vcf, sheet = flagged_dataset(tmp_path)

    result = run_qc(vcf, sheet, QC_TEST_CONFIG, tmp_path / "out")

    reader = PdfReader(result.pdf_path)
    width, height = float(reader.pages[0].mediabox.width), float(reader.pages[0].mediabox.height)
    assert (round(width), round(height)) == (595, 842)  # A4 portrait, in points
    n_figures = result.report_path.read_text(encoding="utf-8").count("![")
    assert sum(len(page.images) for page in reader.pages) == n_figures
    pages = pdf_pages(result.pdf_path)
    (approval,) = [k for k, text in enumerate(pages) if "Needs director approval" in text]
    assert approval == len(pages) - 1
    assert "Limitations" not in pages[approval]  # the section before it ends on an earlier page
    assert "r²" in "".join(pages)  # non-ASCII text survives (a Unicode font)


def test_both_reports_are_in_the_provenance_with_checksums(tmp_path, plink2):
    vcf, sheet = flagged_dataset(tmp_path)

    result = run_qc(vcf, sheet, QC_TEST_CONFIG, tmp_path / "out")

    record = json.loads(result.provenance_path.read_text(encoding="utf-8"))
    outputs = {o["role"]: o for o in record["outputs"]}
    assert {"report_markdown", "report_pdf"} <= set(outputs)
    assert all(len(outputs[r]["sha256"]) == 64 for r in ("report_markdown", "report_pdf"))
    assert record["software"]["packages"]["fpdf2"] != "not installed"


# --- Planted error: a dropped row is caught ---------------------------------------------


def test_a_dropped_flag_row_is_caught_by_the_check(tmp_path, plink2):
    # Planted error: render the report with one flag row left out. The heading-and-row
    # check must name it, so the check itself is shown to work.
    from sciagent.pdfreport import write_pdf

    vcf, sheet = flagged_dataset(tmp_path)
    result = run_qc(vcf, sheet, QC_TEST_CONFIG, tmp_path / "out")
    markdown = result.report_path.read_text(encoding="utf-8")
    flag_row = next(line for line in markdown.splitlines() if line.startswith("| g3"))
    lines = [line for line in markdown.splitlines() if line != flag_row]

    broken = write_pdf(lines, tmp_path / "broken.pdf", figure_dir=result.report_path.parent)

    missing = missing_from_pdf(markdown, "\n".join(pdf_pages(broken)))
    assert any(m.startswith("g3") for m in missing), missing


# --- Switched off ------------------------------------------------------------------------


def test_the_pdf_can_be_switched_off(tmp_path, plink2):
    vcf, sheet = flagged_dataset(tmp_path)

    result = run_qc(vcf, sheet, QC_TEST_CONFIG, tmp_path / "out", pdf=False)

    assert result.pdf_path is None
    assert not list((tmp_path / "out").glob("*.pdf"))


@pytest.mark.slow
def test_the_eval_writes_no_pdf(tmp_path, plink2):
    from test_eval import eval_config

    from sciagent.evaluate import run_eval

    run_eval(eval_config(tmp_path, seeds=(1,)))

    assert not list((tmp_path / "work").rglob("*.pdf"))
