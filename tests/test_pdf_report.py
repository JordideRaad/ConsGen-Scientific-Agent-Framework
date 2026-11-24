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
    """Markdown text without the report's own markup and without any whitespace. The
    markup is written out here, independently of the renderer: a code fence (`x`, or
    `` x `` for a value that contains a backtick), paired bold (**x**), escaped pipes."""
    text = re.sub(r"``\s(.+?)\s``", r"\1", text)
    text = re.sub(r"`([^`]+)`", r"\1", text)
    text = re.sub(r"\*\*(.+?)\*\*", r"\1", text)
    return re.sub(r"\s+", "", text.replace("\\|", "|"))


def _expected(line):
    """What a Markdown line must leave in the PDF text (whitespace removed), or None for a
    line with no text of its own (blank, a table separator, a figure)."""
    if not line.strip() or line.startswith("![") or set(line) <= set("|-: "):
        return None
    if line.startswith("|"):
        # Every cell of the row, each by its start (a long cell wraps onto more lines).
        return [_plain(c)[:8] for c in re.split(r"(?<!\\)\|", line)[1:-1] if _plain(c)]
    text = line.lstrip("#").strip()
    for prefix in ("- [ ] ", "- [x] ", "- "):
        if text.startswith(prefix):
            text = text[len(prefix) :]
    return _plain(text)[:30]  # the start of a line: the rest may wrap anywhere


WINDOW = 600  # characters: the next line starts soon after the previous one in the PDF text


def missing_from_pdf(markdown, pdf_text):
    """The Markdown lines (headings, paragraphs, bullets, checkboxes, table rows) that the
    PDF text does not contain in the same order. Each line (each cell of a row) is searched
    for shortly after the place where the one before it was found: lines follow each other
    in the PDF text, and only a wrapped cell puts some text in between. So a dropped line,
    or sections in another order, are caught even when the same words appear elsewhere."""
    flat = re.sub(r"\s+", "", pdf_text.replace("•", "").replace("☐", "").replace("☒", ""))
    missing, position, previous_length = [], 0, 0
    for line in markdown.splitlines():
        wanted = _expected(line)
        if not wanted:
            continue
        start = position
        # The previous line may be a long paragraph of which only the start was matched:
        # its remaining text comes before this line.
        reach = WINDOW + previous_length
        for part in [wanted] if isinstance(wanted, str) else wanted:
            found = flat.find(part, position, position + reach + len(part))
            reach = WINDOW
            if found < 0:
                missing.append(line)
                position = start
                break
            position = found + len(part)
        else:
            previous_length = len(_plain(line))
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
    flags = markdown.split("## 5. Sample flags")[1].split("## 6.")[0]
    flag_row = next(line for line in flags.splitlines() if line.startswith("| g3"))
    lines = [line for line in markdown.splitlines() if line != flag_row]

    broken = write_pdf(lines, tmp_path / "broken.pdf", figure_dir=result.report_path.parent)

    missing = missing_from_pdf(markdown, "\n".join(pdf_pages(broken)))
    assert missing == [flag_row]


def test_a_dropped_choice_or_checkbox_is_caught_by_the_check(tmp_path, plink2):
    # Planted error: the lines the director most relies on (CLAUDE.md rules 2 and 4).
    from sciagent.pdfreport import write_pdf

    vcf, sheet = flagged_dataset(tmp_path)
    result = run_qc(vcf, sheet, QC_TEST_CONFIG, tmp_path / "out")
    markdown = result.report_path.read_text(encoding="utf-8")
    choice = next(
        x for x in markdown.splitlines() if x.startswith("- DECISION (director, 2026-11-23, Q19)")
    )
    checkbox = next(x for x in markdown.splitlines() if x.startswith("- [ ] "))
    lines = [x for x in markdown.splitlines() if x not in (choice, checkbox)]

    broken = write_pdf(lines, tmp_path / "broken.pdf", figure_dir=result.report_path.parent)

    missing = missing_from_pdf(markdown, "\n".join(pdf_pages(broken)))
    assert choice in missing and checkbox in missing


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


# --- Review findings (ticket 18) --------------------------------------------------------


def test_the_qc_command_writes_the_pdf_and_says_where(tmp_path, plink2, capsys):
    from sciagent.cli import main

    vcf, sheet = flagged_dataset(tmp_path)
    out = tmp_path / "out"

    code = main(
        [
            "qc",
            "--vcf",
            str(vcf),
            "--samples",
            str(sheet),
            "--config",
            str(QC_TEST_CONFIG),
            "--out",
            str(out),
        ]
    )

    assert code == 0
    (pdf,) = out.glob("*.pdf")
    assert f"pdf: {pdf}" in capsys.readouterr().out


def test_an_earlier_pdf_is_never_overwritten(tmp_path, plink2):
    # The report name is new when neither its .md nor its .pdf exists yet.
    vcf, sheet = flagged_dataset(tmp_path)
    first = run_qc(vcf, sheet, QC_TEST_CONFIG, tmp_path / "out")
    first.report_path.unlink()  # only the PDF of the first run is left
    first.provenance_path.unlink()

    second = run_qc(vcf, sheet, QC_TEST_CONFIG, tmp_path / "out")

    assert second.pdf_path != first.pdf_path and first.pdf_path.is_file()


def test_a_missing_figure_gives_an_error_that_names_it(tmp_path):
    from sciagent.pdfreport import write_pdf

    lines = ["# QC report: x", "", "## 1. Summary", "", "![fig](no_such_figure.png)"]

    with pytest.raises(FileNotFoundError, match="no_such_figure.png"):
        write_pdf(lines, tmp_path / "x.pdf", figure_dir=tmp_path)


@pytest.mark.slow
def test_the_sensitivity_analysis_writes_no_pdf(tmp_path, plink2):
    from test_sensitivity import sensitivity_config

    from sciagent.sensitivity import run_sensitivity

    run_sensitivity(sensitivity_config(tmp_path, [("min_maf", 0.04)]))

    assert not list((tmp_path / "sens_work").rglob("*.pdf"))


# --- Bug-review findings (ticket 18) ----------------------------------------------------


def test_values_with_backticks_or_stars_keep_them_in_the_pdf(tmp_path):
    # A name that contains ` or ** is shown as it is; only the report's own markup goes.
    from sciagent.pdfreport import write_pdf

    lines = [
        "# QC report: x",
        "## 1. Summary",
        "- sample `` A`1 `` and group S**1 are listed",  # a lone ** inside a value
        "**flagged**",  # the report's own (paired) bold
        "| Sample | Group |",
        "|---|---|",
        "| `` A`1 `` | x**y |",
    ]

    text = "\n".join(pdf_pages(write_pdf(lines, tmp_path / "x.pdf", figure_dir=tmp_path)))

    assert "A`1" in text and "S**1" in text and "x**y" in text
    assert "**flagged**" not in text and "flagged" in text


def test_a_pdf_that_cannot_be_written_leaves_the_report_and_its_provenance(
    tmp_path, plink2, monkeypatch
):
    # Planted error: the PDF step fails. The Markdown report and its provenance record are
    # still written, and the provenance says why there is no PDF.
    import sciagent.qc

    def broken(*args, **kwargs):
        raise ValueError("planted PDF failure")

    monkeypatch.setattr(sciagent.qc, "write_pdf", broken)
    vcf, sheet = flagged_dataset(tmp_path)

    result = run_qc(vcf, sheet, QC_TEST_CONFIG, tmp_path / "out")

    assert result.pdf_path is None
    assert result.report_path.is_file() and result.provenance_path.is_file()
    record = json.loads(result.provenance_path.read_text(encoding="utf-8"))
    assert "planted PDF failure" in record["pdf_error"]
    assert "planted PDF failure" in result.pdf_error
