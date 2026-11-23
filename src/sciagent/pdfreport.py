"""The PDF report (ticket 18; spec: Slice 1 extension, PDF report).

DECISION (director, 2026-11-23): the PDF is made from the same report content as the
Markdown report, so the two cannot disagree. `write_pdf` takes the report's Markdown lines
(from report.report_lines) and renders the small Markdown subset the report uses: the title
(#), headings (## and ###), paragraphs with **bold**, bullets (- ) and checkboxes (- [ ]),
tables (|...|) and figures (![...](file)). Inline-code backticks and bold inside table cells
are shown as plain text: the words are the same, only the styling differs. Layout: A4
portrait, every table in full with page breaks inside long tables (the header row repeats),
figures at page width, and the approval section on a page of its own. Library: fpdf2
(LGPL-3.0, used as a library; approved by the director, 2026-11-23). Font: DejaVu Sans from
matplotlib, for Unicode text.
"""

import re
from pathlib import Path

from fpdf import FPDF
from fpdf.fonts import FontFace
from matplotlib import font_manager

MARGIN = 15  # mm
BODY, SMALL, HEADING, TITLE = 9, 7, 13, 16  # font sizes in points
LINE = 4.6  # mm per line of body text
TABLE_LINE = 3.4  # mm per line in a table cell
CELL_SPLIT = re.compile(r"(?<!\\)\|")  # a "|" that is not escaped as "\|"
IMAGE = re.compile(r"^!\[[^\]]*\]\(([^)]+)\)$")
CHECKBOXES = {"- [ ] ": "☐ ", "- [x] ": "☒ ", "- [X] ": "☒ "}
APPROVAL_HEADING = "Needs director approval"  # this section goes on a page of its own


def _fonts(pdf: FPDF) -> None:
    """DejaVu Sans (regular and bold), shipped with matplotlib: covers ², ≥, − and ☐."""
    regular = font_manager.findfont(font_manager.FontProperties(family="DejaVu Sans"))
    bold = font_manager.findfont(font_manager.FontProperties(family="DejaVu Sans", weight="bold"))
    pdf.add_font("DejaVu", "", regular)
    pdf.add_font("DejaVu", "B", bold)


def _plain(text: str) -> str:
    """Cell or line text without Markdown markup: no backticks, escaped pipes restored."""
    return text.replace("`", "").replace("\\|", "|")


def _write_rich(pdf: FPDF, text: str, size: float) -> None:
    """Write a line of text where **...** is bold (fpdf2's own markdown mode is not used:
    it reads "--" as underline, which would mangle PLINK options such as --pca)."""
    for k, part in enumerate(_plain(text).split("**")):
        if part:
            pdf.set_font("DejaVu", "B" if k % 2 else "", size)
            pdf.write(LINE, part)
    pdf.ln(LINE)


def _table(pdf: FPDF, rows: list[str]) -> None:
    """One Markdown table: the first row is the header; the separator row is skipped."""
    cells = [[_plain(c).replace("**", "").strip() for c in CELL_SPLIT.split(r)[1:-1]] for r in rows]
    cells = [cells[0]] + cells[2:]  # leave out the |---|---| separator
    n = max(len(r) for r in cells)
    cells = [r + [""] * (n - len(r)) for r in cells]
    # Column widths in proportion to the longest text in each column (within limits).
    longest = [max(min(len(r[k]), 40) for r in cells) + 3 for k in range(n)]
    pdf.set_font("DejaVu", "", SMALL)
    heading = FontFace(emphasis="BOLD", fill_color=(236, 235, 231))
    with pdf.table(
        col_widths=longest,
        width=pdf.epw,
        line_height=TABLE_LINE,
        text_align="LEFT",
        headings_style=heading,
        repeat_headings=1,
        first_row_as_headings=True,
    ) as table:
        for row in cells:
            table.row(row)
    pdf.ln(2)


def write_pdf(lines: list[str], path: Path, figure_dir: Path) -> Path:
    """Render the report's Markdown lines as a PDF at `path`; figures are read from
    `figure_dir` (the report's folder). Returns the path."""
    pdf = FPDF(orientation="P", unit="mm", format="A4")
    pdf.set_margins(MARGIN, MARGIN, MARGIN)
    pdf.set_auto_page_break(auto=True, margin=MARGIN)
    _fonts(pdf)
    pdf.add_page()

    k = 0
    while k < len(lines):
        line = lines[k]
        if line.startswith("|"):
            end = k
            while end < len(lines) and lines[end].startswith("|"):
                end += 1
            _table(pdf, lines[k:end])
            k = end
            continue
        if line.startswith("# "):
            pdf.set_font("DejaVu", "B", TITLE)
            pdf.multi_cell(0, 8, _plain(line[2:]), new_x="LMARGIN", new_y="NEXT")
        elif line.startswith("## "):
            if APPROVAL_HEADING in line:
                pdf.add_page()  # the approval section, on a page of its own
            pdf.ln(2)
            pdf.set_font("DejaVu", "B", HEADING)
            pdf.multi_cell(0, 7, _plain(line[3:]), new_x="LMARGIN", new_y="NEXT")
            pdf.ln(1)
        elif line.startswith("### "):
            pdf.set_font("DejaVu", "B", BODY + 1)
            pdf.multi_cell(0, 5.5, _plain(line[4:]), new_x="LMARGIN", new_y="NEXT")
        elif image := IMAGE.match(line):
            figure = figure_dir / image.group(1)
            if not figure.is_file():
                raise FileNotFoundError(
                    f"PDF report: figure {figure} (from line: {line}) not found"
                )
            pdf.image(str(figure), w=pdf.epw)
            pdf.ln(2)
        elif line.strip() == "":
            pdf.ln(1.5)
        else:
            stripped = line.lstrip(" ")
            indent = (len(line) - len(stripped)) // 2 * 4  # mm per nesting level
            for markdown_box, symbol in CHECKBOXES.items():
                if stripped.startswith(markdown_box):
                    stripped = symbol + stripped[len(markdown_box) :]
            if stripped.startswith("- "):
                stripped = "• " + stripped[2:]
            pdf.set_x(MARGIN + indent)
            _write_rich(pdf, stripped, BODY)
        k += 1
    pdf.output(str(path))
    return path
