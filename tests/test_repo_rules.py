"""Mechanical repository rules, checked by tests instead of by a reviewer (retro,
2026-11-23, approved by the director).

1. Text output uses LF line endings on every platform. Python writes CRLF on Windows
   unless told otherwise, so whole files are written through one helper,
   `sciagent.textfiles.write_text_lf`, and any text file opened for writing states its
   `newline=` (LF; or "" for the sample sheet CSV, whose CRLF rows follow RFC 4180).
2. Every ticket's status line uses one of the agreed values (tickets/slice1/README.md).
"""

import re
from pathlib import Path

import numpy as np
from conftest import QC_TEST_CONFIG, hwe_genotypes, write_dataset

REPO = Path(__file__).resolve().parents[1]


def test_text_files_are_written_only_through_the_lf_helper():
    helper = REPO / "src" / "sciagent" / "textfiles.py"
    offenders = [
        f"{path.relative_to(REPO)}:{number}"
        for path in sorted((REPO / "src").rglob("*.py"))
        if path != helper
        for number, line in enumerate(path.read_text(encoding="utf-8").splitlines(), start=1)
        if ".write_text(" in line
    ]
    assert helper.is_file()
    assert offenders == [], "use write_text_lf instead of Path.write_text: " + ", ".join(offenders)


OPEN_FOR_WRITING = re.compile(r"""open\([^)]*["'][wa]t?["']""")


def test_every_text_file_opened_for_writing_states_its_line_ending():
    offenders = [
        f"{path.relative_to(REPO)}:{number}"
        for path in sorted((REPO / "src").rglob("*.py"))
        for number, line in enumerate(path.read_text(encoding="utf-8").splitlines(), start=1)
        if OPEN_FOR_WRITING.search(line) and "newline=" not in line
    ]
    assert offenders == [], "open(..., 'w') needs newline='\\n': " + ", ".join(offenders)


def test_a_qc_run_writes_its_report_and_provenance_with_lf(tmp_path, plink2):
    from sciagent.qc import run_qc

    rng = np.random.default_rng(23)
    vcf, sheet = write_dataset(tmp_path, [("g", 20)], hwe_genotypes(rng, 20, 30, 0.3, 0.7))

    result = run_qc(vcf, sheet, QC_TEST_CONFIG, tmp_path / "out")

    for path in (result.report_path, result.provenance_path):
        assert b"\r\n" not in path.read_bytes(), path


STATUS = re.compile(
    r"^\*\*Status:\*\* (ready-for-agent|in-progress|"
    r"done \(approved by the director, \d{4}-\d{2}-\d{2}\))$"
)


def test_every_ticket_status_is_one_of_the_agreed_values():
    tickets = sorted((REPO / "tickets").rglob("[0-9][0-9]-*.md"))
    assert tickets
    for ticket in tickets:
        lines = [x for x in ticket.read_text(encoding="utf-8").splitlines() if "**Status:**" in x]
        assert len(lines) == 1, f"{ticket.name}: one status line expected"
        assert STATUS.match(lines[0]), f"{ticket.name}: unknown status {lines[0]!r}"
