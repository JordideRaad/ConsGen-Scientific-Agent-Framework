"""Tests for the QC run seam: run_qc(vcf, sample_sheet, config, out_dir)."""

import gzip
import hashlib
import json
import re

import pytest
from conftest import QC_TEST_CONFIG, TINY_SHEET, TINY_VCF

from sciagent.errors import QcInputError, ToolNotFoundError
from sciagent.qc import run_qc


def test_sample_missingness_known_answer(tiny_inputs, plink2):
    result = run_qc(
        tiny_inputs["vcf"], tiny_inputs["sheet"], tiny_inputs["config"], tiny_inputs["out"]
    )

    # Worked out by hand from TINY_VCF in conftest.py.
    assert result.sample_missingness == {
        "S1": pytest.approx(0.0),
        "S2": pytest.approx(0.25),
        "S3": pytest.approx(0.5),
    }


def test_gzipped_vcf_gives_the_same_missingness(tiny_inputs, plink2):
    gz_path = tiny_inputs["vcf"].with_suffix(".vcf.gz")
    with gzip.open(gz_path, "wt", encoding="utf-8") as handle:
        handle.write(TINY_VCF)

    result = run_qc(gz_path, tiny_inputs["sheet"], tiny_inputs["config"], tiny_inputs["out"])

    assert result.sample_missingness == {
        "S1": pytest.approx(0.0),
        "S2": pytest.approx(0.25),
        "S3": pytest.approx(0.5),
    }


def _config_without(tmp_path, key):
    """Copy the default config with one threshold line removed."""
    lines = QC_TEST_CONFIG.read_text(encoding="utf-8").splitlines()
    kept = [line for line in lines if not line.startswith(f"{key} ")]
    path = tmp_path / "missing_key.toml"
    path.write_text("\n".join(kept), encoding="utf-8")
    return path


def test_config_with_a_missing_threshold_is_refused(tiny_inputs, tmp_path):
    config = _config_without(tmp_path, "min_maf")

    with pytest.raises(QcInputError, match="min_maf"):
        run_qc(tiny_inputs["vcf"], tiny_inputs["sheet"], config, tiny_inputs["out"])


def test_config_with_an_unknown_threshold_is_refused(tiny_inputs, tmp_path):
    # A typo ("min_mfa") must not be ignored silently, or the real threshold would be unset.
    text = QC_TEST_CONFIG.read_text(encoding="utf-8").replace("min_maf =", "min_mfa =")
    config = tmp_path / "typo.toml"
    config.write_text(text, encoding="utf-8")

    with pytest.raises(QcInputError, match="min_mfa"):
        run_qc(tiny_inputs["vcf"], tiny_inputs["sheet"], config, tiny_inputs["out"])


# Planted errors in the VCF. Each replaces one data line of TINY_VCF (header = lines 1-5,
# so the first data line is line 6) and must stop the run with a message naming the line.
FIRST_DATA_LINE = "1\t100\t.\tA\tG\t.\tPASS\t.\tGT:DP:AD\t0/0:10:10,0\t0/1:12:6,6\t1/1:8:0,8"


@pytest.mark.parametrize(
    ("broken_line", "expected_message"),
    [
        # one sample column missing
        ("1\t100\t.\tA\tG\t.\tPASS\t.\tGT:DP:AD\t0/0:10:10,0\t0/1:12:6,6", "line 6.*columns"),
        # POS is not a number
        (
            "1\tabc\t.\tA\tG\t.\tPASS\t.\tGT:DP:AD\t0/0:10:10,0\t0/1:12:6,6\t1/1:8:0,8",
            "line 6.*POS",
        ),
        # half-call: one allele missing
        (
            "1\t100\t.\tA\tG\t.\tPASS\t.\tGT:DP:AD\t0/0:10:10,0\t./1:12:6,6\t1/1:8:0,8",
            "line 6.*half-call",
        ),
    ],
)
def test_malformed_vcf_line_is_refused(tiny_inputs, broken_line, expected_message):
    tiny_inputs["vcf"].write_text(TINY_VCF.replace(FIRST_DATA_LINE, broken_line), encoding="utf-8")

    with pytest.raises(QcInputError, match=expected_message):
        run_qc(tiny_inputs["vcf"], tiny_inputs["sheet"], tiny_inputs["config"], tiny_inputs["out"])


def test_file_without_vcf_header_is_refused(tiny_inputs):
    tiny_inputs["vcf"].write_text("this is not a VCF\n", encoding="utf-8")

    with pytest.raises(QcInputError, match="#CHROM"):
        run_qc(tiny_inputs["vcf"], tiny_inputs["sheet"], tiny_inputs["config"], tiny_inputs["out"])


@pytest.mark.parametrize("column", ["sample_id", "individual_id", "sampling_group"])
def test_sample_sheet_without_a_required_column_is_refused(tiny_inputs, column):
    lines = TINY_SHEET.splitlines()
    header = lines[0].split(",")
    drop = header.index(column)
    rows = [",".join(v for i, v in enumerate(line.split(",")) if i != drop) for line in lines]
    tiny_inputs["sheet"].write_text("\n".join(rows) + "\n", encoding="utf-8")

    with pytest.raises(QcInputError, match=column):
        run_qc(tiny_inputs["vcf"], tiny_inputs["sheet"], tiny_inputs["config"], tiny_inputs["out"])


REPORT_SECTIONS = [
    "1. Summary",
    "2. Inputs and provenance",
    "3. Sample-sheet validation",
    "4. Variant QC",
    "5. Sample flags",
    "6. Population structure (PCA)",  # ticket 17; before relatedness since ticket 19
    "7. Relatedness",
    "8. Analytical choices",
    "9. Limitations",
    "10. Needs director approval",
]


def _sections(report_text):
    """Split a Markdown report into {heading: body} for its '## ' headings."""
    sections, heading = {}, None
    for line in report_text.splitlines():
        if line.startswith("## "):
            heading = line[3:].strip()
            sections[heading] = ""
        elif heading is not None:
            sections[heading] += line + "\n"
    return sections


def test_report_has_the_ten_sections_in_order(tiny_inputs, plink2):
    result = run_qc(
        tiny_inputs["vcf"], tiny_inputs["sheet"], tiny_inputs["config"], tiny_inputs["out"]
    )

    assert result.report_path.parent == tiny_inputs["out"]
    sections = _sections(result.report_path.read_text(encoding="utf-8"))
    assert list(sections) == REPORT_SECTIONS


def test_unimplemented_checks_say_so_and_never_imply_a_pass(tiny_inputs, plink2):
    result = run_qc(
        tiny_inputs["vcf"], tiny_inputs["sheet"], tiny_inputs["config"], tiny_inputs["out"]
    )

    sections = _sections(result.report_path.read_text(encoding="utf-8"))
    # All checks are implemented since ticket 06: no section says otherwise.
    for heading, body in sections.items():
        assert "not yet implemented" not in body.lower(), heading
    # Check only text the report writes itself: input paths (section 2) may contain "pass".
    generated = [
        body for heading, body in sections.items() if heading != "2. Inputs and provenance"
    ]
    assert "pass" not in " ".join(generated).lower()


def test_report_lists_sample_missingness(tiny_inputs, plink2):
    result = run_qc(
        tiny_inputs["vcf"], tiny_inputs["sheet"], tiny_inputs["config"], tiny_inputs["out"]
    )

    section = _sections(result.report_path.read_text(encoding="utf-8"))["4. Variant QC"]
    assert "| S3 | 0.500 |" in section
    assert "| S1 | 0.000 |" in section


def test_report_ends_with_an_approval_section(tiny_inputs, plink2):
    result = run_qc(
        tiny_inputs["vcf"], tiny_inputs["sheet"], tiny_inputs["config"], tiny_inputs["out"]
    )

    section = _sections(result.report_path.read_text(encoding="utf-8"))[
        "10. Needs director approval"
    ]
    assert "Approved by:" in section
    assert "Date:" in section


def _sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def test_provenance_records_inputs_config_versions_and_commit(tiny_inputs, plink2):
    result = run_qc(
        tiny_inputs["vcf"], tiny_inputs["sheet"], tiny_inputs["config"], tiny_inputs["out"]
    )

    assert result.provenance_path.parent == tiny_inputs["out"]
    record = json.loads(result.provenance_path.read_text(encoding="utf-8"))

    inputs = {item["role"]: item for item in record["inputs"]}
    for role, key in [("vcf", "vcf"), ("sample_sheet", "sheet"), ("config", "config")]:
        assert inputs[role]["sha256"] == _sha256(tiny_inputs[key])
    assert record["thresholds"]["min_maf"] == 0.02
    assert record["software"]["python"].count(".") == 2  # for example "3.13.1"
    assert "numpy" in record["software"]["packages"]
    assert "sciagent" in record["software"]["packages"]
    commit = record["git"]["commit"]
    assert commit == "unknown" or re.fullmatch(r"[0-9a-f]{40}", commit)
    assert record["git"]["uncommitted_changes"] in (True, False, "unknown")
    assert record["started"] <= record["finished"]


def test_inputs_are_not_modified_and_output_stays_in_out_dir(tiny_inputs, tmp_path, plink2):
    before = {p: _sha256(p) for p in (tiny_inputs["vcf"], tiny_inputs["sheet"])}
    inputs_listing = sorted(p.name for p in tiny_inputs["vcf"].parent.iterdir())

    run_qc(tiny_inputs["vcf"], tiny_inputs["sheet"], tiny_inputs["config"], tiny_inputs["out"])

    assert {p: _sha256(p) for p in before} == before
    assert sorted(p.name for p in tiny_inputs["vcf"].parent.iterdir()) == inputs_listing
    assert sorted(p.name for p in tmp_path.iterdir()) == ["inputs", "out"]


# --- Fixes from the ticket 01 review ---------------------------------------------------


def test_vcf_without_data_lines_is_refused(tiny_inputs):
    header_only = "".join(line + "\n" for line in TINY_VCF.splitlines() if line.startswith("#"))
    tiny_inputs["vcf"].write_text(header_only, encoding="utf-8")

    with pytest.raises(QcInputError, match="no data lines"):
        run_qc(tiny_inputs["vcf"], tiny_inputs["sheet"], tiny_inputs["config"], tiny_inputs["out"])


def test_allele_index_too_large_is_refused(tiny_inputs):
    # Allele numbers are stored in a small integer type; a value that does not fit must stop
    # the run rather than silently wrap around.
    broken = FIRST_DATA_LINE.replace("1/1:8:0,8", "0/200:8:0,8")
    tiny_inputs["vcf"].write_text(TINY_VCF.replace(FIRST_DATA_LINE, broken), encoding="utf-8")

    with pytest.raises(QcInputError, match="line 6.*allele"):
        run_qc(tiny_inputs["vcf"], tiny_inputs["sheet"], tiny_inputs["config"], tiny_inputs["out"])


def test_config_with_an_unknown_section_is_refused(tiny_inputs, tmp_path):
    text = QC_TEST_CONFIG.read_text(encoding="utf-8") + "\n[threshold_extra]\nmin_maf = 0.5\n"
    config = tmp_path / "extra_section.toml"
    config.write_text(text, encoding="utf-8")

    with pytest.raises(QcInputError, match="threshold_extra"):
        run_qc(tiny_inputs["vcf"], tiny_inputs["sheet"], config, tiny_inputs["out"])


def test_result_lists_the_checks_that_did_not_run(tiny_inputs, plink2):
    result = run_qc(
        tiny_inputs["vcf"], tiny_inputs["sheet"], tiny_inputs["config"], tiny_inputs["out"]
    )

    assert "relatedness" not in result.checks_not_run  # implemented in ticket 06
    assert "variant QC" not in result.checks_not_run  # implemented in ticket 04
    assert "missingness" not in result.checks_not_run


def test_provenance_file_is_named_after_its_report(tiny_inputs, plink2):
    result = run_qc(
        tiny_inputs["vcf"], tiny_inputs["sheet"], tiny_inputs["config"], tiny_inputs["out"]
    )

    assert result.provenance_path.name == result.report_path.stem + ".provenance.json"


def test_git_state_is_unknown_when_git_cannot_run(tiny_inputs, tmp_path, monkeypatch, plink2):
    # With an empty PATH, git cannot be found: provenance must say "unknown", not "clean".
    monkeypatch.setenv("PATH", str(tmp_path))

    result = run_qc(
        tiny_inputs["vcf"], tiny_inputs["sheet"], tiny_inputs["config"], tiny_inputs["out"]
    )

    record = json.loads(result.provenance_path.read_text(encoding="utf-8"))
    assert record["git"] == {"commit": "unknown", "uncommitted_changes": "unknown"}


# --- Fixes from the bug review -----------------------------------------------------------


def test_duplicate_sample_names_in_vcf_header_are_refused(tiny_inputs):
    text = TINY_VCF.replace("\tS1\tS2\tS3\n", "\tS1\tS2\tS1\n")
    tiny_inputs["vcf"].write_text(text, encoding="utf-8")

    with pytest.raises(QcInputError, match="S1"):
        run_qc(tiny_inputs["vcf"], tiny_inputs["sheet"], tiny_inputs["config"], tiny_inputs["out"])


def test_second_chrom_header_is_refused(tiny_inputs):
    header_line = next(line for line in TINY_VCF.splitlines() if line.startswith("#CHROM"))
    tiny_inputs["vcf"].write_text(TINY_VCF + header_line + "\n", encoding="utf-8")

    with pytest.raises(QcInputError, match="second #CHROM"):
        run_qc(tiny_inputs["vcf"], tiny_inputs["sheet"], tiny_inputs["config"], tiny_inputs["out"])


def test_genotype_pointing_to_a_missing_allele_is_refused(tiny_inputs):
    # The site has one ALT allele (G), so allele number 3 does not exist.
    broken = FIRST_DATA_LINE.replace("1/1:8:0,8", "0/3:8:0,8")
    tiny_inputs["vcf"].write_text(TINY_VCF.replace(FIRST_DATA_LINE, broken), encoding="utf-8")

    with pytest.raises(QcInputError, match="line 6.*allele 3"):
        run_qc(tiny_inputs["vcf"], tiny_inputs["sheet"], tiny_inputs["config"], tiny_inputs["out"])


def test_truncated_gzip_vcf_gives_an_input_error(tiny_inputs):
    gz_path = tiny_inputs["vcf"].with_suffix(".vcf.gz")
    full = gzip.compress(TINY_VCF.encode("utf-8"))
    gz_path.write_bytes(full[: len(full) // 2])

    with pytest.raises(QcInputError, match="tiny.vcf.gz"):
        run_qc(gz_path, tiny_inputs["sheet"], tiny_inputs["config"], tiny_inputs["out"])


def test_sample_sheet_that_is_not_utf8_gives_an_input_error(tiny_inputs):
    latin1_sheet = TINY_SHEET.replace("north", "nörth").encode("latin-1")
    tiny_inputs["sheet"].write_bytes(latin1_sheet)

    with pytest.raises(QcInputError, match="UTF-8"):
        run_qc(tiny_inputs["vcf"], tiny_inputs["sheet"], tiny_inputs["config"], tiny_inputs["out"])


@pytest.mark.parametrize(
    ("key", "bad_value"),
    [
        ("min_site_call_rate", "90"),  # a share must be between 0 and 1
        ("min_maf", "nan"),  # not a number
        ("min_genotype_depth", "-1"),  # a depth cannot be negative
        ("min_group_size", "0"),  # a group needs at least one sample
    ],
)
def test_threshold_outside_its_possible_range_is_refused(tiny_inputs, tmp_path, key, bad_value):
    lines = QC_TEST_CONFIG.read_text(encoding="utf-8").splitlines()
    lines = [f"{key} = {bad_value}" if line.startswith(f"{key} ") else line for line in lines]
    config = tmp_path / "bad_value.toml"
    config.write_text("\n".join(lines), encoding="utf-8")

    with pytest.raises(QcInputError, match=key):
        run_qc(tiny_inputs["vcf"], tiny_inputs["sheet"], config, tiny_inputs["out"])


def test_two_runs_into_the_same_folder_keep_both_reports(tiny_inputs, plink2):
    args = (tiny_inputs["vcf"], tiny_inputs["sheet"], tiny_inputs["config"], tiny_inputs["out"])
    first = run_qc(*args)
    second = run_qc(*args)

    assert first.report_path != second.report_path
    assert first.report_path.exists() and first.provenance_path.exists()


def test_sample_name_with_a_pipe_does_not_break_the_report_table(tiny_inputs, plink2):
    tiny_inputs["vcf"].write_text(TINY_VCF.replace("\tS3\n", "\tpop|S3\n"), encoding="utf-8")

    result = run_qc(
        tiny_inputs["vcf"], tiny_inputs["sheet"], tiny_inputs["config"], tiny_inputs["out"]
    )

    section = _sections(result.report_path.read_text(encoding="utf-8"))["4. Variant QC"]
    assert "| pop\\|S3 | 0.500 |" in section


# --- Ticket 02: PLINK 2 ------------------------------------------------------------------


def test_provenance_records_the_plink2_build(tiny_inputs, plink2):
    result = run_qc(
        tiny_inputs["vcf"], tiny_inputs["sheet"], tiny_inputs["config"], tiny_inputs["out"]
    )

    record = json.loads(result.provenance_path.read_text(encoding="utf-8"))
    tool = record["software"]["tools"]["plink2"]
    assert tool["version"].startswith("PLINK v2")
    assert tool["path"] == str(plink2.resolve())
    assert tool["sha256"] == _sha256(plink2)


def test_missing_plink2_stops_the_run_and_says_where_it_looked(tiny_inputs, tmp_path, monkeypatch):
    monkeypatch.setenv("PLINK2", str(tmp_path / "no_such_plink2.exe"))

    with pytest.raises(ToolNotFoundError) as caught:
        run_qc(tiny_inputs["vcf"], tiny_inputs["sheet"], tiny_inputs["config"], tiny_inputs["out"])

    message = str(caught.value)
    assert "no_such_plink2.exe" in message
    for place in ["PLINK2", "tools", "PATH", "tools/README.md"]:
        assert place in message
    assert not tiny_inputs["out"].exists()  # stopped before writing anything


def test_plink2_that_cannot_be_executed_gives_a_tool_error(tiny_inputs, tmp_path, monkeypatch):
    not_a_program = tmp_path / "plink2.exe"
    not_a_program.write_text("this is a text file, not a program", encoding="utf-8")
    monkeypatch.setenv("PLINK2", str(not_a_program))

    with pytest.raises(ToolNotFoundError, match="cannot be run"):
        run_qc(tiny_inputs["vcf"], tiny_inputs["sheet"], tiny_inputs["config"], tiny_inputs["out"])
    assert not tiny_inputs["out"].exists()


def test_a_sample_sheet_key_that_is_not_a_section_is_refused(tiny_inputs, tmp_path):
    config = tmp_path / "bad_section.toml"
    config.write_text(
        "sample_sheet = 5\n" + QC_TEST_CONFIG.read_text(encoding="utf-8"), encoding="utf-8"
    )

    with pytest.raises(QcInputError, match="sample_sheet"):
        run_qc(tiny_inputs["vcf"], tiny_inputs["sheet"], config, tiny_inputs["out"])
