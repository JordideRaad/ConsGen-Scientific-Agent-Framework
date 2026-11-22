"""Ticket 03: sample-sheet validation, tested through the QC run seam."""

import pytest
from conftest import TINY_SHEET

from sciagent.qc import run_qc

HEADER = "sample_id,individual_id,sampling_group,sex,batch\n"


def _run(tiny_inputs, sheet_text):
    tiny_inputs["sheet"].write_text(sheet_text, encoding="utf-8")
    return run_qc(
        tiny_inputs["vcf"], tiny_inputs["sheet"], tiny_inputs["config"], tiny_inputs["out"]
    )


def _section_3(result):
    text = result.report_path.read_text(encoding="utf-8")
    return text.split("## 3. Sample-sheet validation")[1].split("## 4.")[0]


def test_clean_sheet_has_no_findings(tiny_inputs, plink2):
    result = _run(tiny_inputs, TINY_SHEET)

    assert result.sample_sheet.findings == []
    assert result.sample_sheet.replicates == {}
    assert "No problems found" in _section_3(result)


@pytest.mark.parametrize(
    ("sheet_text", "problem", "detail"),
    [
        # S3 is in the VCF but has no row in the sheet.
        (
            HEADER + "S1,I1,north,F,plate1\nS2,I2,north,M,plate1\n",
            "in VCF, not in sample sheet",
            "S3",
        ),
        # S4 has a row but no VCF column.
        (TINY_SHEET + "S4,I4,south,F,plate2\n", "in sample sheet, not in VCF", "S4"),
        (TINY_SHEET + ",I9,south,F,plate2\n", "empty sample_id", "row 5"),
        (TINY_SHEET + "S1,I1,north,F,plate1\n", "duplicated sample_id", "S1"),
        (TINY_SHEET.replace("S2,I2,", "S2,,"), "empty individual_id", "S2"),
        (TINY_SHEET.replace("S2,I2,north,", "S2,I2,,"), "empty sampling_group", "S2"),
        (TINY_SHEET.replace("S2,I2,north,M,", "S2,I2,north,X,"), "invalid sex", "S2: 'X'"),
        (TINY_SHEET.replace("S2,I2,north,M,", "S2,I2,north,,"), "empty sex", "S2"),
        (TINY_SHEET.replace("S2,I2,north,M,plate1", "S2,I2,north,M,"), "empty batch", "S2"),
    ],
)
def test_each_sheet_problem_is_found_and_named(tiny_inputs, plink2, sheet_text, problem, detail):
    result = _run(tiny_inputs, sheet_text)

    found = [(f.problem, f.detail) for f in result.sample_sheet.findings]
    assert (problem, detail) in found
    assert problem in _section_3(result)


def test_samples_sharing_an_individual_are_declared_replicates(tiny_inputs, plink2):
    # S3 is a second library from individual I1.
    result = _run(tiny_inputs, TINY_SHEET.replace("S3,I3,south", "S3,I1,north"))

    assert result.sample_sheet.replicates == {"I1": ["S1", "S3"]}
    assert result.sample_sheet.findings == []
    assert "I1: S1, S3" in _section_3(result)


def test_optional_columns_may_be_absent(tiny_inputs, plink2):
    sheet = "sample_id,individual_id,sampling_group\nS1,I1,north\nS2,I2,north\nS3,I3,south\n"

    result = _run(tiny_inputs, sheet)

    assert result.sample_sheet.findings == []


def test_small_sampling_groups_are_too_small_to_assess(tiny_inputs, plink2):
    # Default T12 = 5: "north" has 2 individuals and "south" 1, so both are too small.
    result = _run(tiny_inputs, TINY_SHEET)

    assert result.sample_sheet.individuals_per_group == {"north": 2, "south": 1}
    assert result.sample_sheet.too_small_groups == ["north", "south"]
    assert "too small to assess" in _section_3(result)


def test_group_size_counts_individuals_not_samples(tiny_inputs, plink2, tmp_path):
    # With T12 = 2, "north" has three samples but only two individuals (S1 and S3 are
    # replicates of I1), so it is just large enough.
    config = tmp_path / "t12_is_2.toml"
    text = tiny_inputs["config"].read_text(encoding="utf-8")
    config.write_text(text.replace("min_group_size = 5", "min_group_size = 2"), encoding="utf-8")
    sheet = HEADER + "S1,I1,north,F,p1\nS2,I2,north,M,p1\nS3,I1,north,F,p2\n"
    tiny_inputs["sheet"].write_text(sheet, encoding="utf-8")

    result = run_qc(tiny_inputs["vcf"], tiny_inputs["sheet"], config, tiny_inputs["out"])

    assert result.sample_sheet.individuals_per_group == {"north": 2}
    assert result.sample_sheet.too_small_groups == []


def test_sex_and_batch_are_summarised(tiny_inputs, plink2):
    result = _run(tiny_inputs, TINY_SHEET)

    assert result.sample_sheet.sex_counts == {"F": 1, "M": 1, "unknown": 1}
    assert result.sample_sheet.batch_counts == {"plate1": 2, "plate2": 1}


# --- Fixes from the ticket 03 reviews ------------------------------------------------------


def test_a_duplicated_row_is_not_a_replicate(tiny_inputs, plink2):
    result = _run(tiny_inputs, TINY_SHEET + "S1,I1,north,F,plate1\n")

    assert result.sample_sheet.replicates == {}


def test_replicates_only_include_samples_in_the_vcf(tiny_inputs, plink2):
    # S4 is declared as a second library of I1, but has no VCF column: nothing to compare.
    result = _run(tiny_inputs, TINY_SHEET + "S4,I1,north,F,plate2\n")

    assert result.sample_sheet.replicates == {}


def test_row_numbers_are_the_lines_in_the_file(tiny_inputs, plink2):
    # A blank line after the header: the empty sample_id is on line 6 of the file.
    sheet = HEADER + "\n" + TINY_SHEET.split("\n", 1)[1] + ",I9,south,F,plate2\n"

    result = _run(tiny_inputs, sheet)

    assert ("empty sample_id", "row 6") in [
        (f.problem, f.detail) for f in result.sample_sheet.findings
    ]


@pytest.mark.parametrize(
    ("sheet_text", "detail"),
    [
        # S3 is declared as I1 (like S1) but in another sampling group.
        (
            TINY_SHEET.replace("S3,I3,south,unknown", "S3,I1,south,F"),
            "I1: sampling_group north, south",
        ),
        # S3 is declared as I1 (like S1, sex F) but with another sex.
        (TINY_SHEET.replace("S3,I3,south,unknown", "S3,I1,north,M"), "I1: sex F, M"),
    ],
)
def test_replicate_rows_that_disagree_are_a_finding(tiny_inputs, plink2, sheet_text, detail):
    result = _run(tiny_inputs, sheet_text)

    found = [(f.problem, f.detail) for f in result.sample_sheet.findings]
    assert ("replicate rows disagree", detail) in found


def test_a_group_with_no_samples_in_the_vcf_is_listed_with_zero_individuals(tiny_inputs, plink2):
    result = _run(tiny_inputs, TINY_SHEET + "S8,I8,east,F,plate2\n")

    assert result.sample_sheet.individuals_per_group["east"] == 0
    assert "east" in result.sample_sheet.too_small_groups


def test_one_finding_is_reported_in_the_singular(tiny_inputs, plink2):
    result = _run(tiny_inputs, TINY_SHEET.replace("S2,I2,north,M,", "S2,I2,north,X,"))

    assert "**1 problem found.**" in _section_3(result)


# --- Sex spelling (DECISION, director, 2026-11-21) -----------------------------------------


def test_sex_is_read_case_insensitively_and_normalised_with_a_note(tiny_inputs, plink2):
    sheet = (
        TINY_SHEET.replace(",F,", ",f,").replace(",M,", ", m ,").replace(",unknown,", ",UNKNOWN,")
    )

    result = _run(tiny_inputs, sheet)

    assert result.sample_sheet.findings == []
    assert result.sample_sheet.sex_counts == {"F": 1, "M": 1, "unknown": 1}
    assert result.sample_sheet.sex_normalised == {"f -> F": 1, "m -> M": 1, "UNKNOWN -> unknown": 1}
    assert "3 sex values were normalised" in _section_3(result)


def test_other_sex_spellings_are_still_invalid(tiny_inputs, plink2):
    result = _run(tiny_inputs, TINY_SHEET.replace(",M,", ",male,"))

    assert ("invalid sex", "S2: 'male'") in [
        (f.problem, f.detail) for f in result.sample_sheet.findings
    ]


# --- Unknown sampling group (director decision 2026-11-21, used by ticket 09) --------------


def test_a_group_not_in_the_expected_list_is_a_finding(tiny_inputs, plink2, tmp_path):
    config = tmp_path / "expected_groups.toml"
    text = tiny_inputs["config"].read_text(encoding="utf-8")
    config.write_text(
        text + '\n[sample_sheet]\nexpected_sampling_groups = ["north"]\n', encoding="utf-8"
    )
    tiny_inputs["sheet"].write_text(TINY_SHEET, encoding="utf-8")

    result = run_qc(tiny_inputs["vcf"], tiny_inputs["sheet"], config, tiny_inputs["out"])

    found = [(f.problem, f.detail) for f in result.sample_sheet.findings]
    assert ("unknown sampling group", "S3: 'south'") in found


def test_without_an_expected_list_the_report_says_the_check_did_not_run(tiny_inputs, plink2):
    result = _run(tiny_inputs, TINY_SHEET)

    assert "expected sampling groups: not checked" in _section_3(result).lower()


@pytest.mark.xfail(
    strict=True, reason="ticket 11 review fix: structured samples not implemented yet"
)
def test_a_sheet_finding_names_its_samples_as_data(tiny_inputs, plink2):
    # The eval scores findings by sample: the sample is a field, not only part of the text.
    result = _run(tiny_inputs, HEADER + "S1,I1,north,F,plate1\nS2,I2,north,M,plate1\n")

    findings = result.sample_sheet.findings
    (finding,) = [f for f in findings if f.problem == "in VCF, not in sample sheet"]
    assert finding.samples == ["S3"]
