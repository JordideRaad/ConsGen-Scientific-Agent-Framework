"""Read and validate the sample sheet: the CSV that links each sample (VCF column) to an
individual and a sampling group (glossary: Sample, Individual, Replicate, Sampling group;
DECISION G-Q11).

Reading stops only when the sheet cannot be used at all (missing file, missing required
column). Every other problem is a finding: it is reported, and the director decides.
"""

import csv
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path

from sciagent.errors import QcInputError

REQUIRED_COLUMNS = ["sample_id", "individual_id", "sampling_group"]
OPTIONAL_COLUMNS = ["sex", "batch"]
ALLOWED_SEX = ["M", "F", "unknown"]  # DECISION G-Q11


@dataclass
class SampleRecord:
    """One row of the sample sheet.

    row: the line number in the file (the header is row 1).
    sample_id: the sequenced library; must match a VCF column name.
    individual_id: the organism; samples sharing it are declared replicates.
    sampling_group: where or how the sample was collected (a label, not a genetic claim).
    sex, batch: optional; empty string when absent.
    """

    row: int
    sample_id: str
    individual_id: str
    sampling_group: str
    sex: str = ""
    batch: str = ""


@dataclass
class SampleSheet:
    """The rows of a sample sheet and which optional columns it has."""

    records: list[SampleRecord]
    optional_columns: list[str]


@dataclass
class SheetFinding:
    """One sample-sheet problem: what is wrong (problem) and where (detail)."""

    problem: str
    detail: str


@dataclass
class SheetValidation:
    """The outcome of validating a sample sheet against the VCF.

    findings: every problem found, in a fixed order (see validate_sample_sheet).
    replicates: individual_id -> its samples, for individuals with two or more samples
        (declared replicates).
    individuals_per_group: sampling group -> number of distinct individuals that have a
        sample in both the sheet and the VCF.
    too_small_groups: sampling groups with fewer individuals than the minimum group size;
        their HWE and heterozygosity checks are "too small to assess".
    sex_counts, batch_counts: how often each value occurs (empty when the column is absent).
    """

    findings: list[SheetFinding] = field(default_factory=list)
    replicates: dict[str, list[str]] = field(default_factory=dict)
    individuals_per_group: dict[str, int] = field(default_factory=dict)
    too_small_groups: list[str] = field(default_factory=list)
    sex_counts: dict[str, int] = field(default_factory=dict)
    batch_counts: dict[str, int] = field(default_factory=dict)


def read_sample_sheet(path: Path) -> SampleSheet:
    """Read the sample sheet and check that the required columns are present."""
    try:
        # utf-8-sig also accepts the invisible byte-order mark that Excel adds to CSV files.
        with open(path, encoding="utf-8-sig", newline="") as handle:
            reader = csv.DictReader(handle)
            columns = [name.strip() for name in (reader.fieldnames or [])]
            missing = [name for name in REQUIRED_COLUMNS if name not in columns]
            if missing:
                raise QcInputError(
                    f"sample sheet {path} is missing required columns: {', '.join(missing)}. "
                    f"Required: {', '.join(REQUIRED_COLUMNS)}; optional: "
                    f"{', '.join(OPTIONAL_COLUMNS)}."
                )
            records = []
            for row_number, row in enumerate(reader, start=2):  # row 1 is the header
                row = {key.strip(): (value or "").strip() for key, value in row.items() if key}
                records.append(
                    SampleRecord(
                        row=row_number,
                        sample_id=row["sample_id"],
                        individual_id=row["individual_id"],
                        sampling_group=row["sampling_group"],
                        sex=row.get("sex", ""),
                        batch=row.get("batch", ""),
                    )
                )
    except FileNotFoundError:
        raise QcInputError(f"sample sheet not found: {path}") from None
    except UnicodeDecodeError:
        raise QcInputError(
            f"sample sheet {path} is not UTF-8 text. In Excel, save it as "
            "'CSV UTF-8 (comma delimited)'."
        ) from None
    except OSError as error:
        raise QcInputError(f"sample sheet {path} cannot be read: {error}") from None
    return SampleSheet(records, [c for c in OPTIONAL_COLUMNS if c in columns])


def validate_sample_sheet(
    sheet: SampleSheet, vcf_samples: list[str], min_group_size: int
) -> SheetValidation:
    """Check the sample sheet against the VCF's sample names.

    min_group_size: threshold T12, counted in individuals.
    """
    result = SheetValidation()
    records = sheet.records
    in_sheet = {r.sample_id for r in records if r.sample_id}

    # 1. Samples that are in only one of the two files.
    for name in vcf_samples:
        if name not in in_sheet:
            result.findings.append(SheetFinding("in VCF, not in sample sheet", name))
    for r in records:
        if r.sample_id and r.sample_id not in vcf_samples:
            result.findings.append(SheetFinding("in sample sheet, not in VCF", r.sample_id))

    # 2. Empty or duplicated identifiers, and empty or invalid optional values.
    counts = Counter(r.sample_id for r in records if r.sample_id)
    for name, n in counts.items():
        if n > 1:
            result.findings.append(SheetFinding("duplicated sample_id", name))
    for r in records:
        where = r.sample_id or f"row {r.row}"
        if not r.sample_id:
            result.findings.append(SheetFinding("empty sample_id", f"row {r.row}"))
        if not r.individual_id:
            result.findings.append(SheetFinding("empty individual_id", where))
        if not r.sampling_group:
            result.findings.append(SheetFinding("empty sampling_group", where))
        if "sex" in sheet.optional_columns:
            if not r.sex:
                result.findings.append(SheetFinding("empty sex", where))
            elif r.sex not in ALLOWED_SEX:
                result.findings.append(SheetFinding("invalid sex", f"{where}: '{r.sex}'"))
        if "batch" in sheet.optional_columns and not r.batch:
            result.findings.append(SheetFinding("empty batch", where))

    # 3. Declared replicates: two or more samples with the same individual_id.
    samples_of: dict[str, list[str]] = {}
    for r in records:
        if r.sample_id and r.individual_id:
            samples_of.setdefault(r.individual_id, []).append(r.sample_id)
    result.replicates = {ind: names for ind, names in samples_of.items() if len(names) > 1}

    # 4. Group sizes, in individuals that have a sample in both files. ASSUMPTION (to be
    # confirmed by the director): replicates count once, because they are one organism.
    individuals: dict[str, set[str]] = {}
    for r in records:
        if r.sample_id in vcf_samples and r.individual_id and r.sampling_group:
            individuals.setdefault(r.sampling_group, set()).add(r.individual_id)
    result.individuals_per_group = {g: len(ids) for g, ids in sorted(individuals.items())}
    result.too_small_groups = [
        g for g, n in result.individuals_per_group.items() if n < min_group_size
    ]

    # 5. Summaries of the optional columns.
    if "sex" in sheet.optional_columns:
        result.sex_counts = dict(sorted(Counter(r.sex for r in records if r.sex).items()))
    if "batch" in sheet.optional_columns:
        result.batch_counts = dict(sorted(Counter(r.batch for r in records if r.batch).items()))
    return result
