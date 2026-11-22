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
# DECISION (director, 2026-11-21): sex is read case-insensitively and normalised to the
# allowed spelling; each normalisation is noted in the report. Other spellings (for
# example "male") stay findings: guessing what they mean would be inventing data.
SEX_SPELLINGS = {value.lower(): value for value in ALLOWED_SEX}


@dataclass
class SampleRecord:
    """One row of the sample sheet.

    row: the line number in the file (the header is row 1).
    sample_id: the sequenced library; must match a VCF column name.
    individual_id: the organism; samples sharing it are declared replicates.
    sampling_group: where or how the sample was collected (a label, not a genetic claim).
    sex, batch: optional; empty string when absent. sex is normalised (see SEX_SPELLINGS).
    sex_as_written: the sex value exactly as it appears in the file.
    """

    row: int
    sample_id: str
    individual_id: str
    sampling_group: str
    sex: str = ""
    batch: str = ""
    sex_as_written: str = ""


@dataclass
class SampleSheet:
    """The rows of a sample sheet and which optional columns it has."""

    records: list[SampleRecord]
    optional_columns: list[str]


@dataclass
class SheetFinding:
    """One sample-sheet problem: what is wrong (problem), where (detail, for people) and
    which samples it concerns (samples, as data; empty when no sample ID applies)."""

    problem: str
    detail: str
    samples: list[str] = field(default_factory=list)


@dataclass
class SheetValidation:
    """The outcome of validating a sample sheet against the VCF.

    findings: every problem found, in a fixed order (see validate_sample_sheet).
    replicates: individual_id -> its samples, for individuals with two or more samples
        in the VCF (declared replicates).
    individuals_per_group: sampling group -> number of distinct individuals that have a
        sample in both the sheet and the VCF.
    too_small_groups: sampling groups with fewer individuals than the minimum group size;
        their HWE and heterozygosity checks are "too small to assess".
    sex_normalised: 'as written -> normalised' -> how many samples in the VCF had their
        sex value normalised.
    sex_counts, batch_counts: how often each value occurs among the samples in the VCF
        (empty when the column is absent).
    """

    findings: list[SheetFinding] = field(default_factory=list)
    replicates: dict[str, list[str]] = field(default_factory=dict)
    individuals_per_group: dict[str, int] = field(default_factory=dict)
    too_small_groups: list[str] = field(default_factory=list)
    expected_groups: list[str] | None = None
    sex_normalised: dict[str, int] = field(default_factory=dict)
    sex_counts: dict[str, int] = field(default_factory=dict)
    batch_counts: dict[str, int] = field(default_factory=dict)


def read_sample_sheet(path: Path) -> SampleSheet:
    """Read the sample sheet and check that the required columns are present.

    Returns every row (one row per sample) and which optional columns the sheet has.
    """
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
            for row in reader:
                row = {key.strip(): (value or "").strip() for key, value in row.items() if key}
                records.append(
                    SampleRecord(
                        row=reader.line_num,  # the line in the file (header = 1)
                        sample_id=row["sample_id"],
                        individual_id=row["individual_id"],
                        sampling_group=row["sampling_group"],
                        sex=SEX_SPELLINGS.get(row.get("sex", "").lower(), row.get("sex", "")),
                        sex_as_written=row.get("sex", ""),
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
    sheet: SampleSheet,
    vcf_samples: list[str],
    min_group_size: int,
    expected_groups: list[str] | None = None,
) -> SheetValidation:
    """Check the sample sheet against the VCF's sample names.

    vcf_samples: the sample names in the VCF header (one per sequenced library).
    min_group_size: threshold T12, counted in individuals.
    expected_groups: the sampling groups that may appear, or None to skip that check.
    Returns the findings, declared replicates, individuals per sampling group and the
    summaries of the optional columns (see SheetValidation).
    """
    result = SheetValidation(expected_groups=expected_groups)
    records = sheet.records
    in_sheet = {r.sample_id for r in records if r.sample_id}
    vcf_set = set(vcf_samples)

    # 1. Samples that are in only one of the two files.
    for name in vcf_samples:
        if name not in in_sheet:
            result.findings.append(SheetFinding("in VCF, not in sample sheet", name, [name]))
    for r in records:
        if r.sample_id and r.sample_id not in vcf_set:
            result.findings.append(
                SheetFinding("in sample sheet, not in VCF", r.sample_id, [r.sample_id])
            )

    # 2. Empty or duplicated identifiers, and empty or invalid optional values.
    counts = Counter(r.sample_id for r in records if r.sample_id)
    for name, n in counts.items():
        if n > 1:
            result.findings.append(SheetFinding("duplicated sample_id", name, [name]))
    for r in records:
        where = r.sample_id or f"row {r.row}"
        about = [r.sample_id] if r.sample_id else []  # the sample, as data
        if not r.sample_id:
            result.findings.append(SheetFinding("empty sample_id", f"row {r.row}"))
        if not r.individual_id:
            result.findings.append(SheetFinding("empty individual_id", where, about))
        if not r.sampling_group:
            result.findings.append(SheetFinding("empty sampling_group", where, about))
        elif expected_groups is not None and r.sampling_group not in expected_groups:
            result.findings.append(
                SheetFinding("unknown sampling group", f"{where}: '{r.sampling_group}'", about)
            )
        if "sex" in sheet.optional_columns:
            if not r.sex:
                result.findings.append(SheetFinding("empty sex", where, about))
            elif r.sex not in ALLOWED_SEX:
                result.findings.append(SheetFinding("invalid sex", f"{where}: '{r.sex}'", about))
        if "batch" in sheet.optional_columns and not r.batch:
            result.findings.append(SheetFinding("empty batch", where, about))

    # Only rows whose sample is in the VCF, once per sample_id (a duplicated row is
    # already a finding above), are used for replicates, group sizes and summaries.
    in_vcf = vcf_set
    analysed = {}
    for r in records:
        if r.sample_id in in_vcf and r.sample_id not in analysed:
            analysed[r.sample_id] = r
    analysed_rows = list(analysed.values())

    # 3. Declared replicates: two or more samples with the same individual_id. Their rows
    # describe one organism, so they must agree on sampling group and sex.
    rows_of: dict[str, list[SampleRecord]] = {}
    for r in analysed_rows:
        if r.individual_id:
            rows_of.setdefault(r.individual_id, []).append(r)
    for individual, rows in rows_of.items():
        if len(rows) < 2:
            continue
        result.replicates[individual] = [r.sample_id for r in rows]
        for column in ("sampling_group", "sex"):
            # Only known values can contradict each other: "unknown" or empty does not.
            values = sorted({getattr(r, column) for r in rows} - {"", "unknown"})
            if len(values) > 1:
                result.findings.append(
                    SheetFinding(
                        "replicate rows disagree",
                        f"{individual}: {column} {', '.join(values)}",
                        [r.sample_id for r in rows],
                    )
                )

    # 4. Group sizes, in individuals with a sample in the VCF. DECISION (director,
    # 2026-11-21): replicates count once, because they are one organism. Every sampling
    # group in the sheet is listed, also when none of its samples is in the VCF (0).
    individuals: dict[str, set[str]] = {
        r.sampling_group: set() for r in records if r.sampling_group
    }
    for r in analysed_rows:
        if r.individual_id and r.sampling_group:
            individuals[r.sampling_group].add(r.individual_id)
    result.individuals_per_group = {g: len(ids) for g, ids in sorted(individuals.items())}
    result.too_small_groups = [
        g for g, n in result.individuals_per_group.items() if n < min_group_size
    ]

    # 5. Summaries of the optional columns, over the analysed samples.
    if "sex" in sheet.optional_columns:
        result.sex_counts = dict(sorted(Counter(r.sex for r in analysed_rows if r.sex).items()))
        normalised = Counter(
            f"{r.sex_as_written} -> {r.sex}"
            for r in analysed_rows
            if r.sex in ALLOWED_SEX and r.sex != r.sex_as_written
        )
        result.sex_normalised = dict(sorted(normalised.items()))
    if "batch" in sheet.optional_columns:
        result.batch_counts = dict(
            sorted(Counter(r.batch for r in analysed_rows if r.batch).items())
        )
    return result


def first_rows(sheet: SampleSheet) -> dict[str, SampleRecord]:
    """sample_id -> its first sheet row. A duplicated row is a sheet finding (section 3);
    variant QC always uses the first, for both the individual and the sampling group."""
    rows: dict[str, SampleRecord] = {}
    for r in sheet.records:
        rows.setdefault(r.sample_id, r)
    return rows
