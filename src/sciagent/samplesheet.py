"""Read the sample sheet: the CSV that links each sample (VCF column) to an individual
and a sampling group (glossary: Sample, Individual, Sampling group; DECISION G-Q11)."""

import csv
from dataclasses import dataclass
from pathlib import Path

from sciagent.errors import QcInputError

REQUIRED_COLUMNS = ["sample_id", "individual_id", "sampling_group"]
OPTIONAL_COLUMNS = ["sex", "batch"]


@dataclass
class SampleRecord:
    """One row of the sample sheet.

    sample_id: the sequenced library; must match a VCF column name.
    individual_id: the organism; samples sharing it are declared replicates.
    sampling_group: where or how the sample was collected (a label, not a genetic claim).
    sex, batch: optional; empty string when absent.
    """

    sample_id: str
    individual_id: str
    sampling_group: str
    sex: str = ""
    batch: str = ""


def read_sample_sheet(path: Path) -> list[SampleRecord]:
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
            for row in reader:
                row = {key.strip(): (value or "").strip() for key, value in row.items() if key}
                records.append(
                    SampleRecord(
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
    return records
