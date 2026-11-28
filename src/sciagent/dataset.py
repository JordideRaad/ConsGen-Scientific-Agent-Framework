"""The dataset file: what is known about a dataset's origin, as labelled limitations
(ticket 30, D3).

DECISION (director, 2026-11-28, ticket 30): facts about a dataset that the QC cannot see in
the VCF (for example that its authors already filtered it, or that its sex chromosomes cannot
be identified) live in a separate dataset file, passed with `sciagent qc --dataset`. The
report lists them in its limitations section; the provenance record lists the file.

Format (TOML):

    [dataset]
    name = "Baer's Pochard ddRAD (Chaille et al. 2024)"

    [[limitation]]
    label = "DECISION"      # DECISION, STANDARD, ASSUMPTION or PARAMETER (CLAUDE.md rule 2)
    text = "..."
"""

import tomllib
from dataclasses import dataclass
from pathlib import Path

from sciagent.errors import QcInputError

LABELS = ["DECISION", "STANDARD", "ASSUMPTION", "PARAMETER"]


@dataclass
class Limitation:
    """One labelled limitation of the dataset."""

    label: str
    text: str


@dataclass
class DatasetInfo:
    """The dataset file: its path, the dataset's name and its limitations."""

    path: Path
    name: str
    limitations: list[Limitation]


def _text(value: object, where: str) -> str:
    """A non-empty piece of text, or an input error naming where it was expected."""
    if not isinstance(value, str):
        raise QcInputError(f"{where} must be text, got {value!r}")
    if not value.strip():
        raise QcInputError(f"{where} is empty")
    return value.strip()


def load_dataset(path: Path) -> DatasetInfo:
    """Read and check a dataset file. Every problem is an input error that names the file."""
    try:
        with open(path, "rb") as handle:
            raw = tomllib.load(handle)
    except FileNotFoundError:
        raise QcInputError(f"dataset file not found: {path}") from None
    except OSError as error:
        raise QcInputError(f"dataset file {path} cannot be read: {error}") from None
    except tomllib.TOMLDecodeError as error:
        raise QcInputError(f"dataset file {path} is not valid TOML: {error}") from None

    unknown = sorted(set(raw) - {"dataset", "limitation"})
    if unknown:
        raise QcInputError(
            f"dataset file {path}: unknown sections {', '.join(unknown)}; "
            "allowed: [dataset] and [[limitation]]"
        )
    table = raw.get("dataset", {})
    if not isinstance(table, dict) or set(table) - {"name"}:
        raise QcInputError(f"dataset file {path}: [dataset] takes only a name")
    name = _text(table.get("name", path.stem), f"dataset file {path}: [dataset] name")

    entries = raw.get("limitation", [])
    if not isinstance(entries, list):
        raise QcInputError(f"dataset file {path}: limitations must be [[limitation]] tables")
    limitations = []
    for number, entry in enumerate(entries, start=1):
        where = f"dataset file {path}: limitation {number}"
        if not isinstance(entry, dict):
            raise QcInputError(f"{where} must be a [[limitation]] table")
        keys = sorted(set(entry) - {"label", "text"})
        if keys:
            raise QcInputError(f"{where}: unknown keys {', '.join(keys)}; allowed: label, text")
        label = _text(entry.get("label"), f"{where} label")
        if label not in LABELS:
            raise QcInputError(f"{where}: label {label!r} is not one of {', '.join(LABELS)}")
        limitations.append(Limitation(label, _text(entry.get("text"), f"{where} text")))
    return DatasetInfo(path, name, limitations)
