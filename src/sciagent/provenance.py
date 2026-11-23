"""Record where a result came from (CLAUDE.md rule 9): input files with checksums, the
thresholds, software versions and the git commit of this code."""

import hashlib
import json
import platform
import subprocess
from datetime import UTC, datetime
from importlib import metadata
from pathlib import Path

from sciagent.textfiles import write_text_lf

# Python packages whose versions can change a result (external tools are passed in).
PACKAGES = ["sciagent", "numpy", "msprime", "tskit", "matplotlib", "fpdf2"]


def now() -> str:
    """The current time in UTC, as an ISO 8601 string (sorts correctly as text)."""
    return datetime.now(UTC).isoformat(timespec="seconds")


def sha256(path: Path) -> str:
    """SHA-256 checksum of a file, read in chunks so large VCFs do not fill memory."""
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _package_versions() -> dict[str, str]:
    versions = {}
    for name in PACKAGES:
        try:
            versions[name] = metadata.version(name)
        except metadata.PackageNotFoundError:
            versions[name] = "not installed"
    return versions


def git_state() -> dict[str, object]:
    """The commit of the code that ran, and whether it had uncommitted changes.

    Looks in the folder of this source file, so it reports the code's repository even
    when the QC run is started from somewhere else. "unknown" if git is not available.
    """
    code_dir = Path(__file__).resolve().parent

    def git(*args: str) -> str:
        return subprocess.run(
            ["git", "-C", str(code_dir), *args], capture_output=True, text=True, check=True
        ).stdout.strip()

    try:
        return {
            "commit": git("rev-parse", "HEAD"),
            "uncommitted_changes": git("status", "--porcelain") != "",
        }
    except (OSError, subprocess.CalledProcessError):
        # Not checked, so not claimed: "unknown" rather than False.
        return {"commit": "unknown", "uncommitted_changes": "unknown"}


def write_provenance(
    path: Path,
    inputs: dict[str, Path],
    thresholds: dict[str, float | int],
    tools: dict[str, dict[str, str]],
    started: str,
    outputs: dict[str, Path] | None = None,
    chromosome_selection: dict | None = None,
    pca: dict | None = None,
    pdf_error: str | None = None,
) -> Path:
    """Write the provenance record as JSON and return its path.

    inputs: role (for example "vcf") -> file path.
    tools: external tools used, by name, each with version, path and sha256.
    started: when the run started (from now()).
    outputs: result files written by the run (role -> path), recorded with checksums.
    chromosome_selection: the include and exclude lists and their counts (ticket 16).
    pca: the PCA's settings, outcome and PLINK 2 commands (ticket 17), or None when off.
    pdf_error: why the PDF report could not be written (ticket 18), or None.
    """
    record = {
        "inputs": [
            {"role": role, "path": str(file.resolve()), "sha256": sha256(file)}
            for role, file in inputs.items()
        ],
        "outputs": [
            {"role": role, "path": str(file.resolve()), "sha256": sha256(file)}
            for role, file in (outputs or {}).items()
        ],
        "thresholds": thresholds,
        "chromosome_selection": chromosome_selection,
        "pca": pca,
        "pdf_error": pdf_error,
        "software": {
            "python": platform.python_version(),
            "packages": _package_versions(),
            "tools": tools,
        },
        "git": git_state(),
        "started": started,
        "finished": now(),
    }
    write_text_lf(path, json.dumps(record, indent=2))
    return path
