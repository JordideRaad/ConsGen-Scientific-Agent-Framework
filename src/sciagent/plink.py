"""Find and run PLINK 2 (ADR 0001: the native Windows PLINK 2 binary does the statistics).

Lookup order (DECISION G-Q19): the PLINK2 environment variable, then the project's
tools/plink2 folder, then plink2 on PATH.
"""

import functools
import os
import shutil
import subprocess
from pathlib import Path

from sciagent.errors import ToolNotFoundError, ToolRunError
from sciagent.textfiles import write_text_lf

# src/sciagent/plink.py -> repository root. This holds for the editable install the README
# uses (pip install -e .); a regular install would need PLINK2 or PATH instead.
REPO_ROOT = Path(__file__).resolve().parents[2]
TOOLS_BINARY = REPO_ROOT / "tools" / "plink2" / ("plink2.exe" if os.name == "nt" else "plink2")
LOG_LINES_IN_ERROR = 15  # how much of the PLINK 2 log to quote when it fails


class PlinkError(ToolRunError):
    """PLINK 2 ran but stopped with an error."""


def find_plink2() -> Path:
    """Return the path of the PLINK 2 binary, or raise ToolNotFoundError saying where we looked."""
    from_env = os.environ.get("PLINK2")
    if from_env:
        # An explicit setting that is wrong is an error, not a reason to look elsewhere.
        if Path(from_env).is_file():
            return Path(from_env)
        problem = (
            f"the PLINK2 environment variable points to {from_env}, but there is no file there"
        )
    elif TOOLS_BINARY.is_file():
        return TOOLS_BINARY
    elif (on_path := shutil.which("plink2")) is not None:
        return Path(on_path)
    else:
        problem = "PLINK 2 was not found"
    raise ToolNotFoundError(
        f"PLINK 2 is required but {problem}. Places checked, in order: "
        f"1) the PLINK2 environment variable, 2) the tools folder ({TOOLS_BINARY}), "
        "3) plink2 on PATH. To install it, follow tools/README.md."
    )


def _start(command: list[str], timeout: float | None = None) -> subprocess.CompletedProcess:
    """Run a PLINK 2 command; a file that is not a working program gives ToolNotFoundError.

    PLINK 2 never reads input, so it gets none (stdin=DEVNULL): a Windows console program
    that inherits a terminal's input can otherwise block (seen in git hooks under Git Bash).
    timeout: seconds before a stuck PLINK 2 is stopped (None = no limit).
    """
    try:
        return subprocess.run(
            command, capture_output=True, text=True, stdin=subprocess.DEVNULL, timeout=timeout
        )
    except subprocess.TimeoutExpired:
        raise PlinkError(
            f"PLINK 2 did not finish within {timeout} s: {' '.join(command)}"
        ) from None
    except OSError as error:
        raise ToolNotFoundError(
            f"PLINK 2 at {command[0]} cannot be run ({error}). Check that it is the Windows "
            "64-bit plink2.exe from tools/README.md."
        ) from None


def _memory_limits() -> list[str]:
    """PLINK 2 reserves half the machine's RAM by default, even for --version.
    SCIAGENT_PLINK_MEMORY_MB caps it, for example when many PLINK 2 runs happen at once
    (parallel tests); unset = PLINK 2's default."""
    memory = os.environ.get("SCIAGENT_PLINK_MEMORY_MB")
    return ["--memory", memory, "--threads", "1"] if memory else []


VERSION_ATTEMPTS = 3  # tries before giving up on a PLINK 2 that fails to start
START_UP_CRASH = 3221225477  # Windows exit code 0xC0000005 (access violation)


def plink2_version(binary: Path) -> str:
    """The build string PLINK 2 reports, for example 'PLINK v2.0.0-b.1.4 64-bit (7 Nov 2026)'.

    Remembered per binary for the rest of the process, and asked again when the file
    changes (an upgraded PLINK 2 at the same path), so provenance never shows a stale build.
    """
    stat = Path(binary).stat()
    return _version_of(str(binary), stat.st_mtime_ns, stat.st_size)


@functools.cache
def _version_of(binary: str, modified: int, size: int) -> str:
    """Ask PLINK 2 for its version (cached on path, modification time and size).

    The Windows PLINK 2 beta build occasionally crashes (exit code 0xC0000005) or hangs when
    it starts while many other PLINK 2 runs start too (seen in parallel tests), so a failed
    or stuck attempt is retried; every attempt is checked, and a lasting failure is reported.
    """
    problems = []
    for _ in range(VERSION_ATTEMPTS):
        try:
            # --version answers at once; 30 s means something is wrong, not a slow dataset.
            result = _start([binary, "--version", *_memory_limits()], timeout=30)
        except PlinkError as error:  # it did not finish in time
            problems.append(str(error))
            continue
        if result.returncode == 0:
            return result.stdout.strip()
        # PLINK 2 writes its error messages to standard output, not to standard error.
        message = (result.stdout or result.stderr).strip()
        problems.append(f"exit code {result.returncode}: {message}")
    raise PlinkError(
        f"PLINK 2 at {binary} did not report a version in {VERSION_ATTEMPTS} attempts: "
        + "; ".join(problems)
    )


def run_plink2(args: list[str], out_prefix: Path) -> Path:
    """Run PLINK 2 with `args`, writing its output files to `out_prefix`.* .

    Returns the path of the PLINK 2 log. If PLINK 2 fails, raises PlinkError quoting the
    last lines of its log, which is where PLINK 2 explains what went wrong.
    """
    binary = find_plink2()
    log_path = Path(f"{out_prefix}.log")
    # Remove a log left by an earlier run, so an error never quotes the wrong log.
    log_path.unlink(missing_ok=True)
    command = [str(binary), *args, *_memory_limits(), "--out", str(out_prefix)]
    for _ in range(VERSION_ATTEMPTS):
        result = _start(command)
        # Only the start-up crash of the Windows beta build is retried (see _version_of);
        # an analysis is deterministic, so running it again gives the same result.
        if result.returncode != START_UP_CRASH:
            break
    if result.returncode != 0:
        log = log_path.read_text(encoding="utf-8", errors="replace") if log_path.exists() else ""
        tail = "\n".join(
            (log or result.stdout or result.stderr).strip().splitlines()[-LOG_LINES_IN_ERROR:]
        )
        raise PlinkError(
            f"PLINK 2 failed (exit code {result.returncode}) running: {' '.join(args)}\n"
            f"Last lines of its log ({log_path}):\n{tail}"
        )
    return log_path


def read_plink_table(path: Path) -> list[dict[str, str]]:
    """Read a tab-separated PLINK 2 report (its header line starts with '#')."""
    lines = path.read_text(encoding="utf-8").splitlines()
    header = lines[0].lstrip("#").split("\t")
    return [dict(zip(header, line.split("\t"), strict=True)) for line in lines[1:]]


def plink_number(text: str) -> float:
    """A number from a PLINK 2 report, or NaN for values such as 'NA' (no data)."""
    try:
        return float(text)
    except ValueError:
        return float("nan")


def write_keep_file(path: Path, samples: list[str]) -> Path:
    """Write a PLINK 2 --keep file: the sample names (IIDs) to use, one per line."""
    write_text_lf(path, "#IID\n" + "".join(f"{s}\n" for s in samples))
    return path
