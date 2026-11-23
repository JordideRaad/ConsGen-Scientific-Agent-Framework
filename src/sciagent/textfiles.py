"""Writing text files with LF line endings on every platform.

`Path.write_text` turns each "\\n" into "\\r\\n" on Windows unless told otherwise, so reports,
configs and records would differ byte for byte between platforms (and their checksums with
them). Every text file in this package is written through `write_text_lf`; a test checks
that `Path.write_text` is used nowhere else (retro, 2026-11-23, approved by the director).
"""

from pathlib import Path


def write_text_lf(path: Path, text: str) -> None:
    """Write `text` to `path` as UTF-8 with LF line endings, replacing any existing file."""
    Path(path).write_text(text, encoding="utf-8", newline="\n")
