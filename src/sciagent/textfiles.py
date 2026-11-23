"""Writing text files with LF line endings on every platform.

`Path.write_text` turns each "\\n" into "\\r\\n" on Windows unless told otherwise, so reports,
configs and records would differ byte for byte between platforms (and their checksums with
them). Whole text files are written through `write_text_lf`; files written line by line use
`open(..., newline="\\n")`. One exception: the sample sheet CSV keeps the csv module's CRLF
row ending (STANDARD: RFC 4180), opened with `newline=""`. A test checks that `src/` uses
`Path.write_text` nowhere else and opens no text file for writing without an explicit
`newline=` (retro, 2026-11-23, approved by the director).
"""

from pathlib import Path


def write_text_lf(path: Path, text: str) -> None:
    """Write `text` to `path` as UTF-8 with LF line endings, replacing any existing file."""
    Path(path).write_text(text, encoding="utf-8", newline="\n")
