"""plink2_version: retried when PLINK 2 fails to start, remembered per binary, and asked
again when the binary changes. A small fake 'plink2' stands in for PLINK 2, so these tests
need no real PLINK 2."""

import os
import sys

import pytest

from sciagent.plink import PlinkError, plink2_version

FAKE_PLINK = """
import sys
counter = sys.argv[1]
fail_first = int(sys.argv[2])
with open(counter, "a") as f:
    f.write("x\\n")
calls = len(open(counter).read().split())
if calls <= fail_first:
    sys.exit(3)
print("PLINK v2.0.0-fake")
"""


def fake_plink(folder, fail_first: int):
    """A fake PLINK 2 that fails `fail_first` times, then prints a version. Every call is
    counted in calls.txt. The logic is the Python script above; on Windows a batch file
    starts it (a .cmd file can be run like a program), elsewhere a shell script does."""
    counter = folder / "calls.txt"
    counter.write_text("", encoding="utf-8")
    script = folder / "fake_plink.py"
    script.write_text(FAKE_PLINK, encoding="utf-8")
    start = f'"{sys.executable}" "{script}" "{counter}" {fail_first}'
    if os.name == "nt":
        binary = folder / "plink2.cmd"
        binary.write_text(f"@{start}\r\n", encoding="utf-8")
    else:
        binary = folder / "plink2"
        binary.write_text(f"#!/bin/sh\nexec {start}\n", encoding="utf-8")
        binary.chmod(0o755)
    return binary, counter


def calls(counter) -> int:
    return len(counter.read_text(encoding="utf-8").split())


def test_a_failed_start_is_retried(tmp_path):
    binary, counter = fake_plink(tmp_path, fail_first=2)

    assert plink2_version(binary) == "PLINK v2.0.0-fake"
    assert calls(counter) == 3


def test_a_lasting_failure_is_reported_after_three_attempts(tmp_path):
    binary, counter = fake_plink(tmp_path, fail_first=99)

    with pytest.raises(PlinkError, match="3 attempts"):
        plink2_version(binary)
    assert calls(counter) == 3


def test_the_version_is_remembered_until_the_binary_changes(tmp_path):
    binary, counter = fake_plink(tmp_path, fail_first=0)

    plink2_version(binary)
    plink2_version(binary)
    assert calls(counter) == 1  # remembered
    binary.write_text(binary.read_text(encoding="utf-8") + "\n", encoding="utf-8")  # "upgraded"
    plink2_version(binary)
    assert calls(counter) == 2  # asked again
