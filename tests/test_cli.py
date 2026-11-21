"""Smoke tests for the `sciagent qc` command (a thin wrapper around run_qc)."""

import subprocess
import sys


def _run_cli(*args):
    return subprocess.run(
        [sys.executable, "-m", "sciagent", *map(str, args)], capture_output=True, text=True
    )


def test_qc_command_writes_report_and_provenance(tiny_inputs, plink2):
    done = _run_cli(
        "qc",
        "--vcf",
        tiny_inputs["vcf"],
        "--samples",
        tiny_inputs["sheet"],
        "--config",
        tiny_inputs["config"],
        "--out",
        tiny_inputs["out"],
    )

    assert done.returncode == 0, done.stderr
    assert len(list(tiny_inputs["out"].glob("qc_tiny_*.provenance.json"))) == 1
    assert len(list(tiny_inputs["out"].glob("qc_tiny_*.md"))) == 1


def test_qc_command_reports_input_errors_without_a_traceback(tiny_inputs, tmp_path):
    done = _run_cli(
        "qc",
        "--vcf",
        tmp_path / "does_not_exist.vcf",
        "--samples",
        tiny_inputs["sheet"],
        "--config",
        tiny_inputs["config"],
        "--out",
        tiny_inputs["out"],
    )

    assert done.returncode == 2
    assert "does_not_exist.vcf" in done.stderr
    assert "Traceback" not in done.stderr


def test_qc_command_reports_a_missing_tool_with_exit_code_3(tiny_inputs, tmp_path, monkeypatch):
    monkeypatch.setenv("PLINK2", str(tmp_path / "no_such_plink2.exe"))

    done = _run_cli(
        "qc",
        "--vcf",
        tiny_inputs["vcf"],
        "--samples",
        tiny_inputs["sheet"],
        "--config",
        tiny_inputs["config"],
        "--out",
        tiny_inputs["out"],
    )

    assert done.returncode == 3
    assert "PLINK 2" in done.stderr
    assert "Traceback" not in done.stderr
