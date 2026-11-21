"""Command line: `sciagent qc --vcf ... --samples ... --config ... --out ...` (DECISION G-Q22)."""

import argparse
import sys
from pathlib import Path

from sciagent.errors import QcInputError
from sciagent.qc import run_qc

EXIT_INPUT_ERROR = 2


def build_parser() -> argparse.ArgumentParser:
    """Define the commands and their options."""
    parser = argparse.ArgumentParser(prog="sciagent", description="Scientific Agent Framework")
    commands = parser.add_subparsers(dest="command", required=True)

    qc = commands.add_parser("qc", help="run QC on a VCF and its sample sheet")
    qc.add_argument("--vcf", type=Path, required=True, help="VCF file (plain or gzipped)")
    qc.add_argument("--samples", type=Path, required=True, help="sample sheet (CSV)")
    qc.add_argument("--config", type=Path, required=True, help="QC thresholds (TOML)")
    qc.add_argument("--out", type=Path, required=True, help="output folder")
    return parser


def main(argv: list[str] | None = None) -> int:
    """Run the command given on the command line; return the exit code (0 = success,
    2 = a problem with the inputs, explained on stderr)."""
    args = build_parser().parse_args(argv)
    if args.command == "qc":
        try:
            result = run_qc(args.vcf, args.samples, args.config, args.out)
        except QcInputError as error:
            # Input problems are expected: show the message, not a Python traceback.
            print(f"error: {error}", file=sys.stderr)
            return EXIT_INPUT_ERROR
        print(f"report: {result.report_path}")
        print(f"provenance: {result.provenance_path}")
    return 0
