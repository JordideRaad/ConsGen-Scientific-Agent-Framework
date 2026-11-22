"""Command line (DECISION G-Q22): `sciagent qc --vcf ... --samples ... --config ... --out ...`
`sciagent eval --config ...` and `sciagent sensitivity --config ...`."""

import argparse
import sys
from pathlib import Path

from sciagent.errors import QcInputError, SimConfigError, ToolNotFoundError, ToolRunError
from sciagent.evaluate import run_eval
from sciagent.qc import run_qc
from sciagent.sensitivity import run_sensitivity

EXIT_INPUT_ERROR = 2
EXIT_TOOL_ERROR = 3


def build_parser() -> argparse.ArgumentParser:
    """Define the commands and their options."""
    parser = argparse.ArgumentParser(prog="sciagent", description="Scientific Agent Framework")
    commands = parser.add_subparsers(dest="command", required=True)

    qc = commands.add_parser("qc", help="run QC on a VCF and its sample sheet")
    qc.add_argument("--vcf", type=Path, required=True, help="VCF file (plain or gzipped)")
    qc.add_argument("--samples", type=Path, required=True, help="sample sheet (CSV)")
    qc.add_argument("--config", type=Path, required=True, help="QC thresholds (TOML)")
    qc.add_argument("--out", type=Path, required=True, help="output folder")

    evaluation = commands.add_parser("eval", help="run the eval suite (simulated planted errors)")
    evaluation.add_argument("--config", type=Path, required=True, help="eval config (TOML)")

    sensitivity = commands.add_parser(
        "sensitivity", help="re-run the eval with one threshold changed at a time"
    )
    sensitivity.add_argument("--config", type=Path, required=True, help="sensitivity config (TOML)")
    return parser


def main(argv: list[str] | None = None) -> int:
    """Run the command given on the command line; return the exit code (0 = success,
    2 = a problem with the inputs, 3 = a missing or failing tool; both explained on stderr)."""
    args = build_parser().parse_args(argv)
    try:
        if args.command == "qc":
            result = run_qc(args.vcf, args.samples, args.config, args.out)
            print(f"report: {result.report_path}")
            print(f"provenance: {result.provenance_path}")
        elif args.command == "eval":
            evaluation = run_eval(args.config)
            print(f"summary: {evaluation.summary_md}")
            print(f"details: {evaluation.summary_json}")
        elif args.command == "sensitivity":
            analysis = run_sensitivity(args.config)
            print(f"summary: {analysis.summary_md}")
            print(f"details: {analysis.summary_json}")
    except (QcInputError, SimConfigError) as error:
        # Input problems are expected: show the message, not a Python traceback.
        print(f"error: {error}", file=sys.stderr)
        return EXIT_INPUT_ERROR
    except (ToolNotFoundError, ToolRunError) as error:
        # A missing or failing external tool (PLINK 2): a set-up problem, not the data.
        print(f"error: {error}", file=sys.stderr)
        return EXIT_TOOL_ERROR
    return 0
