"""Command line (DECISION G-Q22): `sciagent qc --vcf ... --samples ... --config ... --out ...`
`sciagent eval --config ...`, `sciagent sensitivity --config ...` and
`sciagent simulate --seed ... --out ...`."""

import argparse
import json
import sys
from pathlib import Path

from sciagent.errors import QcInputError, SimConfigError, ToolNotFoundError, ToolRunError
from sciagent.evaluate import run_eval
from sciagent.qc import run_qc
from sciagent.sensitivity import run_sensitivity
from sciagent.simulate import simulate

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

    # A clean dataset for a first `sciagent qc` run (DECISION, director, 2026-11-23).
    simulate_cmd = commands.add_parser(
        "simulate", help="simulate one dataset (clean with the default config)"
    )
    simulate_cmd.add_argument("--seed", type=int, required=True, help="random seed")
    simulate_cmd.add_argument("--out", type=Path, required=True, help="output folder")
    simulate_cmd.add_argument(
        "--config",
        type=Path,
        default=Path("config/sim_default.toml"),
        help="simulation config (TOML); default: the eval's, config/sim_default.toml",
    )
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
            if result.pdf_path:
                print(f"pdf: {result.pdf_path}")
            elif result.pdf_error:
                print(f"pdf: not written ({result.pdf_error})", file=sys.stderr)
        elif args.command == "eval":
            evaluation = run_eval(args.config)
            print(f"summary: {evaluation.summary_md}")
            print(f"details: {evaluation.summary_json}")
        elif args.command == "sensitivity":
            analysis = run_sensitivity(args.config)
            print(f"summary: {analysis.summary_md}")
            print(f"details: {analysis.summary_json}")
        elif args.command == "simulate":
            # Never replace an existing dataset (raw data is read-only, CLAUDE.md rule 7).
            if args.out.exists() and not args.out.is_dir():
                raise QcInputError(f"output {args.out} is a file, not a folder")
            if args.out.is_dir() and any(args.out.iterdir()):
                raise QcInputError(f"output folder {args.out} is not empty; choose a new folder")
            if args.seed < 0:
                raise QcInputError(f"seed {args.seed}: a seed must be 0 or more")
            dataset = simulate(args.config, args.seed, args.out)
            planted = json.loads(dataset.truth.read_text(encoding="utf-8"))["planted_errors"]
            print(f"vcf: {dataset.vcf}")
            print(f"samples: {dataset.sample_sheet}")
            print(f"truth: {dataset.truth}")
            # The default config plants nothing; another config may (say so, never silently).
            print(f"planted errors: {len(planted) if planted else 'none'}")
    except (QcInputError, SimConfigError) as error:
        # Input problems are expected: show the message, not a Python traceback.
        print(f"error: {error}", file=sys.stderr)
        return EXIT_INPUT_ERROR
    except (ToolNotFoundError, ToolRunError) as error:
        # A missing or failing external tool (PLINK 2): a set-up problem, not the data.
        print(f"error: {error}", file=sys.stderr)
        return EXIT_TOOL_ERROR
    return 0
