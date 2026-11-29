"""Command line (DECISION G-Q22): `sciagent qc --vcf ... --samples ... --config ... --out ...`
`sciagent eval --config ...`, `sciagent sensitivity --config ...`,
`sciagent simulate --seed ... --out ...`, `sciagent check <tool> ...` and
`sciagent mcp --root ...` (ticket 27)."""

import argparse
import json
import sys
from pathlib import Path

from sciagent import reviewtext
from sciagent.errors import QcInputError, SimConfigError, ToolNotFoundError, ToolRunError
from sciagent.evaluate import run_eval
from sciagent.published_kinship import (
    agreement_text,
    check_out_file,
    compare_published_kinship,
    write_agreement,
)
from sciagent.qc import run_qc
from sciagent.sensitivity import run_sensitivity
from sciagent.simulate import simulate

CHECK_DESCRIPTION = """Read-only reviewer tools for a finished QC report (ticket 21).
They print sample IDs, sampling groups and per-animal statistics.
The AI reviewer uses them on simulated and public data only.
For your own data, run them locally and read the output yourself
(CLAUDE.md rule 6; DECISION, director, 2026-11-24)."""

MCP_DESCRIPTION = """Serve the read-only reviewer tools to an LLM client over MCP (stdio).
Their output goes to the LLM, so every --root must hold simulated and public data only
(CLAUDE.md rule 6; DECISION, director, 2026-11-24). The report and every file its
provenance record names must lie inside a --root (ticket 27)."""

EXIT_INPUT_ERROR = 2
EXIT_TOOL_ERROR = 3


def build_parser() -> argparse.ArgumentParser:
    """Define the commands and their options."""
    parser = argparse.ArgumentParser(
        prog="sciagent", description="Scientific Agent Framework for Conservation Genetics"
    )
    commands = parser.add_subparsers(dest="command", required=True)

    qc = commands.add_parser("qc", help="run QC on a VCF and its sample sheet")
    qc.add_argument("--vcf", type=Path, required=True, help="VCF file (plain or gzipped)")
    qc.add_argument("--samples", type=Path, required=True, help="sample sheet (CSV)")
    qc.add_argument("--config", type=Path, required=True, help="QC thresholds (TOML)")
    qc.add_argument("--out", type=Path, required=True, help="output folder")
    qc.add_argument(
        "--dataset", type=Path, help="optional dataset file: its limitations go in the report"
    )

    evaluation = commands.add_parser("eval", help="run the eval suite (simulated planted errors)")
    evaluation.add_argument("--config", type=Path, required=True, help="eval config (TOML)")

    sensitivity = commands.add_parser(
        "sensitivity", help="re-run the eval with one threshold changed at a time"
    )
    sensitivity.add_argument("--config", type=Path, required=True, help="sensitivity config (TOML)")

    # Read-only reviewer tools (ticket 21). Their output names samples and groups, so the AI
    # reviewer runs them on simulated and public data only (DECISION, director, 2026-11-24).
    check = commands.add_parser(
        "check",
        help="read-only reviewer tools for a finished QC report",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        description=CHECK_DESCRIPTION,
    )
    tools = check.add_subparsers(dest="tool", required=True)
    stats = tools.add_parser(
        "stats",
        description=CHECK_DESCRIPTION,
        formatter_class=argparse.RawDescriptionHelpFormatter,
        help="missingness, H_O and F_HOM at a stricter depth",
    )
    stats.add_argument("--report", type=Path, required=True, help="the report's .md file")
    stats.add_argument("--min-dp", type=int, required=True, help="genotype depth mask (>= T1)")
    overlap = tools.add_parser(
        "overlap",
        description=CHECK_DESCRIPTION,
        formatter_class=argparse.RawDescriptionHelpFormatter,
        help="the shared sites behind a pair's kinship",
    )
    overlap.add_argument("--report", type=Path, required=True, help="the report's .md file")
    overlap.add_argument("--a", required=True, help="first sample")
    overlap.add_argument("--b", required=True, help="second sample")
    summary = tools.add_parser(
        "summary",
        description=CHECK_DESCRIPTION,
        formatter_class=argparse.RawDescriptionHelpFormatter,
        help="missingness and depth per sheet column value",
    )
    summary.add_argument("--report", type=Path, required=True, help="the report's .md file")
    summary.add_argument("--column", default="batch", help="sample-sheet column (default batch)")
    prov = tools.add_parser(
        "provenance",
        description=CHECK_DESCRIPTION,
        formatter_class=argparse.RawDescriptionHelpFormatter,
        help="compare the provenance record with the files",
    )
    prov.add_argument("--report", type=Path, required=True, help="the report's .md file")
    # Ticket 31: agreement with a published kinship matrix. CLI only, not in the MCP server.
    kinship = tools.add_parser(
        "kinship",
        description=CHECK_DESCRIPTION,
        formatter_class=argparse.RawDescriptionHelpFormatter,
        help="agreement of the report's kinships with a published kinship matrix",
    )
    kinship.add_argument("--report", type=Path, required=True, help="the report's .md file")
    kinship.add_argument(
        "--published", type=Path, required=True, help="published matrix (IDs, then N x N)"
    )
    kinship.add_argument(
        "--out", type=Path, help="also write the result and provenance to this new JSON file"
    )

    # The read-only MCP server over the reviewer tools (ticket 27; DECISIONS, director,
    # 2026-11-28): stdio only, and every report must lie inside --root.
    mcp_cmd = commands.add_parser(
        "mcp",
        help="serve the reviewer tools to an LLM client over MCP (stdio, read-only)",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        description=MCP_DESCRIPTION,
    )
    mcp_cmd.add_argument(
        "--root",
        type=Path,
        action="append",
        required=True,
        help="a folder the tools may read (repeat for the report, data and config folders)",
    )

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


def _run_check(args: argparse.Namespace) -> None:
    """Run one reviewer tool and print its compact summary (the same text the MCP server
    returns, ticket 27)."""
    if args.tool == "stats":
        print(reviewtext.stats_text(args.report, args.min_dp))
    elif args.tool == "overlap":
        print(reviewtext.overlap_text(args.report, args.a, args.b))
    elif args.tool == "summary":
        print(reviewtext.summary_text(args.report, args.column))
    elif args.tool == "provenance":
        print(reviewtext.provenance_text(args.report))
    elif args.tool == "kinship":
        if args.out is not None:
            check_out_file(args.out)  # before the comparison, so a bad name costs no work
        agreement = compare_published_kinship(args.report, args.published)
        if args.out is not None:
            write_agreement(agreement, args.out)
        print(agreement_text(agreement))
        if args.out is not None:
            print(f"record: {args.out}")


def main(argv: list[str] | None = None) -> int:
    """Run the command given on the command line; return the exit code (0 = success,
    2 = a problem with the inputs, 3 = a missing or failing tool; both explained on stderr)."""
    args = build_parser().parse_args(argv)
    try:
        if args.command == "qc":
            result = run_qc(args.vcf, args.samples, args.config, args.out, dataset=args.dataset)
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
        elif args.command == "check":
            _run_check(args)
        elif args.command == "mcp":
            for root in args.root:
                if not root.is_dir():
                    raise QcInputError(f"--root {root} is not a folder")
            # Imported here so the other commands do not load the MCP package.
            from sciagent.mcpserver import build_server

            build_server(args.root).run()  # stdio: the client starts and stops the server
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
