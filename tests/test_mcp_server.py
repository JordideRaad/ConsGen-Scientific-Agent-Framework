"""Contract tests for the read-only MCP server over the reviewer tools (ticket 27).

No LLM is involved: the tests talk to the server through the MCP SDK's in-process client,
exactly as an LLM client would over stdio, and check what comes back.
"""

import asyncio
import json
from pathlib import Path

import numpy as np
import pytest
from conftest import QC_TEST_CONFIG, hwe_genotypes, write_dataset
from test_reviewer_tools import _folder_checksums, report_with_shallow_hets

from sciagent.qc import run_qc

CONFIG_ROOT = Path(QC_TEST_CONFIG).parent
TOOLS = {"report_summary", "check_stats", "check_overlap", "check_summary", "check_provenance"}


def _server(root, *more_roots):
    """The server with `root` and the test config's folder as allowed roots (the reports'
    provenance records name that config as an input), unless other roots are given."""
    import sciagent.mcpserver as mcpserver

    return mcpserver.build_server([root, *more_roots] if more_roots else [root, CONFIG_ROOT])


def _ask(server, request):
    """Run one client request (`list_tools` or a tool call) against the server."""
    from mcp import Client

    async def go():
        async with Client(server) as client:
            if request == "list_tools":
                return await client.list_tools()
            name, arguments = request
            return await client.call_tool(name, arguments)

    return asyncio.run(go())


def _text(result) -> str:
    return "".join(block.text for block in result.content)


def test_the_server_lists_exactly_the_five_read_only_tools(tmp_path):
    tools = _ask(_server(tmp_path), "list_tools").tools

    assert {t.name for t in tools} == TOOLS
    for tool in tools:
        assert tool.annotations.read_only_hint is True, tool.name
        assert tool.annotations.destructive_hint is False, tool.name
        assert "simulated and public data only" in tool.description, tool.name


def test_each_check_tool_gives_the_same_text_as_the_command_line(tmp_path, plink2, capsys):
    from sciagent.cli import main

    report = str(report_with_shallow_hets(tmp_path).report_path)
    server = _server(tmp_path)
    cases = [
        ("check_stats", {"report": report, "min_dp": 10}, ["stats", "--min-dp", "10"]),
        (
            "check_overlap",
            {"report": report, "sample_a": "g1", "sample_b": "g2"},
            ["overlap", "--a", "g1", "--b", "g2"],
        ),
        ("check_summary", {"report": report, "column": "batch"}, ["summary", "--column", "batch"]),
        ("check_provenance", {"report": report}, ["provenance"]),
    ]
    for tool, arguments, cli_args in cases:
        result = _ask(server, (tool, arguments))
        assert main(["check", cli_args[0], "--report", report, *cli_args[1:]]) == 0
        printed = capsys.readouterr().out

        assert not result.is_error, _text(result)
        assert _text(result).strip() == printed.strip(), tool


def test_qc_writes_a_summary_file_that_matches_the_run(tmp_path, plink2):
    """Known answer: the summary file's counts and IDs are the QC result's own flags, its open
    items are the section 8 ASSUMPTION and PARAMETER lines, and provenance records it."""
    result = report_with_shallow_hets(tmp_path)
    summary_path = result.report_path.with_name(result.report_path.stem + ".summary.json")
    summary = json.loads(summary_path.read_text(encoding="utf-8"))
    record = json.loads(result.provenance_path.read_text(encoding="utf-8"))
    lines = result.report_path.read_text(encoding="utf-8").splitlines()

    assert summary["samples"] == len(result.sample_missingness)
    for flag in result.sample_checks.flags:
        assert flag.sample in summary["sample_checks"][flag.check]["samples"]
    for check, entry in summary["sample_checks"].items():
        assert entry["flags"] == sum(f.check == check for f in result.sample_checks.flags)
    for flag in result.pair_checks.flags:
        pair = {"a": flag.sample_a, "b": flag.sample_b, "kind": flag.kind}
        assert pair in summary["pair_checks"][flag.check]["pairs"]
    for check, entry in summary["pair_checks"].items():
        assert entry["flags"] == sum(f.check == check for f in result.pair_checks.flags)
    start = next(i for i, line in enumerate(lines) if line.endswith("Analytical choices"))
    end = next(i for i in range(start + 1, len(lines)) if lines[i].startswith("## "))
    labelled = [
        line for line in lines[start + 1 : end] if "ASSUMPTION" in line or "PARAMETER" in line
    ]
    assert labelled and [item["text"] for item in summary["open_items"]] == labelled
    assert all(item["label"] for item in summary["open_items"])
    assert summary["approval"] == "pending"
    assert summary["provenance"] == result.provenance_path.name
    assert summary_path.name in [Path(o["path"]).name for o in record["outputs"]]


def test_report_summary_gives_the_counts_flags_open_items_and_provenance_path(tmp_path, plink2):
    result = report_with_shallow_hets(tmp_path)
    summary_path = result.report_path.with_name(result.report_path.stem + ".summary.json")
    summary = json.loads(summary_path.read_text(encoding="utf-8"))

    request = ("report_summary", {"report": str(result.report_path)})
    text = _text(_ask(_server(tmp_path), request))

    assert f"samples: {summary['samples']}" in text
    for check, entry in {**summary["sample_checks"], **summary["pair_checks"]}.items():
        assert f"{check}: {entry['flags']}" in text
    for item in summary["open_items"]:
        assert f"[{item['label']}] {item['text'].removeprefix('- ')}" in text
    for item in summary["not_assessed"]:
        assert item in text
    assert "approval: pending" in text
    assert str(result.provenance_path.resolve()) in text
    assert len(text.splitlines()) < 60  # compact (CLAUDE.md rule 13)


def test_open_items_carry_their_leading_label():
    """Known answer: a settled DECISION with an open part is told apart from an open item
    (DECISION, director, 2026-11-28)."""
    from sciagent.report import open_label

    assert open_label("- ASSUMPTION: x") == "ASSUMPTION"
    assert open_label("- PARAMETER (DECISION, director, 2026-11-22): x") == "PARAMETER"
    assert open_label("- DECISION (director): LD pruning; PARAMETER values") == (
        "DECISION, with PARAMETER part"
    )
    assert open_label("- DECISION: a (ASSUMPTION); b (PARAMETER)") == (
        "DECISION, with ASSUMPTION and PARAMETER parts"
    )
    assert open_label("- T12 counts the tested individuals (PARAMETER)") == (
        "no leading label, with PARAMETER part"
    )


def test_checks_not_assessed_are_listed_not_shown_as_no_flags(tmp_path, plink2):
    """Planted error: a sampling group below T12 (3 < 5 individuals) and a run without PCA.
    Neither may look like a check that ran and found nothing (CODING_STANDARDS #3)."""
    rng = np.random.default_rng(27)
    genotypes = hwe_genotypes(rng, 23, 300, 0.2, 0.8)
    chroms = [f"c{i + 1}" for i in range(300)]
    vcf, sheet = write_dataset(tmp_path, [("g", 20), ("t", 3)], genotypes, chroms=chroms)
    result = run_qc(vcf, sheet, QC_TEST_CONFIG, tmp_path / "out", pca=False, pdf=False)
    summary_path = result.report_path.with_name(result.report_path.stem + ".summary.json")
    summary = json.loads(summary_path.read_text(encoding="utf-8"))

    assert "PCA: switched off for this run" in summary["not_assessed"]
    assert (
        "heterozygosity outliers, group t: fewer than T12 individuals" in (summary["not_assessed"])
    )
    text = _text(_ask(_server(tmp_path), ("report_summary", {"report": str(result.report_path)})))
    assert "group t: fewer than T12 individuals" in text


def test_a_report_without_a_summary_file_is_told_to_rerun_qc(tmp_path, plink2):
    """Planted error: a report written before ticket 27 has no summary file."""
    result = report_with_shallow_hets(tmp_path)
    result.report_path.with_name(result.report_path.stem + ".summary.json").unlink()

    request = ("report_summary", {"report": str(result.report_path)})
    answer = _ask(_server(tmp_path), request)

    assert answer.is_error
    assert "summary" in _text(answer) and "sciagent qc" in _text(answer)


def test_a_report_outside_the_root_is_refused_and_names_the_root(tmp_path, plink2):
    report = report_with_shallow_hets(tmp_path).report_path
    allowed = tmp_path / "allowed"
    allowed.mkdir()
    server = _server(allowed)
    sneaky = allowed / ".." / report.relative_to(tmp_path)  # resolves outside the root

    for path in (report, sneaky):
        for tool in TOOLS:
            arguments = {"report": str(path)}
            if tool == "check_stats":
                arguments["min_dp"] = 10
            if tool == "check_overlap":
                arguments |= {"sample_a": "g1", "sample_b": "g2"}
            if tool == "check_summary":
                arguments["column"] = "batch"
            result = _ask(server, (tool, arguments))

            assert result.is_error, (tool, path)
            assert "outside" in _text(result) and str(allowed.resolve()) in _text(result)

    # Nothing is read: a report that does not exist outside the root is refused for being
    # outside, before any tool looks for its provenance record.
    missing = _ask(server, ("check_provenance", {"report": str(tmp_path / "none.md")}))
    assert "outside" in _text(missing) and "no provenance record" not in _text(missing)


def test_a_folder_without_provenance_is_a_clear_tool_error(tmp_path):
    report = tmp_path / "qc_x.md"
    report.write_text("# QC report: x\n", encoding="utf-8")

    result = _ask(_server(tmp_path), ("check_provenance", {"report": str(report)}))

    assert result.is_error
    assert "no provenance record" in _text(result)


def test_the_tools_change_nothing_in_the_report_folder(tmp_path, plink2):
    report = str(report_with_shallow_hets(tmp_path).report_path)
    folder = tmp_path / "out"
    before = _folder_checksums(folder)
    server = _server(tmp_path)

    _ask(server, ("report_summary", {"report": report}))
    _ask(server, ("check_stats", {"report": report, "min_dp": 10}))
    _ask(server, ("check_overlap", {"report": report, "sample_a": "g1", "sample_b": "g2"}))
    _ask(server, ("check_summary", {"report": report, "column": "batch"}))
    _ask(server, ("check_provenance", {"report": report}))

    assert _folder_checksums(folder) == before


# --- Code-review findings (2026-11-28) -----------------------------------------------------


def test_inputs_outside_every_root_are_refused_before_a_tool_runs(tmp_path, plink2):
    """Planted error: the report lies inside the root, but its inputs (VCF, sample sheet,
    config) do not. The tools would read them, so the server refuses and names them."""
    result = report_with_shallow_hets(tmp_path)
    server = _server(tmp_path / "out", tmp_path / "out")  # the report's folder only

    for tool, extra in (("check_summary", {"column": "batch"}), ("report_summary", {})):
        answer = _ask(server, (tool, {"report": str(result.report_path), **extra}))
        assert answer.is_error
        assert "outside" in _text(answer) and "sample_sheet" in _text(answer)

    allowed = _server(tmp_path / "out", tmp_path, CONFIG_ROOT)  # every input inside a root
    answer = _ask(
        allowed, ("check_summary", {"report": str(result.report_path), "column": "batch"})
    )
    assert not answer.is_error, _text(answer)


def test_a_report_path_relative_to_the_root_is_found(tmp_path, plink2):
    result = report_with_shallow_hets(tmp_path)
    relative = result.report_path.relative_to(tmp_path)

    answer = _ask(_server(tmp_path), ("report_summary", {"report": str(relative)}))

    assert not answer.is_error, _text(answer)


def test_a_path_relative_to_the_working_folder_is_not_joined_to_the_root(
    tmp_path, plink2, monkeypatch
):
    """Found in the demo (2026-11-28): a path given from the repo root, such as
    data/processed/sim_review/<report>.md, was joined onto the root a second time."""
    result = report_with_shallow_hets(tmp_path)
    monkeypatch.chdir(tmp_path.parent)
    from_cwd = result.report_path.relative_to(tmp_path.parent)

    answer = _ask(_server(tmp_path), ("report_summary", {"report": str(from_cwd)}))

    assert not answer.is_error, _text(answer)


def test_a_damaged_summary_file_is_a_clear_tool_error(tmp_path, plink2):
    result = report_with_shallow_hets(tmp_path)
    summary_path = result.report_path.with_name(result.report_path.stem + ".summary.json")
    for damage in ("{", '{"samples": 3}'):
        summary_path.write_text(damage, encoding="utf-8")

        answer = _ask(_server(tmp_path), ("report_summary", {"report": str(result.report_path)}))

        assert answer.is_error
        assert summary_path.name in _text(answer) and "sciagent qc" in _text(answer)


def test_not_assessed_lists_the_unrelated_pca_and_untested_heterozygote_excess():
    """Known answer on a hand-made report: two groups too small for the heterozygote-excess
    test, an unrelated PCA not assessed; and with too few sites, the pair checks are listed
    once, not twice."""
    from types import SimpleNamespace as NS

    from sciagent.report import not_assessed

    def report(n_retained, pair_status):
        return NS(
            checks_not_run=[],
            thresholds={"min_retained_sites": 100},
            variant_qc=NS(n_retained=n_retained, hwe_groups=["c"]),
            sample_checks=NS(
                rows=[NS(group=g) for g in ("a", "b", "c")],
                groups_too_small=[],
                groups_no_spread=[],
            ),
            pair_checks=NS(
                status=pair_status,
                kinship_pattern_too_small=[],
                kinship_pattern_no_spread=[],
                kinship_pattern_too_few_medians=[],
                not_in_a_group=[],
                pairs=[],
            ),
            pca=NS(status="assessed", unrelated=NS(status="not assessed: too few unrelated")),
        )

    items = not_assessed(report(500, "assessed"))
    assert "heterozygote excess, group a: fewer than T12 individuals" in items
    assert "heterozygote excess, group b: fewer than T12 individuals" in items
    assert not any("group c" in item for item in items)
    assert "PCA on unrelated individuals: too few unrelated" in items

    few = not_assessed(report(50, "not assessed: too few sites"))
    assert sum("pair checks" in item for item in few) == 1


def test_the_mcp_command_takes_several_roots_and_warns_about_private_data(capsys):
    from sciagent.cli import build_parser, main

    args = build_parser().parse_args(["mcp", "--root", "a", "--root", "b"])
    assert args.root == [Path("a"), Path("b")]
    with pytest.raises(SystemExit):
        main(["mcp", "--help"])
    help_text = capsys.readouterr().out
    assert "simulated and public data only" in help_text
    assert "run them locally" not in help_text
