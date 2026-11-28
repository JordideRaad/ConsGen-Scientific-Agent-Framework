"""Contract tests for the read-only MCP server over the reviewer tools (ticket 27).

No LLM is involved: the tests talk to the server through the MCP SDK's in-process client,
exactly as an LLM client would over stdio, and check what comes back.
"""

import asyncio
import json

import pytest
from test_reviewer_tools import _folder_checksums, report_with_shallow_hets

TOOLS = {"report_summary", "check_stats", "check_overlap", "check_summary", "check_provenance"}

pytestmark = pytest.mark.xfail(strict=True, reason="ticket 27: not built yet")


def _server(root):
    import sciagent.mcpserver as mcpserver

    return mcpserver.build_server(root)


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


def test_report_summary_gives_title_summary_headings_and_thresholds(tmp_path, plink2):
    result_qc = report_with_shallow_hets(tmp_path)
    lines = result_qc.report_path.read_text(encoding="utf-8").splitlines()
    record = json.loads(result_qc.provenance_path.read_text(encoding="utf-8"))

    request = ("report_summary", {"report": str(result_qc.report_path)})
    text = _text(_ask(_server(tmp_path), request))

    assert lines[0] in text  # the title
    start = lines.index("## 1. Summary")
    end = next(i for i in range(start + 1, len(lines)) if lines[i].startswith("## "))
    for line in lines[start + 1 : end]:
        assert line in text
    for heading in (line for line in lines if line.startswith("## ")):
        assert heading in text
    for name in record["thresholds"]:
        assert name in text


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
