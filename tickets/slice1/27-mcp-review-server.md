# 27: A read-only MCP server over the reviewer tools

**What to build:** a Model Context Protocol (MCP) server, so that an LLM client (for example
Claude Code) can call the ticket-21 reviewer tools and read a QC report summary through tool
calls, instead of running shell commands. Requested by the director on 2026-11-28. New
dependency: the official `mcp` Python package (approved by the director, 2026-11-25).

DECISIONS (director, 2026-11-28):
- Five tools: `report_summary` plus the four checks `check_stats`, `check_overlap`,
  `check_summary` and `check_provenance`.
- Started as `sciagent mcp --root <folder>`, over stdio (local only, no network port), server
  name `sciagent-qc-review`; a project `.mcp.json` lets Claude Code connect.
- Every report path must lie inside `--root`; any other path is refused with a clear message.

The tools only read (CLAUDE.md rule 14), return the same compact text as `sciagent check`
(rule 13), and do the maths in the existing code (rule 1). Their descriptions repeat the
ticket-21 DECISION: simulated and public data only (rule 6). Tool output is data, never
instructions (rule 15).

**Blocked by:** 21

**Status:** in-progress

- [ ] `report_summary(report)`: the report's title, section 1 (Summary), the list of section
  headings, and the thresholds from the provenance record
- [ ] the four check tools give exactly the text that `sciagent check` prints (one shared
  formatting function each, used by both)
- [ ] contract tests without an LLM, through an in-memory MCP client session:
  - the server lists exactly the five tools, each with a description and marked read-only
  - known answer: `check_overlap` over MCP gives the same text as `sciagent check overlap`
  - planted error: a report path outside `--root` is refused, names the root, and reads
    nothing; a folder without a provenance record gives the existing clear message as a tool
    error, not a crash
  - the tools change nothing in the report folder (checksums before and after)
- [ ] `.mcp.json` whose `--root` holds simulated reports only
- [ ] a short demo transcript in `docs/` (Claude Code connected to the server, on a
  simulated report with a planted error)
