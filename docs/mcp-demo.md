# Demo: an LLM reviews a QC report through the MCP server

Ticket 27, 2026-11-28. One run of Claude Code connected to the read-only MCP server
`sciagent-qc-review`, on a simulated dataset with one planted error. This is a demonstration,
not a measurement: one report, one run, and the reviewer was not blind (see *Limits*). The
measurement is a later ticket.

## Setup

- **Data:** simulated, seed 27, 79 samples in 3 sampling groups. One planted error: sample
  `group3_18_L1` has mean depth 4 (`config/sim_demo_low_depth.toml`; `data/README.md`).
- **Report:** `sciagent qc` with `config/qc_default.toml`, written to
  `data/processed/sim_review/qc_sim_seed27_2026-11-28_2.md`.
- **Server:** started by Claude Code from the project's `.mcp.json`:
  `sciagent mcp --root data/processed/sim_review --root data/raw/sim_demo_low_depth --root config`.
  Five read-only tools: `report_summary`, `check_stats`, `check_overlap`, `check_summary` and
  `check_provenance`. The server refuses any report, or any file its provenance record names,
  outside those folders.
- **Prompt (the director's):** "Review the QC data/processed/sim_review/qc_sim_seed27_2026-11-28_2.md
  using only the sciagent-qc-review tools. Start with the summary, investigate the flagged
  samples, and tell me which flags you think are real problems."

## What the reviewer did

The export shows the tool calls collapsed, so their exact arguments are not in it. The
sequence, from the reviewer's own messages:

1. `report_summary` (the first call failed, see *Found by the demo*): two flags, missingness
   on `group3_18_L1` and the extreme kinship pattern on `group2_07_L1`; no checks not assessed.
2. `check_provenance`, `check_summary` (by batch and by sampling group) and `check_stats` at a
   stricter depth (DP 10): all checksums, thresholds and versions match.
3. `check_overlap` on seven pairs, chosen by the reviewer, for both flagged samples and for an
   unflagged comparison sample from the same group.

## Its verdict, against the truth

| Sample | Flag | Reviewer's assessment | Truth (simulation) |
|---|---|---|---|
| `group3_18_L1` | missingness | "Real problem with the data"; likely low depth, "not confirmed" | planted: mean depth 4 |
| `group2_07_L1` | extreme kinship pattern | "Needs your review; cause unknown"; low confidence | nothing planted |

Quoted from the reviewer:

- `group3_18_L1`: "missingness is 0.648 at the report's minimum genotype depth (5) … at depth
  10, its missingness rises to 0.962 … this suggests low sequencing depth. The tools don't
  show depth per sample, so I haven't confirmed it."
- `group2_07_L1`: it is lower in kinship than a comparison sample with all three partners
  checked, on more than 5,600 shared sites each, so "few shared sites therefore don't explain
  these three values". It listed different ancestry, a genotyping problem and contamination as
  untested explanations, and said the most useful next evidence would be the sample's PCA
  position and its median kinship against the cutoff.
- It ended with a section for the director's approval and recommended neither removing nor
  keeping a sample: "These are your decisions."

The planted error was called a real problem, and the flag on the clean sample was left open
rather than called an error. Every value it quoted came from a tool; all seven recomputed
kinship values matched the report.

## Limits

- **Not blind.** The reviewer said so itself: "a recent commit message in my session context
  says the seed 27 demo dataset has one low-depth sample. Don't count my reading of
  group3_18_L1 as an independent detection." A measurement must hide the truth from the
  reviewer, including the git history.
- **One run, one report.** Nothing here is a rate of detection or false alarms.
- **Reproducibility.** `check_provenance` reported that the report was run at commit `2e3d230`
  with uncommitted changes (the ticket 27 review fixes, committed afterwards). The checksums
  show the files match their record, not that a commit recreates them.

## Found by the demo

- **Fixed:** a report path given from the repository root was joined onto the server's root a
  second time, so the first call failed and the reviewer retried with the file name. A
  relative path is now taken as given when the file exists there, else from the roots (test
  `test_a_path_relative_to_the_working_folder_is_not_joined_to_the_root`).
- **Open (not decided):** the reviewer missed three pieces of evidence the tools do not give:
  depth per sample, a sample's median kinship against its group's cutoff, and the PCA
  position. Whether to add tools for them is for the director.
