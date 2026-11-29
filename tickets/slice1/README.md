# Slice 1 tickets: genomics QC

Source: `specs/slice1-genomics-qc.md` (approved 2026-11-20). Breakdown approved by the
director on 2026-11-20. Numbered in dependency order (blockers first).

| # | Ticket | Blocked by |
|---|---|---|
| 01 | Tracer bullet: `sciagent qc` end to end | None |
| 02 | PLINK 2 runner and VCF reader cross-check | 01 |
| 03 | Full sample-sheet validation | 01 |
| 04 | Variant QC (two-stage) | 02, 03 |
| 05 | Sample checks and their figures | 04 |
| 06 | Pair checks and the kinship figure | 04 |
| 07 | Simulator tracer: three sampling groups, read level | None |
| 08 | Simulator: relatives and replicates | 07 |
| 09 | Simulator: sample-level planted errors | 08 |
| 10 | Simulator: read-level planted errors | 08 |
| 11 | Eval tracer: `sciagent eval` for one error type | 06, 09 |
| 12 | Eval: all error types, published | 05, 10, 11 |
| 13 | Sensitivity analysis | 12 |
| 14 | Too few sites: "cannot assess" instead of flags (added 2026-11-22, from 13) | None |
| 15 | Slice 1 close-out: fresh clone to QC report and eval results (added 2026-11-23) | 14 |
| 16 | Chromosome selection (Slice 1 extension, added 2026-11-23) | None |
| 17 | PCA (Slice 1 extension, added 2026-11-23) | 16 |
| 18 | PDF report (Slice 1 extension, added 2026-11-23) | 17 |
| 19 | Report clarity: PCA before relatedness, flag and kinship explanations (added 2026-11-24) | None |
| 20 | Report evidence and fixes (findings of the scientific reviews; added 2026-11-24) | None |
| 21 | Reviewer tools for level-3 scientific review (added 2026-11-24) | None |
| 22 | Pseudonymised mode for reviews of real data (added 2026-11-24) | 21 |
| 23 | PCA with relatives kept and on unrelated individuals, side by side (added 2026-11-24) | 20 |
| 24 | T11 rule comparison: absolute or relative (added 2026-11-24) | 20 |
| 25 | Measure the T11 rules on a sampling group with substructure (added 2026-11-25) | 24 |
| 26 | The relative T11 rule as the default, with group spread in the report (added 2026-11-25) | 25 |
| 27 | A read-only MCP server over the reviewer tools (added 2026-11-28) | 21 |
| 29 | One label per line in the report's analytical choices (added 2026-11-28) | 27 |
| 30 | First QC run on real public data: Baer's Pochard ddRAD (added 2026-11-28) | None |
| 31 | Agreement with the published kinships, Baer's Pochard (added 2026-11-29; exception to the freeze) | 30 |
| 32 | Stop on contig names that PLINK 2 reads as human chromosomes (added 2026-11-29; exception to the freeze) | 30 |

Two tracks: QC (01 → 02, 03 → 04 → 05, 06) and simulation (07 → 08 → 09, 10). They join
at 11.

Cut order if time runs short (spec, DECISION G-Q21): 13; then the second strength levels
in 09, 10 and 12; then the figures in 05 and 06; then the paralog parts of 10 and 12.
Never cut: known-answer tests, planted-error tests, provenance, the approval section.

Status values (checked by `tests/test_repo_rules.py`): `ready-for-agent`, `in-progress`, or
`done (approved by the director, YYYY-MM-DD)`.

**Slice 1 is frozen after ticket 30** (DECISION, director, 2026-11-28). Agreed later work is
in `tickets/backlog.md`.
