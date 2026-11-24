---
name: scientific-review
description: Independent scientific review of an analysis report (QC, diversity, kinship, PCA) at four levels: computational, data integrity, statistical, biological plausibility. Use before the director approves a report, or when asked to validate, check or review a scientific result.
---

# Scientific review

An **independent** reviewer checks a finished report and the evidence behind it, and returns a verdict per check. The reviewer reports; the director decides. Nothing in the analysis is changed by this skill.

## 1. Choose the report and the review level

Ask which report to review if it isn't named. The report folder holds `<name>.md`, `<name>.provenance.json` and the structured outputs in `<name>_work/`.

The **level** sets what the reviewer can verify. Run the highest level available and name it in the review:

| Level | Evidence | Can verify |
|---|---|---|
| 1. Report | the report only | internal consistency, contradictions, plausibility |
| 2. Traced | + provenance file, config, `_work/` outputs, spec | every number traced to a tool output; run matches the report |
| 3. Independent | + read-only reviewer tools on the VCF and sample sheet, and the code for the statistics under review | sensitivity checks and alternative explanations |

Level 3 needs reviewer tools. A check whose tool doesn't exist yet is recorded as **not run (tool missing)**, with the tool that would run it.

**Completion:** report path, level, and the list of available reviewer tools are fixed.

## 2. Check the data rules

Read the data rules in `CLAUDE.md`. Confirm from the provenance input paths that this dataset may be reviewed with summaries going to the model. If no rule or DECISION covers it, stop and ask the director.

## 3. Assemble the evidence pack

Collect paths only, for the reviewer to read itself:

- the report (`.md`), provenance file and config
- the `_work/` folder (level 2+)
- the spec in `specs/`, `knowledge/GLOSSARY.md`, `docs/decisions.md`, `docs/threshold-sources.md`
- [`references/checklist.md`](references/checklist.md) and [`references/review-template.md`](references/review-template.md)
- for level 3: the reviewer tool commands, and the source files in `src/sciagent/` that compute the statistics under review. The tools (read-only, ticket 21):
  - `sciagent check stats --report <report>.md --min-dp N`: missingness, H_O and F_HOM at a stricter genotype depth (tells undercalled heterozygotes from real homozygosity)
  - `sciagent check overlap --report <report>.md --a <sample> --b <sample>`: the shared sites behind a kinship value, KING-robust recomputed
  - `sciagent check summary --report <report>.md --column batch|sampling_group|sex`: missingness and depth per value, and per replicate copy
  - `sciagent check provenance --report <report>.md`: checksums, thresholds, versions and git state against the files on disk

Leave out the conversation, tickets, drafts and earlier reviews: the reviewer judges the evidence, not the reasoning that produced it. The requester may name focus areas, but passes no tickets or conversation.

## 4. Run the reviewer as a subagent

Start one subagent with a fresh context. Give it the brief in [`references/reviewer-brief.md`](references/reviewer-brief.md), the level and the evidence pack.

**Completion:** every check in the checklist has a verdict (pass, concern, fail or not run) with evidence.

## 5. Write the review

Save the subagent's review next to the report as `<name>.review.md`, unedited. Then give the director a short summary: level, verdict per area, and the findings marked *blocks use*.

Check the summary against the review file: every finding in the summary appears in the file with the same verdict.

## Leading words

- **Independent**: the reviewer sees the evidence, never the production reasoning.
- **Trace**: every number the review relies on points to a file and a value. A claim with no trace is *unverified*, which counts as a fail.
- **Recommend**: the review proposes; sample removal, threshold changes and interpretation stay with the director.
