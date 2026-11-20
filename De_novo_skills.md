# De novo skills for this project

Skills that don't exist in Matt Pocock's repository (or anywhere off the shelf) and have to be written for scientific work. Each skill becomes a folder in `skills/<name>/` with a `SKILL.md`, plus optional scripts or reference files.

## How to build each skill

1. Read `writing-for-agents` first.
2. Start small: a name, a one-line description that says **when** to use it, and short instructions.
3. Use it on real tasks, and revise it every time it gets something wrong (`retro`). The revision history *is* the design work.
4. Where a skill makes checks, put the checks in **code** (a script the skill calls) and keep the skill text for the procedure and the interpretation.
5. Give every skill at least one test scenario in `evals/` to show it changes behaviour.

`SKILL.md` template:
```markdown
---
name: skill-name
description: One sentence: what it does and when to use it.
---
# Skill name
## When to use
## Inputs
## Procedure
## Checks (and which are done in code)
## Output format
## Never
```

## Priority 1: needed for Slice 1 (genomics QC assistant)

| Skill | Purpose | Output | Notes |
|---|---|---|---|
| `scientific-grilling` | Turns a vague biological question into an analysable one. Asks about population definition, samples, data available, objective, metrics, constraints and planning horizon, and separates what the data can answer from what it can't | A clarified question plus open decisions | Scientific version of `grill-with-docs`. Exposes trade-offs before any analysis |
| `analysis-planning` | Writes an analysis spec: objective, inputs, QC steps, methods, validation, outputs. Labels every choice `DECISION` / `STANDARD` / `ASSUMPTION` / `PARAMETER` | `specs/<analysis>.md` | Scientific version of `to-spec` |
| `data-validation` | Checks data and metadata integrity: sample IDs vs metadata, duplicates, missing fields, species and population codes, sex consistency, file formats | Validation report; problems classified by likely cause | Read-only. All checks implemented in code |
| `vcf-qc-report` | Runs the QC tools on a variant dataset, applies the spec's thresholds, lets the agent investigate flagged samples, and drafts a QC report | `reports/qc_<dataset>.md` + figures + provenance | The core skill of Slice 1 |
| `scientific-review` | An independent reviewer (separate subagent, fresh context) checks an output on four levels: computational, statistical, biological plausibility and data integrity | Review with pass / concern / fail per check | Must not have seen how the output was produced. Never approves its own work |
| `eval-case-design` | Designs eval cases: known-answer datasets and planted errors (sample swaps, duplicates, contamination, low-depth samples), expected results and scoring rules | Cases in `evals/cases/` + scoring | Turns the director's lab intuition about controls into tests |
| `bio-tool-wrapping` | How to wrap a bioinformatics CLI or R function as an MCP tool: contract, input validation, compact output with truncation markers, actionable errors, version recording | A tool + its tests | Keeps every tool consistent |
| `provenance-record` | Records inputs (with checksums), parameters, tool and package versions and git commit for every result | `provenance.json` per run | Called by every analysis skill |

## Priority 2: Slice 2 (kinship and pedigree consistency)

| Skill | Purpose | Output | Notes |
|---|---|---|---|
| `kinship-consistency-check` | Compares pedigree-based and genomic relatedness, flags inconsistencies and ranks hypotheses (label swap, parentage error, contamination, pedigree error) with evidence | Ranked hypotheses for human review | Investigation only. Never edits the pedigree |
| `biological-plausibility` | Checks results against plausible ranges and expectations (heterozygosity, relatedness bounds, Mendelian consistency, sex checks, population structure vs sampling design) | Flags with an explanation | Bounds defined in code and approved by the director |
| `glossary-guard` | Checks that specs, code and reports use terms as defined in `knowledge/GLOSSARY.md`, and proposes new entries | List of inconsistencies + proposed entries | Light skill, used often |

## Priority 3: Slice 3 (breeding decision support)

| Skill | Purpose | Output | Notes |
|---|---|---|---|
| `breeding-scenario-brief` | Prepares and checks inputs for established genetic-management methods (mean kinship, optimal contribution selection), runs or reads their outputs, compares scenarios and explains trade-offs | Scenario comparison for the population manager | **Never selects pairs.** Optimisation is done by established algorithms |
| `human-approval-brief` | Packages a result for a decision: what is proposed, the evidence, assumptions, risks, alternatives and what approval means | A one-page decision brief | Used before anything leaves the system |

## Later

| Skill | Purpose |
|---|---|
| `literature-evidence` | Retrieves literature and protocols with source traceability. Separates peer-reviewed findings, methodological recommendations, assumptions and the agent's own interpretation. Never cites a source it hasn't retrieved |
| `data-steward-audit` | Read-only SQL audit of sample and individual records (orphaned records, duplicates, inconsistent identifiers) with an auditable report |
| `responsible-ai-explainer` | Turns project material into training or workshop content on the responsible use of AI tools in research (capabilities, limits, verification) |
| `sensitivity-analysis` | Systematically varies `PARAMETER` items (e.g. missingness thresholds) and reports how conclusions change |

## Open questions for the director

- Should `scientific-grilling` replace `grill-with-docs` in the flow, or run after it?
- Which QC thresholds are `DECISION` (your standard) and which need a sensitivity analysis?
- Which planted-error types matter most for Slice 1's evals?
