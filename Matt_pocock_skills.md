# Matt Pocock skills used in this project

Selected from [mattpocock/skills](https://github.com/mattpocock/skills) (MIT). The repository changes often: check the current skill names and descriptions when installing. For example, v1.3 renamed `CONTEXT.md` to `GLOSSARY.md` and added `/implement-spec`, `/pr` and an updated `/retro`.

## Install

Inside Claude Code:
```
/plugin marketplace add mattpocock/skills
/plugin install mattpocock-skills@mattpocock
```
Or with the interactive installer (needs Node.js), which lets you pick individual skills:
```
npx skills@latest add mattpocock/skills
```
**Recommendation:** install only the core set below to start with. Fewer skills means Claude has fewer irrelevant descriptions to choose from.

## Core set (Slice 1)

| Skill | What it does | How we use it in this project |
|---|---|---|
| `setup-matt-pocock-skills` | Configures the issue tracker, labels and domain-doc layout for the other skills | Run once at the start. Choose local markdown or GitHub issues, and point the domain docs to `knowledge/GLOSSARY.md` and `docs/adr/` |
| `grill-with-docs` | Interviews you about a design, writing ADRs and a glossary as it goes | Start of every new analysis: QC thresholds, scope, data choice, terminology |
| `domain-modeling` | Builds and sharpens domain terminology and ADRs | Keeps genomics concepts precise (F_PED vs F_ROH, sample vs individual, …) |
| `to-spec` | Turns the conversation into a spec | Produces the analysis spec in `specs/` |
| `to-tickets` | Breaks a spec into small tickets with dependencies | The backlog for each slice |
| `tdd` | Test-first development (red → green → refactor) | Known-answer and planted-error tests for every QC tool. These become the basis of the evals |
| `implement` / `implement-spec` | Builds from tickets or a spec | Day-to-day implementation |
| `writing-for-agents` | How to write documents agents read (skills, CLAUDE.md) | Read before writing or editing `CLAUDE.md` and every de novo skill |
| `mp-code-review` | Reviews changes against repo standards and the spec | Before every merge; a second check while Python skills are being rebuilt |

## Use when needed

| Skill | When |
|---|---|
| `diagnosing-bugs` | An MCP tool, the agent loop or an R call behaves unexpectedly |
| `prototype` | Answering a design question quickly, e.g. "Can the agent call bcftools via MCP?" |
| `research` | Checking QC thresholds or methods against primary sources. Always verify the sources yourself |
| `git-guardrails-claude-code` | Blocks destructive git commands; also a guardrail worth documenting in the README |
| `retro` | End of each session: improve `CLAUDE.md` and the skills based on what went wrong |
| `handoff` | Carrying context between sessions on multi-day work |
| `pr` | Clear pull-request descriptions, so the repo history reads well for reviewers |
| `teach` | Learning a concept along the way (MCP, LangGraph, pytest fixtures, …) |

## Later

| Skill | When |
|---|---|
| `wayfinder` | Mapping very large work (e.g. extracting the generic framework after Slices 1–3) |
| `improve-codebase-architecture` / `codebase-design` | Once several slices share code and need deliberate module boundaries |
| `writing-shape` / `writing-beats` | Write-ups: blog post, project story, motivation letters |

## Not used

TypeScript/JavaScript-specific skills (`setup-ts-deep-modules`, `migrate-to-shoehorn`, `setup-pre-commit` with Husky, `scaffold-exercises`), plus team-workflow skills (`triage`, `to-questionnaire`, `resolving-merge-conflicts`). For Python, pre-commit hooks are set up with the `pre-commit` package instead.

## Default flow per feature

`grill-with-docs` → `to-spec` → `to-tickets` → per ticket `tdd` + `implement` → `mp-code-review` → (`scientific-review`) → `retro`
