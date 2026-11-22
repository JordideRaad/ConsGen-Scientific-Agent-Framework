# Scientific Agent Framework

**A reusable foundation for developing AI agents for biological research, bioinformatics and conservation management.**

> *How can I design AI systems that perform complex biological and analytical workflows reliably, transparently and with appropriate scientific oversight?*

This project focuses on designing and implementing AI-powered decision-support systems for biological management, with a particular focus on **conservation genetics, population management, kinship and breeding strategies**.

**Status:** early development. The first working example (Slice 1: a genomics QC assistant) is in progress.

---

## Why this project

AI agents can now run code, call tools and coordinate multi-step analyses. In biology, that creates a specific risk: **code that runs successfully can still produce biologically wrong results**. A wrong sample link, a misread pedigree or an unsuitable filter does not crash a script. It quietly changes a conclusion, and sometimes a breeding recommendation.

This repository explores how to build AI systems for this kind of work so that they are:

- **reliable**: every calculation is done by tested, established code, and each system's error-catching is measured with evaluations;
- **transparent**: every result can be traced to its inputs, parameters, tool versions and reasoning;
- **scientifically supervised**: a human scientist approves anything that leaves the system.

## Design principles

1. **Code does the maths. AI checks, explains and drafts. A human decides.**
   The LLM never computes kinship, heterozygosity, inbreeding or pairings by reasoning in free text. It chooses and runs validated tools (Python, R, PLINK, bcftools, established packages), then investigates and explains the results.
2. **Workflow first, agent when justified.** Fixed pipelines are used wherever the steps are known. Autonomy (an agent choosing its next step) is added only where measured failures show it is needed.
3. **Evals are the positive and negative controls.** Each system is tested on cases with known answers, including deliberately planted errors (sample swaps, duplicates, contamination, pedigree errors). Catch rates are reported, not assumed.
4. **No invented methodology.** Every analytical choice is labelled as a *Decision* (made by the scientist), *Standard practice* (with a source), *Assumption* (still to be validated) or *Parameter* (needs sensitivity analysis).
5. **Shared domain language.** A glossary keeps related concepts apart, for example pedigree inbreeding (F_PED) vs. genomic inbreeding (F_ROH), or a biological population vs. a management population.
6. **Provenance by default.** Every output records its input data, parameters, software versions and code commit.
7. **Public and simulated data only.** No private institutional, studbook or partner data is used in this repository.

## Architecture

![How the building blocks of an AI system fit together](docs/figures/ai-system-building-blocks-slide.png)

| Layer | In this project |
|---|---|
| Model + context | An LLM, given project instructions (`CLAUDE.md`), the domain glossary and an analysis spec |
| Instructions | `CLAUDE.md` (always loaded) and project skills (loaded when relevant) |
| Tools | Validated Python/R functions and bioinformatics CLIs, exposed as an MCP server |
| Orchestration | Fixed workflows by default; a single agent for investigating flagged results; subagents only where measured |
| Quality | Unit tests, known-answer tests, an eval suite with planted errors, an independent review step |
| Oversight | Human approval before any report or recommendation is final |

A one-page reference of these concepts: [`docs/figures/ai-system-building-blocks.png`](docs/figures/ai-system-building-blocks.png).

## Roadmap

The framework is built **from working systems outwards**: each slice must work end to end and be evaluated before shared parts are extracted into the reusable foundation.

### Slice 1: Genomics QC assistant (in progress)
A QC assistant for population-genomic (e.g. ddRAD/WGS) variant data.
- Deterministic QC checks in Python and R: sample missingness, depth, heterozygosity outliers, duplicate and replicate concordance, relatedness sanity checks, sample-sheet validation
- The tools exposed as an MCP server
- An agent that investigates flagged samples using read-only tools and drafts a QC report
- An eval suite: public and simulated data with planted problems, each case run several times, catch rates reported
- **Done when:** one command runs QC on a dataset and produces a report, and the eval results are published in this README

### Slice 2: Kinship and pedigree consistency checker
Compares pedigree-based and genomic relatedness, flags inconsistencies (possible sample swaps, parentage errors) and ranks hypotheses with evidence for human review.

### Slice 3: Breeding decision support
Supports genetic management by preparing and checking inputs for established tools (e.g. mean-kinship-based approaches, optimal contribution selection), comparing scenarios and explaining trade-offs. **The system never chooses breeding pairs itself.** Optimisation is done by established algorithms, and decisions remain with the population manager.

### Later
- Biological data steward: auditing sample and individual records with SQL (read-only)
- Literature and protocol retrieval with source traceability
- Extracting the shared foundation (knowledge base, skills, tool wrappers, eval harness) into a reusable template

## Repository structure (planned; grows with each slice)

```
CLAUDE.md            How the AI coding agent works in this repo
README.md            This file
LICENSE              MIT
Matt_pocock_skills.md   Selected external skills and how they are used
De_novo_skills.md       Project-specific skills to develop

docs/
  figures/           Concept figures
  adr/               Architecture and methodology decision records
knowledge/
  GLOSSARY.md        Canonical biological and technical terminology
specs/               Analysis specifications (one per analysis)
skills/              Project skills (one folder per skill, each with a SKILL.md)
src/                 Python package: tools, MCP server, agent workflow
r/                   R scripts called by the Python tools
tests/               Unit and known-answer tests
evals/               Eval cases, planted-error datasets, results
data/                Local data, not committed (see data/README.md)
```

## Evaluation approach

Eval results (catch rates per planted error type, false positives on clean data, with
provenance) are in [`evals/results/`](evals/results/README.md), with notes on the
current run; run them with
`sciagent eval --config evals/config.toml`.

| Level | Question | Method |
|---|---|---|
| Computational | Does the code run correctly? | Unit tests |
| Statistical | Are the calculations correct? | Known-answer tests against established tools |
| Biological | Are the results plausible? | Sanity bounds (e.g. heterozygosity ranges, sex checks, relatedness ≤ 0.5 for non-identical samples) |
| Data integrity | Are samples, individuals and metadata linked correctly? | Planted swaps, duplicates and ID errors |
| System | How often does the whole system catch the problem? | Repeated eval runs and catch rates per error type |

## Data and privacy

- Only public datasets and simulated data are used. Download or simulation instructions will be documented in `data/README.md`.
- Raw data is never committed and is treated as read-only.
- No private, institutional or personal data is sent to any AI service from this project.

## Working method

The project is developed with Claude Code in an explicit **director / executive producer** set-up:
- **Director (human):** sets scope and priorities, makes methodological decisions and validates all scientific output.
- **Executive producer and coding agent (Claude):** plans, breaks work down, implements, tests and reports, following [`CLAUDE.md`](CLAUDE.md).

The workflow uses selected skills from [mattpocock/skills](https://github.com/mattpocock/skills) (see `Matt_pocock_skills.md`) plus project-specific scientific skills (see `De_novo_skills.md`).

## Getting started

Full setup instructions follow when Slice 1 is complete (Python environment, R dependencies, data download).

### Development set-up

```bash
py -3.13 -m venv .venv && .venv/Scripts/python -m pip install -e . pytest pytest-xdist ruff
git config core.hooksPath .githooks   # once per clone: activates the git hooks below
```

PLINK 2 goes in `tools/plink2/` (see [`tools/README.md`](tools/README.md)).

- **pre-commit hook:** ruff (lint and format check) and the fast tests, about 30 s.
- **pre-push hook:** the full test suite, including the slow full-size simulation tests.
- While working: `.venv/Scripts/python -m pytest -n auto -m "not slow"` (fast) or without
  `-m "not slow"` (everything). `-n auto` runs tests in parallel.

## Licence

MIT, see [LICENSE](LICENSE).
