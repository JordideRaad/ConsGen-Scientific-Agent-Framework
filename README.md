# Scientific Agent Framework

**A reusable foundation for developing AI agents for biological research, bioinformatics and conservation management.**

> *How can I design AI systems that perform complex biological and analytical workflows reliably, transparently and with appropriate scientific oversight?*

This project focuses on designing and implementing AI-powered decision-support systems for biological management, with a particular focus on **conservation genetics, population management, kinship and breeding strategies**.

**Status:** early development. The first working example (Slice 1: a genomics QC assistant) is done:
its QC workflow and eval suite were approved by the director on 2026-11-23. Its extension
(chromosome selection, PCA, a PDF report) is done too, and so is a read-only MCP server over
the reviewer tools (ticket 27); the agent that investigates flagged samples comes next.

**What exists today, and what does not.** Built and tested: the deterministic QC workflow
(`sciagent qc`), the planted-error eval suite and sensitivity analysis (`sciagent eval`,
`sciagent sensitivity`), read-only reviewer tools for an AI reviewer (`sciagent check`), and
a read-only MCP server that lets an LLM client such as Claude Code call those tools
(`sciagent mcp`; one demo run in `docs/mcp-demo.md`).
The AI side so far is the governed, AI-assisted way this repository is built: an LLM coding
agent works under `CLAUDE.md` and project skills (`.claude/skills/`: test-first development,
independent code and scientific review, grilling before decisions), and a human approves every
methodological choice. **Not built yet:** the agent that investigates flagged samples, and a
measured eval of an AI reviewer; the Python package itself does not call an LLM (the LLM is
the MCP client).

## For reviewers: where to look

- **In plain language:** [`docs/explainer.md`](docs/explainer.md), one page for readers
  without a coding background: why code does the maths, how planted-error evals work, and
  what the AI may not do.
- **Results first:** [Slice 1 results](#slice-1-results) below, and the notes in
  [`evals/results/README.md`](evals/results/README.md) (catch rates, false positives, what
  each run cannot show).
- **How the AI is governed:** [`CLAUDE.md`](CLAUDE.md) (rules: code does the maths, labelled
  analytical choices, read-only tools, public and simulated data only) and the skills in
  `.claude/skills/`.
- **How a decision is made and recorded:** [`docs/decisions.md`](docs/decisions.md), the
  tickets in [`tickets/slice1/`](tickets/slice1/README.md), the spec in
  [`specs/slice1-genomics-qc.md`](specs/slice1-genomics-qc.md) and the
  [glossary](knowledge/GLOSSARY.md).
- **The code:** [`src/sciagent/`](src/sciagent/) (QC checks, eval scoring, provenance) and
  [`tests/`](tests/) (known-answer and planted-error tests for every check).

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

| Layer | In this project | Built? |
|---|---|---|
| Model + context | An LLM, given project instructions (`CLAUDE.md`), the domain glossary and an analysis spec | Yes, for the coding agent that builds this repository |
| Instructions | `CLAUDE.md` (always loaded) and project skills (loaded when relevant) | Yes (`.claude/skills/`) |
| Tools | Validated Python/R functions and bioinformatics CLIs, exposed as an MCP server | Tools, CLI and a read-only MCP server (ticket 27) yes |
| Orchestration | Fixed workflows by default; a single agent for investigating flagged results; subagents only where measured | Fixed QC workflow yes; agent planned |
| Quality | Unit tests, known-answer tests, an eval suite with planted errors, an independent review step | Yes, for the deterministic QC; an eval of an LLM reviewer is planned |
| Oversight | Human approval before any report or recommendation is final | Yes (approval section in every report and eval summary) |

A one-page reference of these concepts: [`docs/figures/ai-system-building-blocks.png`](docs/figures/ai-system-building-blocks.png).

## Roadmap

The framework is built **from working systems outwards**: each slice must work end to end and be evaluated before shared parts are extracted into the reusable foundation.

### Slice 1: Genomics QC assistant (done, 2026-11-23; extension next)
A QC assistant for population-genomic (e.g. ddRAD/WGS) variant data.
- Deterministic QC checks (Python, with PLINK 2; R only where it is clearly the better tool): sample missingness, depth, heterozygosity outliers, duplicate and replicate concordance, relatedness sanity checks, sample-sheet validation
- The reviewer tools exposed as a read-only MCP server (done, ticket 27); later, an agent that investigates flagged samples using read-only tools and drafts a QC report
- An eval suite: simulated data with planted problems (public data after 28 November), each case run several times, catch rates reported
- **Done when:** one command runs QC on a dataset and produces a report, and the eval results are published in this README

#### Slice 1 extension (done; before the MCP server and agent)
Prioritised by the director on 2026-11-23, to make the QC usable on real data. Each step is
decided in a grilling round and specified before it is built.
Done on 2026-11-23 (tickets 16 to 18, approved by the director):

1. **Chromosome selection:** choose which chromosomes or scaffolds to include or exclude (for
   example the sex chromosomes of a ZW bird), with the removed sites reported.
2. **PCA:** a principal component analysis of the retained sites, as a first look at the
   variation in the dataset.
3. **PDF report:** a ready-made PDF with all filters, statistics and figures.

### Slice 2: Kinship and pedigree consistency checker
Compares pedigree-based and genomic relatedness, flags inconsistencies (possible sample swaps, parentage errors) and ranks hypotheses with evidence for human review.

### Slice 3: Breeding decision support
Supports genetic management by preparing and checking inputs for established tools (e.g. mean-kinship-based approaches, optimal contribution selection), comparing scenarios and explaining trade-offs. **The system never chooses breeding pairs itself.** Optimisation is done by established algorithms, and decisions remain with the population manager.

### Later
- Biological data steward: auditing sample and individual records with SQL (read-only)
- Literature and protocol retrieval with source traceability
- Extracting the shared foundation (knowledge base, skills, tool wrappers, eval harness) into a reusable template

## Repository structure (grows with each slice)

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
skills/              Project skills to share (the skills in use are in .claude/skills/)
src/                 Python package: QC tools, eval, reviewer tools, MCP server (agent: planned)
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

### Slice 1 results

From run [`config_20261125T115528`](evals/results/config_20261125T115528.md) (approved by the
director, 2026-11-25; the extreme kinship pattern uses the relative rule at k = 3): 9
planted-error cases, 10 simulated datasets each, plus 10 clean datasets (3 sampling groups,
79 samples, 10,000 SNPs, mean depth 15). The catch rates equal those of the earlier run
under the absolute rule ([`config_20261122T124834`](evals/results/config_20261122T124834.md), kept
for history).

| Planted error | Catch rate |
|---|---|
| Undeclared duplicate | 1.00 (10/10) |
| Sample swap between sampling groups, linked to its true group | 1.00 (7/7 swapped samples) |
| Sample swap between sampling groups, unlinked | 1.00 (13/13) |
| Control: swap within a group, linked (through a replicate or relatives) | 0.44 (4/9; all 4 through a replicate) |
| Control: swap within a group, unlinked (should not be detectable) | 0.00 (0/11) |
| Contamination 10% / 30% | 0.70 (7/10) / 1.00 (10/10) |
| Low depth (mean 4 / 8) | 1.00 / 1.00 (10/10 each) |
| Sample-sheet errors (5 types) | 1.00 (10/10 each) |
| Paralog sites | 0.96 (1,913/2,000 sites) |
| **Clean data: samples with a false-positive flag** | **3.3% (26 of 790)**; 3.8% (30) under the absolute rule |

On a simulation where one group is two subpopulations ([`substructure_150_20261125T121619`](evals/results/substructure_150_20261125T121619.md)),
the relative rule misses 6 of 13 unlinked swaps between groups; the PCA lists all 6 as
"samples between groups" and no clean sample (a descriptive list, not a flag; one
simulation design).

What these results do not show: performance on real data, or on populations with weaker
structure between groups than the simulation. A sensitivity analysis of the thresholds is in
[`evals/results/`](evals/results/README.md) as well.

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

These steps are for Windows with Git Bash, from the repository root. Slice 1 uses Python and
PLINK 2 only (no R).

1. **Python environment** (Python 3.11 or later; 3.13 is what the project is tested with):

   ```bash
   py -3.13 -m venv .venv && .venv/Scripts/python -m pip install -e .
   ```

2. **PLINK 2:** download it and unzip it into `tools/plink2/`, so that
   `tools/plink2/plink2.exe` exists. The exact build, download link and checksum are in
   [`tools/README.md`](tools/README.md).

3. **A dataset:** simulate one clean dataset (3 sampling groups, 79 samples, 10,000 SNPs;
   about 15 s):

   ```bash
   .venv/Scripts/sciagent simulate --seed 1 --out data/raw/sim_seed1
   ```

4. **Run QC** (about 10 s). The report (`.md` and the same report as `.pdf`), its figures and a provenance record
   (`.provenance.json`) are written into the `--out` folder:

   ```bash
   .venv/Scripts/sciagent qc --vcf data/raw/sim_seed1/sim_seed1.vcf \
     --samples data/raw/sim_seed1/sim_seed1_samples.csv \
     --config config/qc_default.toml --out data/processed/qc_sim_seed1
   ```

5. **Run the eval** (100 datasets; about 10 minutes with 6 workers). The summary goes to
   `evals/results/`:

   ```bash
   .venv/Scripts/sciagent eval --config evals/config.toml
   ```

The sensitivity analysis runs with
`.venv/Scripts/sciagent sensitivity --config evals/sensitivity.toml` (about an hour).

### Running QC on your own data

`sciagent qc` takes a VCF (plain or gzipped) and a sample sheet (CSV with the columns `sample_id`, `individual_id` and
`sampling_group`; see [`specs/slice1-genomics-qc.md`](specs/slice1-genomics-qc.md)). The QC runs entirely on your
own computer: no data is sent anywhere. Thresholds are in
[`config/qc_default.toml`](config/qc_default.toml); copy that file to change them, and do not
edit the default. In your copy, the optional `[chromosomes]` table chooses which chromosomes
or scaffolds enter the QC (for example, leaving out the sex chromosomes); the default file
shows how. If your data are private, keep the data, the reports and the figures out of
this repository and out of any AI service.

### Checking a report (reviewer tools)

Four read-only commands look behind a finished QC report (ticket 21). They read the report's
folder and print a short summary; they change nothing:

```bash
.venv/Scripts/sciagent check stats --report <report>.md --min-dp 10     # missingness, H_O, F_HOM at a stricter depth
.venv/Scripts/sciagent check overlap --report <report>.md --a <sample> --b <sample>   # the sites behind a kinship
.venv/Scripts/sciagent check summary --report <report>.md --column batch   # missingness and depth per batch
.venv/Scripts/sciagent check provenance --report <report>.md               # checksums, thresholds, versions
```

Their output names samples and groups. The AI reviewer (the `scientific-review` skill) uses
them on simulated and public data only; for your own data, run them yourself and read the
output (CLAUDE.md rule 6).

### Development set-up

```bash
py -3.13 -m venv .venv && .venv/Scripts/python -m pip install -e . pytest pytest-xdist pytest-timeout pypdf ruff
git config core.hooksPath .githooks   # once per clone: activates the git hooks below
```

PLINK 2 goes in `tools/plink2/` (see [`tools/README.md`](tools/README.md)).

- **pre-commit hook:** ruff (lint and format check) and the fast tests, about 30 s.
- **pre-push hook:** the full test suite, including the slow full-size simulation tests.
- While working: `.venv/Scripts/python -m pytest -n auto -m "not slow"` (fast) or without
  `-m "not slow"` (everything). `-n auto` runs tests in parallel.

## Licence

MIT, see [LICENSE](LICENSE).
