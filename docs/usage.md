# Usage and development

These steps are for Windows with Git Bash, from the repository root. Slice 1 uses Python and
PLINK 2 only (no R).

## Getting started

1. **Python environment** (Python 3.11 or later; 3.13 is what the project is tested with):

   ```bash
   py -3.13 -m venv .venv && .venv/Scripts/python -m pip install -e .
   ```

2. **PLINK 2:** download it and unzip it into `tools/plink2/`, so that
   `tools/plink2/plink2.exe` exists. The exact build, download link and checksum are in
   [`tools/README.md`](../tools/README.md).

3. **A dataset:** simulate one clean dataset (3 sampling groups, 79 samples, 10,000 SNPs;
   about 15 s):

   ```bash
   .venv/Scripts/sciagent simulate --seed 1 --out data/raw/sim_seed1
   ```

4. **Run QC** (about 10 s). The report (`.md` and the same report as `.pdf`), its figures and
   a provenance record (`.provenance.json`) are written into the `--out` folder:

   ```bash
   .venv/Scripts/sciagent qc --vcf data/raw/sim_seed1/sim_seed1.vcf \
     --samples data/raw/sim_seed1/sim_seed1_samples.csv \
     --config config/qc_default.toml --out data/processed/qc_sim_seed1
   ```

5. **Run the eval** (100 datasets; about 10 minutes with 6 workers). The summary goes to
   [`evals/results/`](../evals/results/README.md):

   ```bash
   .venv/Scripts/sciagent eval --config evals/config.toml
   ```

The sensitivity analysis runs with
`.venv/Scripts/sciagent sensitivity --config evals/sensitivity.toml` (about an hour).

## Running QC on your own data

`sciagent qc` takes a VCF (plain or gzipped) and a sample sheet (CSV with the columns
`sample_id`, `individual_id` and `sampling_group`; see the
[spec](../specs/slice1-genomics-qc.md)). The QC runs entirely on your own computer: no data
is sent anywhere. Thresholds are in [`config/qc_default.toml`](../config/qc_default.toml);
copy that file to change them, and do not edit the default. In your copy, the optional
`[chromosomes]` table chooses which chromosomes or scaffolds enter the QC (for example,
leaving out the sex chromosomes); the default file shows how. If your data are private, keep
the data, the reports and the figures out of this repository and out of any AI service.

## Checking a report (reviewer tools)

Five read-only commands look behind a finished QC report. They read the report's folder and
print a short summary; they change nothing (`check kinship` also recomputes KING-robust on
the full input VCF in a temporary folder, and with `--out` writes a new record file into an
existing folder):

```bash
.venv/Scripts/sciagent check stats --report <report>.md --min-dp 10     # missingness, H_O, F_HOM at a stricter depth
.venv/Scripts/sciagent check overlap --report <report>.md --a <sample> --b <sample>   # the sites behind a kinship
.venv/Scripts/sciagent check summary --report <report>.md --column batch   # missingness and depth per batch
.venv/Scripts/sciagent check provenance --report <report>.md               # checksums, thresholds, versions
.venv/Scripts/sciagent check kinship --report <report>.md --published <matrix.txt> [--out <new.json>]   # agreement with a published kinship matrix
```

Their output names samples and groups. The AI reviewer (the `scientific-review` skill) uses
them on simulated and public data only; for your own data, run them yourself and read the
output ([`CLAUDE.md`](../CLAUDE.md) rule 6).

`check kinship` (ticket 31) compares the report's KING-robust kinships with a published
matrix (N lines of IDs, then an N x N matrix; -1 on the diagonal and for missing values)
twice: as the QC run computed them, and recomputed with PLINK 2 on the full input VCF
without filters or depth mask. IDs match exactly or after removing leading zeros
(ASSUMPTION). It is a command-line tool only, not part of the MCP server.

## MCP server

`sciagent mcp` offers the same checks, plus `report_summary`, to an LLM client over the
Model Context Protocol. It reads only inside the folders given with `--root`. The
[`.mcp.json`](../.mcp.json) file configures it for Claude Code with the folders of the
[demo run](mcp-demo.md); that demo's dataset and report are not committed
(see [`data/README.md`](../data/README.md) for the dataset).

## Development set-up

```bash
py -3.13 -m venv .venv && .venv/Scripts/python -m pip install -e . pytest pytest-xdist pytest-timeout pypdf ruff
git config core.hooksPath .githooks   # once per clone: activates the git hooks below
```

PLINK 2 goes in `tools/plink2/` (see [`tools/README.md`](../tools/README.md)).

- **pre-commit hook:** ruff (lint and format check) and the fast tests.
- **pre-push hook:** the full test suite, including the slow full-size simulation tests.
- While working: `.venv/Scripts/python -m pytest -n auto -m "not slow"` (fast) or without
  `-m "not slow"` (everything). `-n auto` runs tests in parallel.

## Repository structure

```
src/sciagent/    Python package: QC checks, simulator, eval, reviewer tools, MCP server
tests/           Unit, known-answer and planted-error tests
config/          QC, simulation and dataset settings
evals/           Eval configs; results and their provenance in evals/results/
specs/           Analysis specifications
tickets/         The work in small steps, and the backlog
docs/            Decision log, decision records, explainer, usage, example reports, figures
knowledge/       Glossary of biological and technical terms
.claude/skills/  Instructions the coding and reviewing agents load when needed
data/            Local data, not committed (see data/README.md)
tools/           Local binaries, not committed (see tools/README.md)
CLAUDE.md        How the AI coding agent works in this repository
```
