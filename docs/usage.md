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

The [README](../README.md#run-it-on-your-own-data) has the steps. This section has the details.
The QC runs entirely on your own computer: no data is sent anywhere. If your data are private,
keep the data, the reports and the figures out of this repository and out of any AI service.

### Input files

- **VCF** (plain or gzipped): diploid genotypes, with `GT` first in FORMAT and `DP` per sample.
  Only biallelic SNPs are used. The FILTER column is reported but not used, so remove sites
  that failed your own filters first if you don't want them in the QC.
- **Sample sheet** (comma-separated, UTF-8): `sample_id`, `individual_id` and `sampling_group`
  are required; `sex` (`M`, `F`, `unknown`) and `batch` are optional. Missing and extra
  samples, and empty or repeated IDs, are reported as findings.

### Config

Thresholds are in [`config/qc_default.toml`](../config/qc_default.toml). Copy that file and edit
the copy, not the default. The basis of each threshold is in
[threshold sources](threshold-sources.md). In your copy, the optional `[chromosomes]` table
chooses which chromosomes or scaffolds enter the QC; the default file shows how. An entry that
matches no chromosome in the VCF stops the run.

Facts the QC cannot see in the VCF, such as filters that were already applied, can go in a
dataset file. Pass it with `--dataset`, and the report lists them as limitations
([example](../config/datasets/baers_pochard.toml)).

### Chromosome names

PLINK 2 assumes human chromosomes. These names were tested on 2026-11-29 by giving one
chromosome of a simulated dataset (500 of 10,000 sites) each name in turn:

| Name | What happens |
|---|---|
| `X`, `chrX`, `chr23`, `chr27` | PLINK 2 stops the run |
| `Y`, `MT`, `chr24`, `chr26` | **No warning**, but the sites are left out of the kinship analysis |
| `24` (only a number), `contig_24`, `chrZ`, `chrW`, `chr25` | All sites are used for kinship |

Only the effect on kinship was measured; other checks that use PLINK 2 may be affected too.
Although `chr25` ran normally, rename it as well: PLINK 2 gives 25 a special meaning. What to do:

- **Autosomes** called `chr23` or higher: rename them in a copy of the VCF, for example to
  `contig_24` or to only the number. Plain numbers are safe because the QC adds a prefix to them
  before it calls PLINK 2, and the report says so.
- **Sex chromosomes and mitochondria:** exclude them in the config, for example
  `exclude = ["chrX"]`. This happens before PLINK 2 runs. `chrZ` and `chrW` don't stop the run,
  but exclude them too: females have only one Z.

A fix in the code is in the [backlog](../tickets/backlog.md).

### Common errors

| Message | Likely cause |
|---|---|
| `missing required columns: sample_id, ...` | The sample sheet uses semicolons (common when Excel uses Dutch or other European settings) or has other column names |
| `no sample can be used for site statistics` | The VCF has no `DP`, so every genotype was set to missing; or the sample IDs in the VCF and the sheet don't match |
| `chrX is present in the input file` or `Invalid chromosome code` | A chromosome name that PLINK 2 reads as human (see above) |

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
