# Scientific Agent Framework for Conservation Genetics

[![CI](https://github.com/JordideRaad/ConsGen-Scientific-Agent-Framework/actions/workflows/ci.yml/badge.svg)](https://github.com/JordideRaad/ConsGen-Scientific-Agent-Framework/actions/workflows/ci.yml)

**A scientific agent framework for conservation genetics, built from working systems
outwards. First working slice: a tested genomics QC assistant, with read-only MCP tools for
an LLM reviewer.**

> *How can AI systems perform complex biological and analytical workflows reliably,
> transparently and with appropriate scientific oversight?*

In biology, code that runs without errors can still give wrong results: a swapped sample or an
unsuitable filter does not crash a script. The first tool, `sciagent qc`, checks
population-genomic variant data (VCF) for problems such as swapped, duplicated, contaminated
or poorly sequenced samples. `sciagent eval` **measures how often those checks catch known
errors** planted in simulated data.

The rule behind it: **code does the maths, AI checks, explains and drafts, a human decides.**
For a version without coding background, read the [short explainer](docs/explainer.md).

**Start here:** [what is built](#what-is-built) ·
[see an example](#example-same-kinship-different-meaning) ·
[results](#results-on-simulated-data) ·
[**run it on your own data**](#run-it-on-your-own-data)

## Design principles and oversight

1. **Code does the maths.** The LLM never computes kinship, heterozygosity or inbreeding in
   text; it runs tested code and established tools (PLINK 2) and explains their output.
2. **A human decides.** The AI never selects breeding pairs or removes samples. When a
   methodological choice has not been made, it must stop and ask. These are standing rules in
   [`CLAUDE.md`](CLAUDE.md).
3. **Workflow first, agent when justified.** Fixed pipelines wherever the steps are known;
   autonomy only where measured failures show it is needed.
4. **Evals are the positive and negative controls.** Planted errors (swaps, duplicates,
   contamination, low depth) with known answers; catch rates are measured, not assumed.
5. **No invented methodology.** Every analytical choice is labelled as a decision, standard
   practice, assumption or parameter. The choices can be traced in the
   [decision log](docs/decisions.md), [spec](specs/slice1-genomics-qc.md),
   [threshold sources](docs/threshold-sources.md) and [glossary](knowledge/GLOSSARY.md).
6. **Provenance by default.** Every result records its inputs, parameters, tool versions and
   commit.
7. **Read-only AI tools, public and simulated data only.** The MCP server reads only the
   folders it is given.

## What is built

![Architecture. Quality control: input files go through the fixed sciagent qc workflow to a report that a human reviews. Measurement: a simulator plants known errors and sciagent eval compares the flags with the truth. AI review: an LLM client calls read-only tools on the report and explains the evidence to the human, who decides. An agent that investigates flags on its own is not built.](docs/figures/what-is-built.svg)

### `sciagent qc`: checks your data

It runs the same fixed steps every time, without an LLM:

| Step | What it does | What it can reveal |
|---|---|---|
| 1. Check the input | Checks the chromosome names, and compares the sample sheet with the VCF | Missing, extra or duplicate sample IDs |
| 2. Filter variants | Sets low-depth genotypes to missing. Keeps biallelic SNPs, then filters on call rate, allele frequency, excess heterozygosity and very high depth | Unreliable sites, such as possible paralogs |
| 3. Check each sample | Checks missing data and heterozygosity, comparing heterozygosity within each sampling group | Poor sequencing, possible contamination |
| 4. Check each pair | Estimates kinship for every pair, compares the genotypes of replicates and likely duplicates, and checks the results against the sample sheet | Undeclared duplicates, mismatched replicates, possible sample swaps |
| 5. Show population structure | Runs a PCA, without flagging samples | Patterns to look into |
| 6. Write the report | Writes the results, figures, filtered VCF and provenance record | |

A flag is either a **finding** (an error is likely) or **needs review** (there may be another
explanation). The QC filters sites but never removes samples: a human decides.

### `sciagent eval`: measures how well the QC works

This tests the QC, not your data, so you don't need to run it to check your own samples.

1. **Simulate** data where the true individuals, relationships and genotypes are known.
2. **Plant a known error**, such as a duplicate, sample swap or contamination. Other datasets
   are left clean.
3. **Run the same QC checks** on each dataset (without the PCA and PDF).
4. **Compare the results with the truth** to measure [catch rates and false
   positives](#results-on-simulated-data).

The controls include clean datasets and swaps that should be undetectable. This evaluates the
QC software; **the AI reviewer has not been evaluated yet (will be implemented soon).**

### AI review

The Python package never calls an LLM. Instead, an LLM client such as Claude Code can call
read-only tools, on the command line or through the MCP server, to look into a finished report
and explain the evidence. The tools return summaries and derived values from a finished report, 
not the input files, and only from the folders the server is started with. They are still data about
your samples, and the LLM client sends them to its provider. Use the AI review only on data you
may share with that provider. A pseudonymised review, which would replace sample IDs before 
anything reaches the LLM, is planned but not built. 

### Not built yet

An agent that investigates flagged samples on its own, a measured eval of the AI reviewer, and
the shared framework that later slices would be built on. The
[explainer](docs/explainer.md#the-building-blocks-of-an-ai-system) shows how these parts map
to the general building blocks of an AI system.

## How it is built: software engineering with a scientific layer

AI-written analysis code needs the discipline of any other software, and more: code can pass
its tests and still be scientifically wrong. This project builds on
[Matt Pocock's agent skills](https://github.com/mattpocock/skills) for software engineering
and adds a scientific layer. Claude Code writes the code; a human scientist sets the scope,
methods and thresholds, and approves the results.

![Development workflow. Plan: grill-with-docs, to-spec, to-tickets. Build, per ticket: implement, which runs tdd and mp-code-review. Check: code-review, then scientific-review for scientific output. Decide: human approval. Learn: retro. Review findings go back to the build; approved lessons improve the rules, tests and skills. The scientific layer adds labelled choices and a glossary, known-answer and planted-error tests, evals, no AI decisions on animals or samples, and a backlog of open questions.](docs/figures/how-it-is-built.svg)

The workflow is designed to be reusable for other scientific code. So far, it has only been
used for conservation genetics.

This is the standard route; smaller [tickets](tickets/slice1/README.md) use fewer steps. The
[scientific review](.claude/skills/scientific-review/SKILL.md), designed for this project,
gives a fresh AI agent the evidence but not the reasoning that produced it.

**What the scientific layer caught:** in the [first run on real data](#first-run-on-real-data),
the scientific review questioned four pairs that the report presented as possible duplicates:
they could be close relatives. The first fix, a stricter concordance threshold (0.98), then
failed the eval tests: it missed a simulated duplicate. The threshold is 0.95 for now. One
pair just above it is unresolved, and [the threshold's basis](docs/threshold-sources.md) is
still an open question.

## Example: same kinship, different meaning

![KING-robust kinship of every pair of samples. Six pairs lie near 0.48, above the duplicate line; only the two pairs with sample group3_26_L1 are ringed and named.](docs/example-report-duplicate/qc_sim_seed32_2026-11-29_kinship.png)

In this simulated dataset, one individual was sequenced again under another individual's ID.
Six pairs have the kinship of a duplicate (0.476 to 0.481), but only two are flagged (ringed):
the extra sample, `group3_26_L1`, matches both libraries of its true individual. The other four
are replicates declared in the sample sheet. **Kinship alone cannot tell them apart; checking
the genotypes against the sample sheet can.**

The config and seed were committed before the data were generated, and this was the only run.
It also put a "needs review" flag on two samples with nothing planted. Read the
[full example report](docs/example-report-duplicate/README.md), or a
[second one](docs/example-report/README.md) with a low-depth sample. Both can be read without
installing anything. One example is not a catch rate: for those, see the
[results](#results-on-simulated-data) below.

## Results on simulated data

Run [`config_20261125T115528`](evals/results/config_20261125T115528.md): 9 planted-error
cases, 10 simulated datasets each, plus 10 clean datasets (3 sampling groups, 79 samples,
10,000 SNPs, mean depth 15). It ran before the last code changes; a
[rerun on the later code](evals/results/config_20261128T155754.md) scored identically.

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
| **Clean data: samples with a false-positive flag** | **3.3% (26 of 790)** |

On a [simulation where one group is two subpopulations](evals/results/substructure_150_20261125T121619.md),
the same rules **miss 6 of 13** unlinked swaps between groups. The PCA lists all 6 as lying
between groups, but that list is descriptive, not a flag. The
[results notes](evals/results/README.md) explain each run.

The results above are one of five levels at which the QC is checked:

| Level | Question | How |
|---|---|---|
| Computational | Does the code run correctly? | Unit tests, run on every commit and in CI |
| Statistical | Are the calculations correct? | Known-answer tests on tiny datasets; the VCF reader cross-checked against PLINK 2 |
| Biological | Are the results plausible? | A clean simulated dataset must come out clean; known relatives must land in the right kinship bin |
| Data integrity | Are samples, individuals and metadata linked correctly? | Planted swaps, duplicates, contamination and sample-sheet errors |
| System | How often does the whole system catch the problem? | Catch rates over repeated simulated datasets, and a sensitivity analysis of the thresholds |

## First run on real data

One run on a public ddRAD dataset of 141 captive Baer's pochards (Chaille et al. 2024;
Dryad, CC0). There is no truth file, so nothing here is a catch rate. These are unresolved QC
observations, not findings about individual birds, the study or its pedigree.

**The kinships agree with the authors'.** Recomputed on their full SNP set, our KING-robust
kinships reproduce the matrix they published (Pearson r = 1.000 over 9,870 pairs). On the
sites our QC retains, they agree closely (r = 0.993) and run a median 0.036 lower: the effect
of our filters, not of the method ([ticket 31](tickets/slice1/31-published-kinship-agreement.md)).

The run is also useful for what the oversight caught:

- **A test-first fix before the first run.** PLINK 2 read numeric de novo locus names as
  human chromosomes, so the run stopped. The fix was written test-first.
- **The independent scientific review caught an overstated summary.** Three pairs had
  duplicate-level kinship but concordance of only 0.83 to 0.85, yet the first report's
  summary suggested a sample-sheet fix for them too. The review read them as probable close
  relatives. The report now suggests a fix only for pairs that also reach a concordance
  threshold (0.95), and reads the others as probably close relatives, to check against a
  pedigree. The threshold was set with these data in view, so this run does not validate it.
- **The default filters may not suit this input.** The authors had already filtered it; 12,005
  of 26,454 SNPs were retained. The maximum-depth filter removed 4,322, and the 8,449
  call-rate removals followed from the minimum genotype depth. A sensitivity run is
  [still to be done](tickets/backlog.md).
- **Some checks could not work as designed, and the report says so.** With one SNP per locus,
  LD pruning removed nothing; the PCA on unrelated individuals was not assessed (only 2);
  Z/W-linked loci could not be identified.

Details: [ticket 30](tickets/slice1/30-baers-pochard-first-run.md); data source and command:
[`data/README.md`](data/README.md).

## Quickstart

This runs the QC on simulated data. You need Windows with Git Bash and Python 3.11 or later.
Clone this repository, and put PLINK 2 in `tools/plink2/`
([build, link and checksum](tools/README.md)). Then, from the repository folder:

```bash
py -3.13 -m venv .venv && .venv/Scripts/python -m pip install -e .
.venv/Scripts/sciagent simulate --seed 1 --out data/raw/sim_seed1
.venv/Scripts/sciagent qc --vcf data/raw/sim_seed1/sim_seed1.vcf \
  --samples data/raw/sim_seed1/sim_seed1_samples.csv \
  --config config/qc_default.toml --out data/processed/qc_sim_seed1
```

## Run it on your own data

After the installation above (the first command and PLINK 2), one command runs the whole QC:
sample-sheet checks, variant filters, sample checks, PCA, kinship and the report. It runs on
your computer and sends no data anywhere. **If your data are private, the QC is safe to run: 
it sends nothing. Keep the data and reports outside this repository, and don't use the AI review 
or give an AI agent access to them**

**1. Prepare two files** in a folder outside the repository, here `../my_project`:

- **A VCF** (`.vcf` or `.vcf.gz`) with a genotype (`GT`) and read depth (`DP`) for each sample.
  Genotypes without `DP` are set to missing; a VCF with no `DP` at all stops the run.
- **A sample sheet:** a comma-separated CSV file (in Excel: "CSV UTF-8", and check that the
  separator is a comma, not a semicolon). `sample_id` must match the sample names in the VCF.
  Samples from the same individual share an `individual_id`: that is how you declare
  replicates. `sex` (`M`, `F` or `unknown`) and `batch` are optional columns.

```csv
sample_id,individual_id,sampling_group,sex,batch
bird01_L1,bird01,captive,F,lane1
bird01_L2,bird01,captive,F,lane2
bird02_L1,bird02,wild,unknown,lane1
```

**2. Check the chromosome names.** This lists each name and its number of sites:

```bash
gzip -cdf ../my_project/my_variants.vcf.gz | grep -v '^#' | cut -f1 | sort | uniq -c
```

> [!IMPORTANT]
> PLINK 2 assumes human chromosomes, and can silently leave out sites on chromosomes such as
> `chr24`. **The QC checks for this: it stops and lists any such names.** These are `X`, `Y`,
> `M` and `MT` (also as `chrX` and so on), `chr` with a number outside 1 to 22, and a few rarer
> ones. Rename autosomes in a
> copy of your VCF (for example `chr24` to `contig_24`), and exclude sex chromosomes and
> mitochondria in the config. The QC can't recognise every sex chromosome: `chrZ` and `chrW`
> don't stop the run. Names that are only a number (`24`) are safe.
> See [chromosome names](docs/usage.md#chromosome-names).

**3. Copy the config and run the QC** from the repository folder. Review the thresholds in your
copy first: the defaults are starting points and may not suit your data.

```bash
cp config/qc_default.toml ../my_project/my_config.toml
.venv/Scripts/sciagent qc --vcf ../my_project/my_variants.vcf.gz \
  --samples ../my_project/my_samples.csv \
  --config ../my_project/my_config.toml --out ../my_project/report
```

**4. Read the report** (Markdown or PDF) in `../my_project/report`. Start with the summary
(section 1), then look at the flags for samples (section 5) and pairs (section 7). A flag is a
reason to look closer, not a verdict. The QC never removes a sample: you decide, and section 10
is there for your approval. The folder also holds the filtered VCF and a provenance record.

With the default settings, groups of fewer than 5 individuals are not checked for
heterozygosity, and sample and pair checks need at least 1,000 sites after filtering. The
largest dataset run so far has 141 samples and 26,454 SNPs; whole-genome VCFs are untested.

More: [all options and common errors](docs/usage.md#running-qc-on-your-own-data),
[checking a report](docs/usage.md#checking-a-report-reviewer-tools), and
[evals, tests and the repository structure](docs/usage.md).

## Limitations

- Catch rates come from one simulation design. They do not show performance on real data, or
  on populations with weaker structure between groups.
- Several thresholds are assumptions or parameters without a published benchmark.
- Only Windows is tested.
- This is a research prototype. Its flags need review by someone who knows the data.

## Roadmap

Each slice must work end to end and be evaluated before shared parts are extracted into the
reusable foundation.

1. **Slice 1, genomics QC assistant:** complete and frozen.
2. **Slice 2, kinship and pedigree consistency:** compare pedigree-based and genomic
   relatedness, flag possible sample swaps and parentage errors, and rank hypotheses with
   evidence for human review.
3. **Slice 3, breeding decision support:** prepare and check inputs for established tools
   (for example mean kinship and optimal contribution selection), compare scenarios and explain
   trade-offs. The system never chooses breeding pairs: established algorithms optimise, and
   the population manager decides.

Agreed next steps for Slice 1's tools are in the [backlog](tickets/backlog.md).

## Where to look

| To see | Open |
|---|---|
| The QC checks and eval scoring | [`src/sciagent/`](src/sciagent/) |
| How checks are tested | [`tests/`](tests/) |
| The tools an LLM can call | [`src/sciagent/mcpserver.py`](src/sciagent/mcpserver.py) |
| What was decided, and why | [`docs/decisions.md`](docs/decisions.md) |
| What comes next | [`tickets/backlog.md`](tickets/backlog.md) |

## Credits and licence

This project's code and documents: MIT, see [LICENSE](LICENSE). Most skills in
`.claude/skills/` come from [mattpocock/skills](https://github.com/mattpocock/skills);
`scientific-review` was designed for this project. See [third-party notices](THIRD_PARTY_NOTICES.md).
