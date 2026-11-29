# How this project keeps AI honest: a one-page explainer

This project works towards AI assistants for genetics in conservation breeding. The first job is
quality control (QC) of DNA data: finding samples that were swapped, duplicated, contaminated
or poorly sequenced before anyone draws conclusions from them. Three rules are meant to
keep such an assistant trustworthy. For the general terms (model, tools, agent, evals), see this
[reference card](figures/ai-system-building-blocks.png); it describes AI systems in
general, not only what this project has built.

## 1. Code does the maths, the AI does not

A large language model (LLM) writes by predicting likely text. That makes it good at
explaining, summarising and asking the right question. But it is not a calculator. A
kinship value or a heterozygosity value "worked out" in text can look right and still be
wrong, and it may come out differently the next time.

So every number comes from tested code or established tools (such as PLINK 2). The same data
gives the same answer every time. Each tool is first checked on a tiny dataset where the
correct answer is known. Each result also records exactly which files, settings and software
versions produced it, so anyone can trace and repeat it.

The AI's role is to call these tools and explain what they return. In the project's demo, an
AI reviewer recomputed seven kinship values through the tools, and all seven matched the
report ([`mcp-demo.md`](mcp-demo.md)).

## 2. Planted errors measure how well the checks work

A lab assay is trusted because it is run with positive and negative controls. This project
does the same for software:

1. **Simulate** a population whose true family tree and genotypes are known.
2. **Plant** one known problem: two samples swapped, an animal sequenced twice under two
   names, a sample contaminated with another's DNA, a sample sequenced too thinly.
3. **Run** the QC, and count whether the problem was caught.
4. **Repeat** this on many datasets, and also run clean datasets to count false alarms.

Results from the approved run ([`config_20261125T115528`](../evals/results/config_20261125T115528.md);
10 simulated datasets per case, plus 10 clean datasets; swaps are counted per swapped sample):

| Planted problem | Caught |
|---|---|
| Animal sequenced twice under two names | 10 of 10 |
| Sample swap between sampling groups (not linked to relatives) | 13 of 13 |
| Contamination of 10% / 30% | 7 of 10 / 10 of 10 |
| Sample swap within a group, not linked (cannot be detected; a negative control) | 0 of 11 |
| **Clean data: samples wrongly flagged** | **26 of 790 (3.3%)** |

The negative control matters. A swap between two unrelated animals of the same group leaves
no trace in the data, so a check that "caught" it would be suspicious. The results are
measurements on simulated data only. They do not show performance on real data: the one
run on real data so far had no known answers.

## 3. The AI may prepare, never decide

- **No management decisions.** The AI never selects breeding pairs, removes animals or
  samples, or gives a final recommendation. Every report ends with a section that a person
  must approve. In the demo, the AI reviewer ended with: "These are your decisions; I'm not
  recommending that either sample be removed or kept."
- **Read-only tools.** The tools an AI can call read data and reports but cannot change them.
  The server that offers them (built with the Model Context Protocol, MCP, a standard way for
  an AI to call tools) only opens folders it has been given.
- **Public and simulated data only.** Private, institutional or studbook data is never sent
  to an AI service.
- **No invented methods.** Every analytical choice is labelled as a decision by the
  responsible scientist, standard practice with a source, an unvalidated assumption, or a
  threshold that needs testing. When a choice has not been made, the AI stops and asks.

## What this does not show yet

The AI reviewer has been demonstrated once, not measured. In that demo it correctly called
the planted problem real, and it left a flag on a clean sample open for a person to judge,
rather than calling it an error. It also knew in advance which sample was planted, so this
was not a blind test. A blind, repeated measurement of the AI reviewer has not been done.

## The building blocks of an AI system

This figure shows how the parts of an AI system fit together **in general**, each with an
analogy from the lab. The table below it shows which parts this project has built.

![How the building blocks of an AI system fit together, each with an analogy from the lab: for example, the model is a smart new postdoc, tools are lab equipment, and evals are positive and negative controls](figures/ai-system-building-blocks-slide.png)

| Building block | In this project | Built? |
|---|---|---|
| Model and context | An LLM coding agent with project instructions, the glossary and an analysis spec | Yes, for the agent that builds this repository |
| Instructions | [`CLAUDE.md`](../CLAUDE.md) (always loaded) and project skills (loaded when relevant) | Yes |
| Tools | Tested Python and PLINK 2 behind a command line, and a read-only MCP server | Yes |
| Orchestration | A fixed QC workflow; an agent that investigates flagged samples | Workflow yes; agent not built |
| Quality | Known-answer tests, planted-error evals, a sensitivity analysis, independent code and scientific review | Yes for the QC; a measured eval of the AI reviewer is not built |
| Oversight | An approval section in every report; the director approves every method | Yes |
