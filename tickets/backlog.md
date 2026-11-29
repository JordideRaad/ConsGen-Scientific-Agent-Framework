# Backlog

Work agreed but not started. Each item becomes a ticket only when the director asks for it.
Added by the director on 2026-11-28, after ticket 30 (the first run on real public data).
Slice 1 is frozen after ticket 30 (DECISION, director, 2026-11-28).

1. **Duplicates and close relatives in inbred populations, with a real replicate benchmark.**
   In the Baer's Pochard data, some pairs that may be close relatives (not confirmed against a
   pedigree) reach the KING duplicate bin (concordance 0.83–0.85) and 185–199 sits just above T19 = 0.95 (0.953). Concordance alone does not
   separate them; candidates include the share of opposite homozygotes (IBS0). Needs declared
   replicates of real ddRAD data to set T19 (ticket 30, B1).
2. **Sensitivity run of T1 and T2 on the Baer's Pochard data** (review finding C1): the depth
   mask causes all 8,449 call-rate removals and T2 removes 4,322 sites without a paralog
   signal. Add T19 variants to `evals/sensitivity.toml` (T19 is a PARAMETER not yet varied).
3. **Rare-allele count per sample, and PCA evidence for the candidate explanations** (C3):
   the PCA on unrelated individuals (KING below second degree) with relatives projected onto
   it, and only then an outlier rule.
4. **Chromosome naming beyond numbers:** done in
   [ticket 32](slice1/32-human-chromosome-names.md), which stops the run on names that PLINK 2
   reads as human chromosomes. Not planned: renaming them automatically.
5. **Blind pilot of the AI reviewer** (A3): which LLM and how it is called, how many reports,
   scoring, and how blindness is enforced.
6. **A literature source for T19** (`docs/threshold-sources.md`, T19).
7. **`check kinship` after a QC run with excluded contigs:** it stops if the input VCF has a
   name such as `chrM`, because it recomputes KING on the whole VCF
   ([ticket 32](slice1/32-human-chromosome-names.md)). Whether the full set should follow the
   QC's chromosome selection is a method choice.
8. **Different spellings of one autosome:** PLINK 2 merges names such as `chr1`, `Chr1` and
   `chr01` in one VCF without a warning (ticket 32).

## Ideas for project skills (not agreed work)

Possible skills for later slices: `scientific-grilling`, `analysis-planning`,
`data-validation`, `vcf-qc-report`, `eval-case-design`, `bio-tool-wrapping`,
`provenance-record`, `kinship-consistency-check`, `biological-plausibility`,
`glossary-guard`, `breeding-scenario-brief` (never selects pairs),
`human-approval-brief`, `literature-evidence`, `data-steward-audit`,
`responsible-ai-explainer` and `sensitivity-analysis`.

## Possible later slices (from the earlier roadmap; not agreed work)

- **Slice 2, kinship and pedigree consistency checker:** compares pedigree-based and
  genomic relatedness, flags inconsistencies (possible sample swaps, parentage errors) and
  ranks hypotheses with evidence for human review.
- **Slice 3, breeding decision support:** prepares and checks inputs for established tools
  (for example mean-kinship-based approaches and optimal contribution selection), compares
  scenarios and explains trade-offs. The system never chooses breeding pairs.
- **Later:** a read-only SQL audit of sample and individual records; literature and
  protocol retrieval with source traceability; extracting the shared foundation
  (knowledge base, skills, tool wrappers, eval harness) into a reusable template.
