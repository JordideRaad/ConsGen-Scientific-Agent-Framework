# 30: First QC run on real public data (Baer's Pochard ddRAD)

**What to build:** make `sciagent qc` run on the Baer's Pochard VCF of Chaille et al. 2024
(J Hered 115(1):19–31, doi:10.1093/jhered/esad069; Dryad doi:10.5061/dryad.6t1g1jx3m, CC0),
then run it and review the report as a first observation (no truth file, so no catch rates).

These are unresolved QC observations on data the authors had already filtered, not
findings about individual birds, the study or its pedigree: there is no truth file.

Facts from the files (checked 2026-11-28): Stacks v2.41 de novo; 141 captive birds from 21
North American facilities, no wild birds; 26,454 SNPs, all `PASS`, already filtered by the
authors (MAF ≥ 0.02, r = 0.90) and one SNP per catalog locus; CHROM is the Stacks catalog
locus number (2 to 2,872,665); no sex or batch information in the files.

Problem: PLINK 2 assumes human chromosomes. On this VCF it stops with "Invalid chromosome code
'29'", and loci 23–26 would be read as X, Y, XY and MT.

Decisions (director, 2026-11-28, conversation):
- DECISION: fix in code. In the PLINK 2 working files only, a contig name made only of digits
  gets a prefix (`29` -> `loc29`). The input VCF, the filtered VCF and the report keep the
  original names; the report states that the prefix was used.
- DECISION: sample sheet with one sampling group `captive_NA`; `sample_id` = `individual_id`
  = studbook number as in the VCF (e.g. `024`); sex `unknown`; batch `lane1` (one NovaSeq lane).
- DECISION: Z/W loci cannot be identified (de novo, no sex data). All loci stay in; the
  report records this as an ASSUMPTION/limitation.
- DECISION: run with `config/qc_default.toml` unchanged; the report says the input was
  already filtered by the authors.

**Blocked by:** None

**Status:** done (approved by the director, 2026-11-28)

- [x] test (known answer): numeric contig names are prefixed in every PLINK 2 working VCF;
  other names are unchanged
- [x] test (planted error): a VCF with numeric contigs, including 23–26 and one above 26,
  runs through `sciagent qc` (before the fix it stops on PLINK 2)
- [x] test: a prefixed name that collides with an existing contig name stops the run with
  a clear message
- [x] report states the prefix rule when it was used
- [x] raw files in `data/raw/baers_pochard/` (read-only, not committed), documented in
  `data/README.md` with source, licence, SHA-256 and date; sample sheet in
  `data/intermediate/baers_pochard/`
- [x] QC run, `scientific-review` on the report, first-observation summary for the director

## Review fixes (director, 2026-11-28, after the scientific review of the first run)

Order: B1, then the small fixes, then `code-review`, commit, rerun, review.

- **B1** DECISION: an undeclared pair is a *duplicate* only if KING is at duplicate level AND
  concordance >= T19 (new threshold `duplicate_min_concordance`; T10 = 0.95 still
  checks declared replicates). Otherwise the evidence reads "probably close relatives, check
  against the pedigree" (kind "needs review"), and the "not declared as replicates / fix the
  sample sheet" warning lists true duplicates only. T19: PARAMETER (DECISION, director,
  2026-11-28). First set to 0.98; the eval tests showed simulated true duplicates below it,
  so **T19 = 0.95, equal to T10, for now** (DECISION, director, 2026-11-28). Basis:
  measured concordance: declared replicates in the full-size simulation (seed 27) 0.981–0.983, planted undeclared duplicates in the mini eval 0.971 and 0.984; Baer's Pochard 185–199 0.953 (0.961 at DP ≥ 20), 053 with 187/188/190 0.83–0.85. No replicate benchmark exists for real ddRAD data from this study. No published benchmark yet: literature source open in
  `docs/threshold-sources.md`. To be included in the sensitivity analysis.
- **185–199 is borderline** (DECISION, director, 2026-11-28): concordance 0.953, just above
  T19 = 0.95, so it is reported as a duplicate finding; it cannot be resolved without a
  replicate benchmark or the studbook. Noted in the dataset file (section 9 of the report).
- **C3** DECISION: order candidate explanations by evidence. Extreme kinship pattern: if the
  sample is flagged less heterozygous (F_HOM above its group's range), low heterozygosity
  first; otherwise a founder from another source population or lineage first, then low
  heterozygosity, then chance. A duplicate-level pair below T19 offers contamination only
  when a sample of the pair is flagged more heterozygous (F_HOM below its group's range).
  The report states only what its own tools computed (no rare-allele claims).
- **D3** DECISION: the dataset limitations come from a separate dataset file passed with a
  new `--dataset` option (`config/datasets/baers_pochard.toml`).
- **C6** approved: the report says when LD pruning removed no sites, and section 9's
  "linked SNPs remain" line is adjusted.
- Spec, decision log and glossary ("contig", "catalog locus") updates approved.
- Small fixes approved, test-first: the prefix line names the input and filtered VCFs only;
  the name-clash check also on the reviewer-tools path; direct tests that the PLINK 2
  working VCF has `loc` names and the filtered VCF keeps the original names; section 8's
  T10 sensitivity claim and "T1 to T15" corrected.
- Later tickets: C1, a sensitivity run of T1 and T2 on this dataset (after the rerun); a
  rare-allele count per sample and PCA evidence for the explanations, with the PCA on
  unrelated individuals (KING below second degree), relatives projected onto it, and only
  then an outlier rule.

- [x] B1  - [x] C3  - [x] D3  - [x] C6  - [x] docs  - [x] small fixes

## Numbers from the runs (copied from local, uncommitted reports)

From the rerun's report (commit `f791ab8`, clean tree): 141 samples; 26,454 sites in,
12,005 retained; removed in filter order: 0 not biallelic SNPs, 8,449 site call rate, 35
minor allele frequency, 1,643 heterozygote excess, 4,322 maximum mean depth; 7 sample
flags and 7 pair flags. LD pruning removed no sites (every contig holds one retained
site). The PCA on unrelated individuals was not assessed (2 unrelated individuals,
minimum 10).

From the AI scientific review of the first run, which recomputed the filters from the
VCF with its own scripts: without the minimum-genotype-depth mask (T1), no site has a
call rate below 0.90, so the mask causes every call-rate removal. In that first report,
the summary and section 3 suggested fixing the sample sheet for all four undeclared
duplicate-level pairs, including the three that section 7 listed as needing review.
