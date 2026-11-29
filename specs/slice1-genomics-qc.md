# Spec: Slice 1, genomics QC (deterministic core)

- Status: approved by the director, 2026-11-20
- Date: 2026-11-20
- Target: 28 November 2026
- Decisions from: grill-with-docs session on Slice 1, 2026-11-20 (questions Q1 to Q22,
  cited below as "G-Qn"), ADR 0001, `knowledge/GLOSSARY.md`

Every analytical choice is labelled `DECISION`, `STANDARD`, `ASSUMPTION` or `PARAMETER`
(CLAUDE.md rule 2). Terms in *italics* are defined in the glossary.

## Problem Statement

A conservation geneticist receives a population-genomic SNP dataset (a VCF plus a sample
sheet) and must decide whether the data can be trusted before using it for kinship,
inbreeding or breeding decisions. Problems such as a sample swap, an undeclared
*duplicate*, a contaminated library, a failed low-depth *sample* or collapsed paralogous
loci do not crash any script. They silently change heterozygosity, kinship and, later, a
breeding recommendation. Doing the checks by hand is slow, easy to do inconsistently and
hard to trace afterwards. There is also no measured evidence of how often a given set of
checks actually catches each kind of problem.

## Solution

One command runs a fixed, deterministic QC workflow on a VCF and a sample sheet. It
validates the sample sheet, applies variant-level filters, runs sample-level and
pair-level checks, and writes a Markdown report with figures and a provenance record. The
report flags samples and pairs with the evidence and the threshold used, never removes a
sample, labels every analytical choice, and ends with a section that needs the director's
approval.

A second command runs an eval suite: it simulates datasets with known relatives and
deliberately planted errors, runs the QC workflow on each, and reports per error type how
often the problem was caught, and how often clean data was flagged by mistake.

The agent that investigates flagged samples is not part of this spec; it comes after
28 November and will be measured against this baseline (DECISION, G-Q1). A read-only MCP
server over the reviewer tools was moved into Slice 1 as ticket 27 (DECISION, director,
2026-11-28).

## User Stories

### Running QC

1. As the director, I want to run QC with one command on a VCF, a sample sheet and a config
   file, so that every dataset is checked the same way.
2. As the director, I want all thresholds in a single config file, so that I can see and
   change every PARAMETER without editing code.
3. As the director, I want the run to stop with a clear message when an input file is
   missing, unreadable or in the wrong format, so that I know exactly what to fix.
4. As the director, I want the run to stop with a clear message when PLINK 2 cannot be
   found, naming the three places it looked, so that I can fix the set-up quickly.
5. As the director, I want the run to write only into the output folder I choose and never
   touch the input files, so that raw data stays read-only.
6. As the director, I want the same inputs and config to give the same outputs every time,
   so that results are reproducible.

### Sample-sheet validation

7. As the director, I want the tool to check that the sample sheet has the required columns
   (`sample_id`, `individual_id`, `sampling_group`), so that a malformed sheet is caught
   before any analysis.
8. As the director, I want samples that are in the VCF but not in the sheet, and samples
   that are in the sheet but not in the VCF, to be listed, so that ID mismatches are found
   immediately.
9. As the director, I want empty and duplicated `sample_id` values to be reported, so that
   ambiguous sample identities are caught.
10. As the director, I want samples that share an `individual_id` to be recognised as
    declared *replicates*, so that the tool knows which pairs should match.
11. As the director, I want optional `sex` and `batch` columns to be validated (allowed
    values, empty fields) and summarised, so that metadata problems are visible even though
    they are not genetically tested in this slice.
12. As the director, I want *sampling groups* with fewer samples than the minimum group
    size to be reported as "too small to assess", so that their samples are not silently
    flagged or silently passed.

### Variant QC

13. As the director, I want only biallelic SNPs to be kept, so that the downstream
    statistics have a clear meaning.
14. As the director, I want genotypes with depth below the minimum to be set to missing,
    so that unreliable calls do not distort heterozygosity or kinship.
15. As the director, I want site filters (call rate, minor allele frequency, heterozygote
    excess per sampling group, maximum mean depth) to be computed without samples whose
    missingness is extreme, so that a few failed samples do not decide which sites are
    kept.
16. As the director, I want a table of how many sites each filter removed, in the order
    applied, so that I can judge whether a filter is too strict or too lax.
17. As the director, I want heterozygote excess to be tested within each sampling group,
    so that population structure does not create false HWE failures (Wahlund effect).
18. As the director, I want the report to state which variant-level properties of the
    input remain (for example linkage between nearby SNPs), so that I know what could still
    bias heterozygosity and kinship.

### Sample checks

19. As the director, I want each sample's missingness reported and flagged above the
    threshold, so that failed or low-quality libraries are visible.
20. As the director, I want each sample's mean depth reported, so that I can relate
    missingness and heterozygosity to sequencing effort.
21. As the director, I want heterozygosity outliers judged against the sample's own
    sampling group, using that group's allele frequencies, so that genuine differences in
    diversity between groups are not flagged as errors.
22. As the director, I want every flag to show the sample, the check, the value, the
    threshold and the evidence, so that I can verify each flag myself.

### Pair checks (relatedness sanity)

23. As the director, I want KING-robust kinship for all sample pairs, classified into
    degree bins, so that duplicates and close relatives are identified with an established
    method.
24. As the director, I want genotype concordance for declared replicate pairs and for any
    pair at duplicate level, so that a second, independent line of evidence supports each
    duplicate or replicate finding.
25. As the director, I want undeclared duplicate-level pairs flagged as a *duplicate*
    finding, so that one individual entered twice, or a swap, is caught.
26. As the director, I want declared replicate pairs that do not match flagged as a
    *replicate discordance* finding, so that swaps and contamination among replicates are
    caught.
27. As the director, I want first- or second-degree pairs that span different sampling
    groups flagged as "needs review", so that I can check whether they reflect a
    translocation or exchange, or an error.
28. As the director, I want samples with an extreme kinship pattern (strongly negative
    kinship to many others) flagged as "needs review", so that possible contamination or
    unexpected structure is examined.
29. As the director, I want first- and second-degree pairs within a sampling group listed
    for information but not flagged, so that expected family structure is not presented as
    a problem.

### Report and provenance

30. As the director, I want a Markdown report with a fixed set of sections, so that every
    report can be read and compared the same way.
31. As the director, I want figures (for example heterozygosity against missingness, the
    kinship distribution, depth per sample), so that patterns are visible at a glance.
32. As the director, I want the report to list every analytical choice with its label
    (DECISION, STANDARD, ASSUMPTION, PARAMETER), so that I can see what still needs
    validation.
33. As the director, I want the report to end with a "Needs director approval" section, so
    that nothing leaves the system without my sign-off.
34. As the director, I want a provenance record with input file checksums, all parameters,
    the PLINK 2 build string, Python and package versions and the git commit, so that every
    result can be traced and reproduced.
35. As the director, I want the report to say plainly when a check could not run (for
    example a group too small), so that a missing check is never mistaken for a pass.

### Simulation

36. As the director, I want simulated datasets with three sampling groups, known relatives
    and declared replicates, so that the correct answer is known for every check.
37. As the director, I want read-level simulation (depth per genotype, reads per allele,
    then a genotype call), so that depth-dependent errors, contamination and low-depth
    samples behave realistically.
38. As the director, I want every simulated dataset to come with a truth file listing the
    pedigree, the replicates and each planted error with its strength, so that eval scoring
    is objective.
39. As the director, I want simulation sizes and rates in a config file and every dataset
    reproducible from its seed, so that datasets never need to be committed.
40. As the director, I want each planted error type to be switchable on its own, so that
    each error can be measured without interference from others.

### Evals

41. As the director, I want one command to run the full eval suite, so that catch rates
    can be re-measured after any change.
42. As the director, I want each error type run on 10 seeds, so that catch rates reflect
    variation between datasets rather than a single lucky case.
43. As the director, I want a planted error counted as caught only when the expected check
    flagged the planted sample or pair, and flags from other checks counted separately, so
    that the right check gets the credit.
44. As the director, I want false-positive rates measured on clean datasets, so that I
    know the cost of each threshold.
45. As the director, I want two strength levels for contamination and low depth, so that I
    can see where detection starts to fail.
46. As the director, I want a within-group swap included as a known-undetectable control,
    so that the eval documents the limits of this slice honestly.
47. As the director, I want eval summary tables with provenance committed to the
    repository and linked from the README, so that the results are published.
48. As the director, I want a one-at-a-time sensitivity analysis on the most uncertain
    thresholds, so that I can see how much the results depend on them.

### Development and maintenance

49. As the director, I want every check to have a known-answer test and a planted-error
    test, so that I can trust each check independently.
50. As the director, I want tests that need PLINK 2 to be skipped with a clear message
    (not passed) when PLINK 2 is missing, with the skip count visible, so that a missing
    tool never looks like a passing test.
51. As the director, I want the code to be readable enough to explain line by line, so that I
    can fully own the analysis.

## Implementation Decisions

### Overall shape

- A fixed workflow, not an agent (DECISION, G-Q1; README principle 2).
- Command line: `sciagent qc --vcf --samples --config --out` and
  `sciagent eval --config` (DECISION, G-Q22). Each command is a thin wrapper around one
  Python function (see Testing Decisions, seams). Added later: `sciagent sensitivity --config`
  (ticket 13) and `sciagent simulate --seed --out [--config]`, which writes one clean
  simulated dataset for a first QC run (DECISION, director, 2026-11-23, ticket 15).
- Thresholds live in a TOML config file; simulation and eval settings in their own TOML
  config files (DECISION, G-Q14, G-Q22).

### Modules

1. **PLINK 2 locator and runner.** Finds the binary in this order: the `PLINK2`
   environment variable, the project's local tools folder, then `PATH` (DECISION, G-Q19,
   ADR 0001). Runs PLINK 2 with explicit arguments, captures its log, records the build
   string, and turns a non-zero exit into an error message that quotes the relevant log
   lines.
2. **VCF reader.** Our own small parser for plain and gzipped VCF that reads sample names,
   CHROM, POS, REF, ALT and the FORMAT fields GT and DP (DECISION, G-Q12). No indexed
   access. Returns genotype and depth arrays (numpy). AD is not read: no QC check uses it
   (DECISION, director, 2026-11-21); the simulator still writes it. Half-call genotypes
   are refused, as PLINK 2 does by default (DECISION, director, 2026-11-21).
3. **Sample-sheet validator.** Reads the CSV and returns a list of findings (missing
   columns, ID mismatches with the VCF, empty or duplicated IDs, invalid optional values,
   groups below the minimum size). Required columns `sample_id`, `individual_id`,
   `sampling_group`; optional `sex` (M, F, unknown) and `batch` (DECISION, G-Q11).
4. **Variant QC.** Runs the two-stage procedure below and returns the filtered variant set
   (written to the output folder) and the per-filter removal counts.
5. **Sample checks.** Missingness, mean depth and heterozygosity per sample.
6. **Pair checks.** KING-robust kinship via PLINK 2, degree bins, genotype concordance and
   the four pair flags.
7. **Report writer.** Builds the Markdown report and figures (matplotlib) from the QC
   result. Contains no calculations of its own.
8. **Provenance recorder.** Writes the provenance record for every run.
9. **Simulator.** Produces a VCF, a sample sheet and a truth file from a simulation config
   and a seed.
10. **Eval runner.** Simulates, runs QC, scores against the truth, and writes summary
    tables.

### QC procedure (two-stage; DECISION, G-Q5 option B, G-Q7, G-Q8 option B)

1. Keep biallelic SNPs only. Set genotypes with DP below T1 to missing.
2. Compute sample missingness on these sites.
3. Compute the site filters using only samples with missingness at or below T6:
   site call rate (T3), minor allele frequency (T4), heterozygote excess per sampling
   group (T5, tested only in groups of at least T12 individuals) and maximum mean site depth
   (T2). Record the sites removed by each filter, in order.
4. Run all sample and pair checks on the retained sites, using all samples. No sample is
   ever removed from the output (CLAUDE.md rule 4); leaving a sample out of the site
   statistics in step 3 is an analytical step and is stated in the report.

- One SNP per RAD locus, or LD pruning, is not applied to the QC checks (ASSUMPTION,
  G-Q7). KING-robust does not strictly require pruning, and the simulated data has no RAD
  loci. Revisit with the Baer's Pochard data. LD pruning is applied to the PCA only (T14;
  see Slice 1 extension).
- Heterozygosity is computed per sampling group, with allele frequencies from that group's
  samples retained in step 3, passed to PLINK 2 (`--freq`, then `--read-freq`) (DECISION,
  G-Q18), without the small-sample correction, because PLINK 2's `small-sample` modifier
  overrides `--read-freq` (DECISION, director, 2026-11-21). Relatives are kept in the frequency
  calculation (ASSUMPTION, G-Q18): removing them would shrink the groups too far.
- The VCF carries no pedigree, so PLINK 2 treats all samples as founders. This is
  intended.
- How PLINK 2's `--vcf-min-dp` treats a missing DP field is undocumented (ADR 0001). The
  depth mask is applied by our own code, from the DP values our reader returns, so the
  behaviour is defined and tested by us; a missing DP is treated as missing genotype
  (DECISION, director, spec review 2026-11-20).

### Thresholds (starting values; all PARAMETER; DECISION G-Q13, G-Q17)

| ID | Threshold | Start value | Basis |
|---|---|---|---|
| T1 | Minimum genotype depth (DP); below it the call is masked | 5 | O'Leary et al. 2018 (Mol Ecol 27:3193) discuss genotype depth filters in RAD data. ASSUMPTION for the exact value |
| T2 | Maximum mean site depth | > 2 × the median of mean site depth | O'Leary et al. 2018 (high depth as a paralog signal; they give 2 × the mode, after Willis et al. 2017, or the 90th quantile). The median is kept (DECISION, director, 2026-11-23): ASSUMPTION for the median and the multiplier |
| T3 | Minimum site call rate | 0.90 | PLINK 2 `--geno` default 0.1. Related: Chaille et al. 2024 (J Hered 115:19) keep loci shared by ≥ 90% of each population, a per-population locus filter |
| T4 | Minimum minor allele frequency | 0.02 | Chaille et al. 2024 |
| T5 | Heterozygote excess per sampling group (exact test, mid-p) | p < 0.001 in any group | ASSUMPTION. Paralog filtering via heterozygote excess: O'Leary et al. 2018; McKinney et al. 2017 (Mol Ecol Resour 17:656) |
| T6 | Lax sample missingness: excluded from site statistics only | > 0.50 | ASSUMPTION |
| T7 | Sample missingness flag | > 0.20 | PARAMETER. Marees et al. 2018 (Int J Methods Psychiatr Res 27:e1608): a relaxed first pass at 0.2; O'Leary et al. 2018: RAD examples allow 25% to 70% per individual. Stricter in GWAS arrays (Anderson et al. 2010: 3–7%) (DECISION, director, 2026-11-23) |
| T8 | Heterozygosity outlier, within the sampling group | outside median ± 3 scaled MAD (MAD × 1.4826) | Robust version of the ± 3 SD rule in Anderson et al. 2010 and Marees et al. 2018; scaled MAD: Leys et al. 2013 (J Exp Soc Psychol 49:764; b = 1.4826 under normality; they suggest 2.5 by default and call 3 "very conservative") (DECISION, director, 2026-11-21). ASSUMPTION for the value 3. Optional floor on the scaled MAD (`het_outlier_min_scaled_mad`, default 0 = no floor): PARAMETER (DECISION, director, 2026-11-22) |
| T9 | KING degree bins | 0.354 / 0.177 / 0.0884 / 0.0442 | Manichaikul et al. 2010 (Bioinformatics 26:2867). STANDARD |
| T10 | Replicate concordance: share of identical non-missing genotypes | ≥ 0.95 counts as the same individual | ASSUMPTION; used together with KING |
| T11 | Extreme kinship pattern: median kinship to the site-statistic samples of the same sampling group (declared replicates left out; DECISION, director, 2026-11-21) | < −0.05 | ASSUMPTION; weakest value, no published basis |
| T12 | Minimum sampling group size for HWE and heterozygosity checks, in individuals (replicates count once) | 5 | ASSUMPTION for the value; counting individuals is a DECISION (director, 2026-11-21) |
| T13 | Minimum retained sites for the sample and pair checks; below it they report "too few sites to assess" and raise no flags (ticket 14) | 1,000, one value for all checks, counted over the whole dataset | PARAMETER (DECISION, director, 2026-11-22); counting over the whole dataset is an ASSUMPTION; a data-based value (thinning clean datasets) is planned |
| T14 | LD pruning for the PCA only (PLINK 2 `--indep-pairwise`): window, step, r² (`pca_ld_window`, `pca_ld_step`, `pca_ld_max_r2`) | 50 SNPs, step 5, r² > 0.2 | STANDARD for the method (Anderson et al. 2010: `--indep-pairwise 50 5 0.2`, "typically taken as r2 > 0.2"; PLINK 2 `--pca` help); PARAMETER for the values (DECISION, director, 2026-11-23; Slice 1 extension) |
| T15 | Minimum individuals for the PCA (one sample per individual) | 10 | PARAMETER (DECISION, director, 2026-11-23, Q19). Reason: sampling noise alone gives an expected r² of about 1/n between unlinked sites (Hudson 1985, via "Estimating linkage disequilibrium from genotypes under Hardy-Weinberg equilibrium", PMC7045472), so with few individuals the noise approaches the r² threshold of T14 (ASSUMPTION). Its range starts at 4, because PC1 to PC3 are drawn |
| T16 | Stricter genotype depth for the evidence of a heterozygosity flag (F_HOM recomputed at it) | DP 10 | PARAMETER (DECISION, director, 2026-11-24; ticket 20) |
| T17 | Minimum shared sites for a pair's kinship; below it the pair is "not assessed" | 1,000 | PARAMETER (DECISION, director, 2026-11-24; ticket 20) |
| T18 | Relative rule for the extreme kinship pattern: k in "below the group's median of the per-sample medians minus k x scaled MAD" (no floor); 0 = the absolute rule (T11). Optional: a config without it keeps the absolute rule | 3 | PARAMETER (DECISION, director, 2026-11-24, ticket 24; k = 3 the default: DECISION, director, 2026-11-25, ticket 26) |
| T19 | Concordance for an undeclared duplicate-level pair to be a *duplicate*; below it the pair is "probably close relatives, check against the pedigree" (needs review). T10 still checks declared replicates | ≥ 0.95 | PARAMETER, equal to T10 for now (DECISION, director, 2026-11-28, ticket 30); basis: measured concordance: declared replicates in the full-size simulation (seed 27) 0.981–0.983, planted undeclared duplicates in the mini eval 0.971 and 0.984; Baer's Pochard 185–199 0.953 (0.961 at DP ≥ 20), 053 with 187/188/190 0.83–0.85. No replicate benchmark exists for real ddRAD data from this study; no published benchmark yet (`docs/threshold-sources.md`); to be included in the sensitivity analysis |

The cited sources were verified on 2026-11-23: each reference was read and checked for
the value it recommends. Quotes and the copies read are in `docs/threshold-sources.md`; the
wording of T2, T3, T7 and T8 above follows the director's decisions on the findings
(2026-11-23). No value changed.

**Sensitivity analysis** (DECISION, G-Q13, G-Q17): T1, T4, T5 and T8, one at a time,
each halved and doubled; report the change in catch rates, false-positive rates and the
number of flagged samples. T11 is not varied (not applied once T18 > 0); T18 (the relative
T11 rule, baseline k = 3) at k = 2 and 4 instead (DECISION, director, 2026-11-25, ticket 26;
the comparison with the absolute rule runs from `evals/t11_rule.toml`). Also a floor on the scaled MAD of T8 at 0.015 and 0.020
(DECISION, director, 2026-11-22). T1 halved is 3 (for whole read depths "below 2.5" is
"below 3"). The eval's datasets are simulated once and every variant runs on the same ones.
The summary ranks the thresholds by their largest absolute change against the baseline in
any catch rate or in the false-positive share (DECISION, director, 2026-11-22).

### Flags

- **Findings** (an error is likely): sample-sheet errors, sample missingness above T7,
  heterozygosity outlier (T8), *duplicate* (KING at or above the duplicate bin and
  concordance at or above T19, not declared; below T19, "probably close relatives", needs review: DECISION, director, 2026-11-28, ticket 30), *replicate discordance* (declared replicates
  below the duplicate bin or below T10).
- **Needs review** (DECISION, G-Q9): a first- or second-degree pair spanning different
  sampling groups; a sample with an extreme kinship pattern (the relative rule, T18 > 0, the
  default since ticket 26; or with T18 = 0 the absolute rule, T11; under the relative rule a group whose medians have no spread, or with fewer than T12 median
  kinships, is not assessed; ticket 24).
- **Listed, not flagged:** first- and second-degree pairs within a sampling group, and
  third-degree pairs within a sampling group (DECISION, director, 2026-11-24; ticket 20).
  Pairs with fewer than T17 shared sites are not assessed and are listed by name; if their
  kinship is at duplicate level they are flagged "needs review" (possible duplicate on too few
  shared sites; DECISION, director, 2026-11-24). First- and second-degree values are not
  flagged there: on few sites unrelated pairs reach them by chance.
- **Could not be assessed:** checks skipped for groups smaller than T12; all sample and pair
  checks when fewer sites than T13 are retained ("too few sites to assess", with the number
  retained; 0 sites reads "no retained sites"). Sample-sheet validation and variant QC still
  run (DECISION, director, 2026-11-22).

### QC result (contract of the main function)

The main function returns a result containing: the sample-sheet findings; the per-filter
site removal counts; a per-sample table (missingness, mean depth, heterozygosity, flags
with value, threshold and evidence); a pair table (kinship, degree bin, concordance where
computed, flag); the list of checks that could not run; and the paths of the files written
(report, figures, filtered variant set, provenance record).

### Report (DECISION, G-Q16)

One Markdown report per run, and the same report as a PDF (ticket 18), with these
sections: 1 Summary; 2 Inputs and provenance; 3 Sample-sheet validation; 4 Variant QC
(chromosome selection, then sites removed per filter, in order); 5 Sample flags (with the
possible causes of a heterozygosity flag, per direction, when there is one; ticket 19);
6 Population structure (PCA; ticket 17, moved before relatedness in ticket 19); 7
Relatedness (flagged pairs, listed pairs; per sampling group the median kinships' count,
centre, scaled MAD and number below T11, ticket 26; why KING-robust can be strongly negative, pairs
that could not be estimated, and the 10 most negative pairs with the less heterozygous
sample's H_O, F_HOM, missingness and mean depth; ticket 19); 8 Analytical choices with
labels; 9 Limitations; 10 Needs director approval, on a page of its own in the PDF. With
figures: heterozygosity against missingness per sampling group, depth per sample, the
PCA (PC1 against PC2 and PC3), the kinship distribution, and KING-robust kinship against
the lower observed heterozygosity of each pair (DECISION, director, 2026-11-23 and
2026-11-24).

### Provenance

Every run records: input file paths and SHA-256 checksums, the full config, the PLINK 2
build string, Python and package versions, the git commit (and whether the working tree
had uncommitted changes), and the start and end time (CLAUDE.md rule 9).

### Simulation (DECISION, G-Q3 option C, G-Q14)

- Ancestry with msprime: three sampling groups split from a common ancestor, tuned for
  modest differentiation (Hudson's F_ST about 0.05 to 0.10; DECISION, director,
  2026-11-21). 25 individuals per group, about 10,000
  SNPs over 20 chromosomes of about 1 Morgan each (recombination rate 1.7e-7 per bp; DECISION,
  director, 2026-11-21) (all PARAMETER, in the simulation config).
- Known relatives: parent-offspring, full-sib and half-sib pairs within groups, built
  with msprime's fixed-pedigree model (it combines cleanly with the three-group
  demography; ticket 08). Design per population: full-sib families with sampled parents,
  paternal half-sib pairs, unrelated founders (ASSUMPTION; counts are PARAMETERs).
- Four declared replicate pairs.
- Read level: per genotype, depth drawn from a negative binomial (mean about 15,
  PARAMETER), reads per allele drawn from the true genotype with a small sequencing error
  rate (PARAMETER), then a genotype called from the allele depths. The VCF carries GT, DP
  and AD.
- Planted errors, each switchable on its own (DECISION, G-Q10):
  1. Undeclared duplicate: one individual sequenced twice under two individual IDs.
  2. Swap between groups: two samples from different sampling groups exchange labels.
  3. Swap within a group: known-undetectable control.
  4. Contamination: reads of one sample mixed with reads of another, at 10% and 30%.
  5. Low-depth sample: mean depth 4 and 8.
  6. Sample-sheet errors: an ID in the VCF but not the sheet and the reverse, an empty ID,
     a duplicated ID, an unknown sampling group.
  7. Paralog batch: a set of sites where two loci are collapsed into one (excess
     heterozygotes and raised depth); 200 sites per eval dataset (PARAMETER; DECISION,
     director, 2026-11-22). The contaminant for error 4 is another individual of the same
     sampling group (ASSUMPTION, confirmed by the director, 2026-11-22).
- The truth file lists the pedigree, the replicates, each planted error with the samples or
  sites affected and its strength, and the seed.
- Substructure (ticket 25; DECISION, director, 2026-11-25): two optional settings make one
  population two subpopulations (`subdivided_population`, `subpopulation_split_generations`,
  more than 1 and at most `split_generations`; at the same time the halves are two of the populations that
  split at once). Both halves carry the one sampling-group label; the relatives live in the
  first half, and the founders balance the halves. The truth file records each individual's
  subpopulation and the true F_ST between the halves. Used only by
  `config/sim_substructure_50.toml` and `config/sim_substructure_150.toml` (expected F_ST
  between the halves about 0.02 and 0.07; PARAMETER) and their evals, which score the swaps
  and the clean data under both T11 rules; the default simulation is unchanged.

### Eval scoring (DECISION, G-Q15)

- 10 seeds per error type and strength level. The README's "each case run several times"
  is implemented as different seeds, because the workflow is deterministic.
- Expected check per error type:

  | Planted error | Expected check |
  |---|---|
  | Undeclared duplicate | Duplicate finding |
  | Swap between groups | A swap check on a swapped sample: replicate discordance, duplicate, relatives across sampling groups or extreme kinship pattern (DECISION, director, 2026-11-22) |
  | Swap within a group | Control: the same swap checks, split by link; about 0 expected when neither the label's individual nor the swapped DNA has an untouched replicate or close relative (DECISION, director, 2026-11-22) |
  | Contamination | Heterozygosity outlier |
  | Low-depth sample | Sample missingness flag |
  | Sample-sheet errors | The matching sample-sheet finding |
  | Paralog batch | Share of planted paralog sites removed by T2 or T5 (reported as a fraction) |

- A flag from a different check on the planted sample is counted as "caught for another
  reason". For a swap between groups, the truth file records whether each swapped sample
  had a replicate or a first- or second-degree relative in its true group, and catch rates
  are reported separately for both cases (ASSUMPTION: without such links, a swap is
  expected to be much harder to detect).
- Not assessed (DECISION, director, 2026-11-22): a planted error whose sample or pair check
  could not run (fewer sites than T13) is its own verdict, counted in the catch rate's
  denominator and shown in its own column. Clean samples in such datasets are counted and
  stated in the summary.
- False-positive rate: flags raised on clean datasets (same seeds, no planted errors).
  Flags that the truth explains (for example a within-group first-degree pair that is only
  listed) are not false positives.
- Output: summary tables of catch rate per error type and strength, false-positive rate,
  and the control result, with provenance. Committed to the eval results folder and linked
  from the README (DECISION, G-Q20).

### Git and files (DECISION, G-Q20)

Reports, data and tool binaries are not committed. Eval summary tables, simulation configs
and seeds are committed, so every dataset can be regenerated.

One exception (DECISION, director, 2026-11-28; extended 2026-11-29): two example reports from
simulated data are committed, in `docs/example-report/` (a low-depth sample) and
`docs/example-report-duplicate/` (an undeclared duplicate), without their filtered VCFs and
work files.

### Order of cuts if time runs short (DECISION, G-Q21)

1. Sensitivity analysis; 2. second strength level; 3. figures; 4. the paralog error type.
Never cut: known-answer tests, planted-error tests, provenance, the approval section.
Progress check with the director on 24 November.

## Testing Decisions

- **What makes a good test:** it calls a seam with inputs and checks the outputs only, never
  internal functions or intermediate files. Tests use tiny hand-made datasets where the
  correct answer can be worked out on paper, and the expected values are written in the
  test with a comment that explains them.
- **Every check gets** at least one known-answer test and one planted-error test
  (CLAUDE.md rule 10).
- **Seams** (confirmed by the director, 2026-11-20):
  1. **QC run** (main seam): inputs are a VCF, a sample sheet and a config; outputs are the
     QC result and the files written (among them, since ticket 27, `<report>.summary.json`:
     the flags per check, the checks not assessed and the open items, for `report_summary`).
     All tests of sample-sheet validation, variant QC,
     sample checks, pair checks, the report and provenance go through here. One smoke test
     covers the `sciagent qc` command.
  2. **Simulation:** input is a simulation config and a seed; outputs are the VCF, the
     sample sheet and the truth file. Tests check that the truth holds in the data (for
     example a planted duplicate has near-identical genotypes; a low-depth sample has the
     planted mean depth; the same seed gives an identical dataset).
  3. **Eval:** input is an eval config; outputs are the summary tables. Tests use a mini
     config (2 seeds, small datasets). One smoke test covers the `sciagent eval` command.
  4. **VCF reader** (the one lower seam, required by G-Q12): the same VCF is read by our
     parser and by PLINK 2, and genotypes and missingness must agree.
- **PLINK 2 in tests:** found with the same lookup order as the code. If it is not found,
  those tests are skipped with a clear message, never passed; the skip count appears in the
  test summary.
- **Prior art:** none yet; the repository has a single placeholder test. These tests set
  the pattern for later slices.

## Slice 1 extension (DECISION, director, 2026-11-23)

Decided in a grilling round on 2026-11-23, after Slice 1 was approved as done; it comes
before the MCP server and the agent. Three parts, built in this order as
tickets 16, 17 and 18. All decisions below are the director's of 2026-11-23 unless stated.

### Chromosome selection (ticket 16)

- An optional `[chromosomes]` table in the QC config with optional `include` and `exclude`
  lists. With neither, every chromosome is kept (as before). Include is applied first, then
  exclude.
- Entries are exact names or wildcard patterns (`*` any text, `?` one character), matched
  case-sensitively against the VCF CHROM values.
- A name or pattern that matches no chromosome in the VCF stops the run with an input error
  that names it (a misspelled exclusion must not pass silently). A selection that leaves no
  site at all is also an input error (it can only be a config mistake; DECISION, director,
  2026-11-23, after the ticket 16 review).
- Applied before variant QC: every later count, including T13, uses the selected sites only.
  The report states the lists used, the sites removed per exclude entry (name or pattern)
  and the sites left for variant QC. The sites that no include entry matched are one row,
  followed by the names of up to 10 of those chromosomes and "and K more" (DECISION,
  director, 2026-11-23, after the ticket 16 review).
- Label: a DECISION per dataset, recorded in the QC config and its provenance (the lists
  and the counts, in the provenance record's `chromosome_selection`); it is not a threshold
  (no T-number, no sensitivity analysis).
- Also in this ticket: the git hooks keep their test output in a log file
  (`.git/sciagent-hooks/<hook>.log`, plus the run before it), so that an intermittent test
  failure can be diagnosed (three on 2026-11-23 were lost).

### PCA (ticket 17)

- Descriptive only: a table and figures, no flags, no eval rows. Flags could be a later
  ticket if real data show the need.
- Tool: PLINK 2 `--pca`, standard computation (not `approx`, not `meanimpute`); the report
  names it and the provenance records the command.
- Sites: the retained sites (after chromosome selection and variant QC), LD-pruned with T14.
  No extra MAF filter: T4 is already applied.
- Samples: those in the site statistics (T6), one per individual (of a set of replicates,
  the one with the lowest missingness). Relatives are kept; the report notes that close
  relatives can pull a PC. Left-out samples are listed by name and are not projected.
- Output: up to 10 PCs (at most the number of individuals minus 1). Per PC its eigenvalue and
  its share of the total variance, computed in code as the eigenvalue divided by the trace
  of PLINK 2's relationship matrix. Figures PC1 vs PC2 and PC1 vs PC3, colour by sampling
  group, marker shape by sex when the sheet has a `sex` column. A table of PC1 to PC4 per
  sample.
- Sample size (DECISION, director, 2026-11-23, Q19, option B with two safeguards). PLINK 2
  refuses LD pruning and the PCA with fewer than 50 samples (tested: it stops with "less
  than 50 samples to estimate from" and advises a reference panel). So:
  - allele frequencies always come from the PCA samples themselves (PLINK 2 `--freq`, then
    `--read-freq`); with 50 or more these are the frequencies PLINK 2 would compute itself;
  - with fewer than 50 individuals, LD pruning runs with PLINK 2's `--bad-ld`, and the report
    shows a prominent warning with the number of individuals: frequencies and r² are poorly
    estimated, so the PCs are less certain (ASSUMPTION);
  - with fewer than T15 individuals (10), the PCA is not assessed.
- Not assessed (as in ticket 14): when fewer than T15 individuals, or fewer than T13 sites
  remain after LD pruning, the PCA is not run and the report says why. Also when PLINK 2
  cannot compute it (for example a sample missing at every PCA site): the report gives PLINK
  2's reason and the other checks still finish (DECISION, director, 2026-11-23, after the
  ticket 17 review).
- Tests: known answer on a tiny dataset (PLINK 2's PC1 and eigenvalues equal an independent
  numpy computation on the variance-standardized genotype matrix, up to sign); known answer
  on simulated data (the 3 sampling groups form separate clusters on PC1 and PC2); planted
  error (a sample swapped between groups sits in its true group's cluster).
- Off in the eval and the sensitivity analysis (not scored), by an internal option; one
  test checks that a normal `sciagent qc` run includes it. Exception (DECISION, director,
  2026-11-25, ticket 26): an eval case may set `pca = true`; the swap cases do, and then the
  clean datasets run it too. The eval summary then shows, per swapped sample, whether the
  unrelated PCA lists it between groups, beside whether a swap check caught it, with the
  clean datasets as the background rate: a separate, descriptive table, not a swap check.

### PCA on unrelated individuals (ticket 23; DECISION, director, 2026-11-24)

- A second PCA, shown next to the first: on the unrelated set, with the relatives projected
  onto its axes (glossary: Projected sample). Descriptive only, no flags; off whenever the
  PCA is off; runs only when the first PCA is assessed.
- Unrelated set (Q14): no pair with KING-robust at or above the T9 second-degree bound
  (0.0884) inside it. Related samples form clusters (linked directly or through others);
  each cluster keeps the sample with the lowest missingness (ties: first in the VCF). A pair
  that is not assessed (fewer than T17 shared sites, or no finite kinship) does not link two
  samples (ASSUMPTION). Only the PCA samples (one per individual) are split; left-out
  replicates and failed samples are still not projected.
- The same steps and rules as the first PCA (frequencies from the PCA samples, LD pruning
  T14, `--bad-ld` below 50, T15, T13), plus `--pca allele-wts`. Sites without a minor allele
  in the unrelated set are left out (`--mac 1`): they have no variance, so PLINK 2 cannot
  variance-standardize them. Fewer than T15 unrelated individuals: only this PCA is not
  assessed.
- Projection: PLINK 2 `--score` with the allele weights, variance-standardized with the
  unrelated set's frequencies (missing calls mean-imputed). The score sums are proportional
  to the PCA's eigenvectors (exactly without missing calls), so each PC is calibrated by the
  least-squares slope between the PCA samples' own scores and their eigenvector values.
- DISPLAY CHOICE: each unrelated PC's sign is flipped where needed to point the same way as
  the same PC of the first PCA (over the samples in both).
- Report: eigenvalues and variance shares of both PCAs side by side; figures PC1-PC2 and
  PC1-PC3 with two panels each (own axis scales; projected relatives as open markers); PC1 to
  PC4 per sample for both PCAs and a "Projected" column; the projected relatives with the
  sample kept for their cluster.
- After the scientific review (DECISION, director, 2026-11-24): the bound stays at the second
  degree, and the report says that third-degree pairs stay in the set and can drive a PC; the
  report states projection shrinkage; it names the missingness that chooses the sample kept
  (T6); and per PC of the first PCA it shows the related cluster with the largest share of
  the PC's sum of squared scores next to its even share (descriptive, no threshold).
- Samples between groups (Q6, Q15; ASSUMPTION, descriptive): a sample nearer the centre (mean)
  of another group's unrelated samples than of its own group's, on PC1-PC2 of the unrelated
  PCA, with scores scaled by sqrt(eigenvalue). Every sample of the PCA is compared, projected
  ones too; a sample without a group, or whose group has no unrelated sample, is not.

### Findings of the scientific reviews (tickets 20, 23, 24; DECISION, director, 2026-11-24)

Decided in a grilling round after the level-2 review of the simulated demo report and the
director's external review of their own report. Ticket 20 (report evidence and fixes):
undeclared duplicates are reported in section 3 and the summary, with no automatic change;
the T11 flag text names low heterozygosity and chance first and shows H_O and F_HOM; each
heterozygosity flag shows F_HOM at T16 next to depth and missingness, with no automatic label
and no removal; every listed or flagged pair shows its shared sites, and below T17 a pair is
not assessed; third-degree pairs within a group are listed; and a set of text and rendering
fixes. Ticket 23: two PCAs side by side, every individual and unrelated individuals (no pair
with KING-robust >= 0.0884; per related cluster the lowest missingness kept) with the
relatives projected, plus a descriptive list of samples between groups. Ticket 24: the T11
rule is chosen by measurement (absolute against relative, k = 3, and k = 2 and 4 in the
sensitivity analysis). Deferred: allele frequencies from unrelated individuals only;
mapping to a reference genome, removal of Z-linked loci and genetic sexing.

### Agreement with a published kinship matrix (ticket 31; DECISION, director, 2026-11-29)

An exception to the Slice 1 freeze. `sciagent check kinship --report <report>.md --published
<matrix> [--out <new.json>]`, a read-only reviewer tool on the command line (not in the MCP
server), compares the report's KING-robust kinships with a *published kinship* matrix
(glossary) twice: as the QC run computed them (retained sites, T1 depth mask), and as
*full-set kinship* (glossary), recomputed with PLINK 2 on every biallelic SNP of the report's
input VCF without filters or depth mask, to separate the effect of the filters from that of
the estimator.

- It reports Pearson r, Spearman, the median and quartiles of ours minus published, the
  largest |difference|, the share of pairs in the same T9 bin, and the 10 pairs that differ
  most.
- Pairs with fewer than T17 shared sites are left out of the same-bin share, as in the report
  (DECISION, director, 2026-11-29).
- The published file: N lines of IDs, then an N x N matrix; -1 on the diagonal and for
  missing values. IDs match exactly or after removing leading zeros (ASSUMPTION). A missing or
  unknown ID, a value that is not a number, a wrong diagonal or a non-symmetric matrix stops
  the comparison, as does an input VCF that has changed since the QC run.
- Provenance (inputs with checksums, T9 and T17, versions, commit) is always printed, and
  written to a new JSON file only with `--out`.

### PDF report (ticket 18)

- Made from the same report content as the Markdown, so the two cannot disagree; the
  Markdown stays. Both are listed with checksums in the provenance record.
- Library: fpdf2 (pure Python, LGPL-3.0, used as a library); a new dependency, approved by
  the director on 2026-11-23.
- Made on every `sciagent qc` run; off in the eval and the sensitivity analysis by an
  internal option.
- Layout: A4 portrait, the same sections in the same order, every table in full with page
  breaks inside long tables, figures at page width, the approval section last on its own.
- If the PDF cannot be written, the Markdown report and its provenance are still written,
  and the provenance (`pdf_error`) and the command line say why. The tests read the PDF's
  text back with pypdf, a test-only dependency (both DECISION, director, 2026-11-23, after
  the ticket 18 review).

## Out of Scope

- The agent that investigates flagged samples (after Slice 1). The read-only MCP server
  was out of scope at first and moved into Slice 1 as ticket 27.
- The Baer's Pochard dataset (Chaille et al. 2024, Dryad doi:10.5061/dryad.6t1g1jx3m,
  CC0) was out of scope at first; its first run is ticket 30.
- One SNP per RAD locus; LD pruning for the QC checks (it is applied to the PCA only).
- Genetic sex checks (for example Z-linked heterozygosity in birds); `sex` is only validated.
- Batch-effect testing; `batch` is only validated and summarised.
- Pedigree comparison and within-group swap detection (Slice 2).
- Removing samples, or any recommendation about which samples to keep (CLAUDE.md rule 4).
- bcftools and WSL (ADR 0001).
- Indexed (tabix) VCF access and multiallelic variant handling beyond dropping them.

## Further Notes

- **Spec review, 2026-11-20 (director):**
  1. Threshold sources: assumed correct for now; verified 2026-11-23 (see Thresholds).
  2. A genotype with a missing DP field is treated as missing: agreed.
  3. Contamination is expected to be caught by the heterozygosity outlier check, and swaps
     between groups are scored separately for swapped samples with and without a replicate
     or close relative in their true group: agreed.
  4. Paralog scoring as the share of planted sites removed (no pass mark), and a duplicate
     requiring both KING at duplicate level and concordance at or above T10: agreed.
- **Sex chromosomes and chromosome names (raised by the director, 2026-11-21).** The original
  problem: PLINK 2 assumes human chromosomes, so chrX stopped a run, and chromosomes named
  23-26, X, Y or MT were treated as sex chromosomes or mitochondria. Chromosome names are
  settled by tickets 30 and 32, below.
  - *Names made only of digits (DECISION, director, 2026-11-28, ticket 30):* in PLINK 2's working
    files only, a contig name made only of digits (a Stacks de novo catalog locus) gets the
    prefix `loc`; a clash with an existing contig name stops the run; the report says when
    the prefix was used.
  - *Other names (DECISION, director, 2026-11-29, ticket 32; an exception to the Slice 1
    freeze):* PLINK 2 stops on some names, and leaves the sites of others out of KING,
    `--het`, `--hardy`, sample missingness or the LD pruning without a warning. So before any
    PLINK 2 working file is written, the QC stops and lists every name that PLINK 2 would
    treat as a human chromosome other than 1 to 22. Nothing is renamed automatically: the
    user renames the contig in a copy of the VCF, or excludes it in the config. The names, in
    upper or lower case, are: `X`, `Y`, `M`, `0X`, `0Y`, `0M`, `MT`, `XY`, `PAR1` and `PAR2`,
    with or without `chr`; and `chr` followed by only digits, except `chr1` to `chr22` and
    `chr01` to `chr09`. As a precaution (same DECISION), the rule includes `XY`, `chr25`, `PAR1` and `PAR2`,
    although PLINK 2 used their sites in every step tested. `chrZ` and `chrW` are not
    affected. A name with a space also stops the run, because PLINK 2 reads only the part
    before the space.
  - *Known limits (backlog):* `check kinship` rereads the whole input VCF, so it stops if
    that VCF has one of these names, even if the QC run excluded the contig. PLINK 2 also
    merges different spellings of one autosome (such as `chr1` and `Chr1`) in the same VCF.
  - *Baer's Pochard (DECISION, director, 2026-11-28, ticket 30):* Z/W loci cannot be
    identified (de novo, sex unknown); all loci are kept and the limitation comes from the
    dataset file (`--dataset`, `config/datasets/baers_pochard.toml`).
  - *One SNP per RAD locus (G-Q7):* in the Baer's Pochard VCF every contig holds one SNP, so
    LD pruning cannot act; the report says so (ticket 30, C6). Whether loci are physically
    linked stays unknown.
- **Candidate after 28 November (director, 2026-11-22): a direct low-depth flag.** Mean
  depth per sample is reported, not flagged; a low-depth library is caught through the
  missingness flag (T7, after the depth mask T1). A flag such as "mean depth more than 20%
  below the median of its sampling group" would be a new check; the eval results for low
  depth at mean 8 will show whether it is needed.
- **Risk: relatives in the simulation.** The finer behaviour of msprime's fixed-pedigree
  model combined with a three-group demography was not confirmed (ADR 0001 research). The
  fallback, our own Mendelian transmission from simulated founders, is simpler to explain
  but is extra code that needs its own known-answer tests.
- **Risk: time.** Eight days for ten modules, test-first. The cut order above applies; the
  24 November check decides whether to use it.
- **Baer's Pochard, later:** the Dryad KING matrices (PLINK 2, 141 birds, 26,454 SNPs) are
  a ready-made known answer for our KING step. Whether the Dryad VCF is pre- or post-filter
  is unclear and must be checked in its README.
