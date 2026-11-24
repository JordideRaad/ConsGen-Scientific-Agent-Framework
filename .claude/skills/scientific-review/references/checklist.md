# Scientific review checklist

Each check names the lowest level that can run it. At level 1, checks marked L2 or L3 get **not run**.

## A. Computational: is it calculated correctly?

| ID | Level | Check |
|---|---|---|
| A1 | L1 | **Counts add up.** Filter cascades sum correctly; the number of pairs is n(n−1)/2; the flag count matches the rows listed. |
| A2 | L1 | **Derived values match their formula.** Outlier ranges (median ± k × MAD), cut-offs (multiplier × median) and shares are reproducible from the reported inputs. At L2, recompute from the structured outputs, unrounded. |
| A3 | L1 | **Flags match thresholds.** Every flagged value is beyond its threshold, and no unflagged value is. Check both sides of each threshold. |
| A4 | L1 | **Sections agree.** The same statistic for the same sample has the same value everywhere, or the difference is explained (different site set, mask). |
| A5 | L1 | **Rendering.** No empty lists printed as text ("Checks not run: ."), placeholders, overlapping labels, missing units or rounding that hides a threshold crossing. |
| A6 | L2 | **Provenance matches.** Input checksums match the files on disk; thresholds in the provenance equal the config and the report's table; git commit recorded with no uncommitted changes; tool versions recorded. |
| A7 | L2 | **Every number traces.** Each number in the report's findings comes from a file in `_work/` or a tool output. |
| A8 | L3 | **Code matches spec.** For each statistic in the report, the computing function does what the spec and the report's analytical choices say (frequencies used, samples included, masks applied). |

## B. Data integrity: are the right things linked?

| ID | Level | Check |
|---|---|---|
| B1 | L1 | **Declared vs genetic replicates.** Duplicate-level pairs that the sample sheet does not declare as replicates are a metadata error. Look for names that suggest replicates (a/b, _rep, _dup). If undeclared replicates exist, list every statistic that counted them twice. |
| B2 | L1 | **No contradictions between sections.** "No problems found" in one section while another section finds an identity problem is a fail. |
| B3 | L1 | **Samples vs individuals.** Counts labelled "individuals" really count individuals. |
| B4 | L1 | **Identifiers.** Mixed ID formats, possibly truncated IDs, IDs in the sheet but not the VCF or vice versa. |
| B5 | L1 | **Group assignment vs genetics.** Samples cluster with their declared group in PCA and kinship; samples between groups are listed. |
| B6 | L2 | **Pairwise results rest on enough data.** Kinship for pairs involving low-call samples: number of shared sites per pair. |
| B7 | L2 | **Batch effects.** Missingness and depth per batch; systematic differences between replicate copies (a vs b). |
| B8 | L1 | **Sex.** Declared sex vs genetic sex where available; if sex is unknown, state which checks this disables. |

## C. Statistical: are the methods applied validly?

| ID | Level | Check |
|---|---|---|
| C1 | L1 | **Calibration.** Share of samples flagged per check and per group. A threshold that flags most of a group is measuring the group's baseline, not outliers: propose a relative rule. |
| C2 | L1 | **One signal, counted once.** Two flags driven by the same quantity (for example KING-robust kinship and F_HOM both reflecting a sample's heterozygosity). Report the shared cause; show the co-occurrence. |
| C3 | L1 | **Direction.** The explanation offered for a flag predicts the observed sign. Example: contamination raises heterozygosity (negative F), so it cannot explain positive F. |
| C4 | L1 | **Method assumptions.** Relatives in allele-frequency estimates; KING-robust assumes outbred, homogeneous samples; HWE and heterozygote tests lose power at small n; small-sample bias (about 1/(2n)) compared with the observed effect. |
| C5 | L1 | **Structure vs families.** Principal components dominated by one family or sibship; recommend PCA on unrelated individuals with relatives projected. |
| C6 | L1 | **Missing flags.** Patterns in the data that no check caught: samples between clusters, missingness-driven shrinkage towards the PCA origin, extreme values in an unflagged statistic. |
| C7 | L1 | **Sensitivity.** Which conclusions rest on PARAMETER or ASSUMPTION thresholds, and whether the sensitivity analysis covers them. |
| C8 | L3 | **Discriminating rerun.** Rerun the statistic behind a disputed flag with a stricter setting (for example genotype depth ≥ 10–15) and report whether the flag holds. |

## D. Biological plausibility: does it make sense in this system?

| ID | Level | Check |
|---|---|---|
| D1 | L1 | **Plausible ranges for the system.** Captive and small populations: individual F of 0.25 or more and kinship above 0.25 between relatives are plausible. Values that are impossible (kinship > 0.5 between distinct individuals) are fails. |
| D2 | L1 | **Technical vs biological for every outlier.** QC rules must not treat real biology (inbred animals) as technical failure. Name the evidence for each side (depth, missingness, batch vs pedigree, family context) and the test that separates them (depth relationship, stricter depth, F_ROH, pedigree F). |
| D3 | L1 | **Organism features.** Ploidy; sex chromosomes (ZW or XY: the heterogametic sex is hemizygous, so sex-linked loci look homozygous); haplodiploidy or paternal genome elimination; polyploidy. State whether the pipeline handles them. |
| D4 | L1 | **Population context.** Founders, few breeders (heterozygote excess in offspring), management history and sampling design, as given in the spec or decision log. |
| D5 | L1 | **Scope.** The report's interpretations stay within its purpose (QC is not a diversity or management assessment). |

## Severity guide

- **blocks use**: identity errors (B1, B2), provenance mismatch (A6), impossible values (D1), untraceable findings (A7)
- **fix before next run**: miscalibration (C1), misleading explanations (C3), double-counted signals (C2), missing flags (C6)
- **note**: rendering (A5), suggested extra analyses
