# Glossary

Canonical terms for this project. Use them exactly as defined here (CLAUDE.md, rule 3).
Only the director adds or changes entries; Claude proposes them.

Entry format:

```markdown
### Term
**Definition:** one or two sentences.
**Not to be confused with:** related terms and how they differ.
**Source:** reference, or "DECISION (director, date)".
```

## Terms

### Individual
**Definition:** One organism.
**Not to be confused with:** Sample (a sequenced library from an individual; one individual can have several samples).
**Source:** DECISION (director, 2026-11-20, grill-with-docs on Slice 1).

### Sample
**Definition:** One sequenced DNA library, corresponding to one genotype column in the VCF. Every sample belongs to exactly one individual.
**Not to be confused with:** Individual (the organism the sample comes from).
**Source:** DECISION (director, 2026-11-20, grill-with-docs on Slice 1).

### Replicate
**Definition:** A sample that the sample sheet declares to come from the same individual as another sample. Its genotypes are expected to match closely. A replicate is a declaration, not a finding.
**Not to be confused with:** Duplicate (a close genotype match that the sample sheet does not declare).
**Source:** DECISION (director, 2026-11-20, grill-with-docs on Slice 1).

### Duplicate
**Definition:** Two samples whose genotypes match closely although the sample sheet does not declare them as coming from the same individual: KING at duplicate level and concordance at or above T19 (0.95 for now). Always a finding: a data-integrity problem such as a sample swap or one individual entered twice. A duplicate-level pair below T19 is not a duplicate: probably close relatives (for example parent and offspring), to be checked against the pedigree.
**Not to be confused with:** Replicate (a declared same-individual pair).
**Source:** DECISION (director, 2026-11-20, grill-with-docs on Slice 1); T19: DECISION (director, 2026-11-28, ticket 30).

### Replicate discordance
**Definition:** Two samples declared as replicates whose genotypes do not match closely. Always a finding; likely causes include a sample swap or contamination.
**Not to be confused with:** Duplicate (an undeclared match, the opposite situation).
**Source:** DECISION (director, 2026-11-20, grill-with-docs on Slice 1).

### Sampling group
**Definition:** The label in the sample sheet that groups samples by where or how they were collected (for example a locality, a captive facility or a wild site). A descriptive label, not a genetic claim. HWE tests and heterozygosity outlier checks are done within each sampling group.
**Not to be confused with:** Biological population (a group of interbreeding individuals) and management population (a group managed as one unit); a sampling group can coincide with either, but is not assumed to.
**Source:** DECISION (director, 2026-11-20, grill-with-docs on Slice 1).

### Hudson's F_ST
**Definition:** A measure of genetic differentiation between two groups: F_ST = 1 − π_within / π_between, where π_within is the mean nucleotide diversity within the two groups and π_between the mean divergence between them. Averaged over sites or chromosomes as a ratio of averages. Used for the simulation target of 0.05 to 0.10.
**Not to be confused with:** tskit's `Fst` statistic, (π_between − π_within) / (π_between + π_within), which gives about half the value for the same data; and Weir & Cockerham's θ, a different estimator that gives similar values to Hudson's for large samples.
**Source:** Hudson, Slatkin & Maddison 1992 (Genetics 132:583); Bhatia et al. 2013 (Genome Res 23:1514) for the ratio of averages. Choice: DECISION (director, 2026-11-21).

### Parent-offspring pair
**Definition:** Two individuals where one is a parent of the other. Expected kinship coefficient 0.25 (first degree); every offspring carries exactly one allele from each parent at each site.
**Not to be confused with:** Full-sib pair, which has the same expected kinship (0.25) but can be told apart because siblings may share zero alleles identical by descent at a site, while a parent and offspring always share one.
**Source:** Standard pedigree relationship (e.g. Manichaikul et al. 2010 for kinship degrees). Approved by the director, 2026-11-21.

### Full-sib pair
**Definition:** Two individuals with the same father and the same mother. Expected kinship coefficient 0.25 (first degree), with realised values varying around it because of recombination.
**Not to be confused with:** Parent-offspring pair (same expected kinship, different sharing pattern); Half-sib pair (one shared parent).
**Source:** Standard pedigree relationship. Approved by the director, 2026-11-21.

### Half-sib pair
**Definition:** Two individuals that share exactly one parent. Expected kinship coefficient 0.125 (second degree), with realised values varying around it. In the Slice 1 simulation the shared parent is the father (paternal half-sibs).
**Not to be confused with:** Full-sib pair (both parents shared).
**Source:** Standard pedigree relationship. Approved by the director, 2026-11-21.

### Site call rate
**Definition:** For one site, the share of the samples used for site statistics whose genotype is called (not missing) after the depth mask. A site with a call rate below T3 is removed by variant QC.
**Not to be confused with:** Sample missingness (per sample, over sites), which is the complement seen from the sample's side; a site can have a low call rate because of a few failed samples, which is why those are left out of site statistics (T6).
**Source:** As PLINK 2 `--missing` (variant report, 1 − F_MISS). Approved by the director, 2026-11-21.

### Minor allele frequency (MAF)
**Definition:** The frequency of the less common allele at a biallelic site, between 0 and 0.5, computed over the samples used for site statistics (one per individual). Sites with MAF below T4 are removed by variant QC.
**Not to be confused with:** ALT allele frequency, which can be above 0.5 because the ALT allele is not necessarily the rarer one.
**Source:** As PLINK 2 `--freq` (min of ALT_FREQS and 1 − ALT_FREQS). Approved by the director, 2026-11-21.

### Heterozygote excess
**Definition:** More heterozygous genotypes at a site than Hardy-Weinberg proportions predict within a sampling group, tested with the exact HWE test (mid-p). In RAD data a strong excess often signals paralogous loci collapsed into one site; it can also have biological causes.
**Not to be confused with:** Heterozygote deficit (fewer heterozygotes than expected, for example from population structure or inbreeding), which variant QC does not filter on; and a heterozygosity outlier, which is a property of a sample, not of a site.
**Source:** O'Leary et al. 2018; McKinney et al. 2017; test as PLINK 2 `--hardy midp` / `--hwe keep-fewhet`. Approved by the director, 2026-11-21.

### F_HOM (excess homozygosity)
**Definition:** For one sample, the observed number of homozygous genotypes in excess of the number expected under Hardy-Weinberg proportions, scaled to the maximum possible excess: F_HOM = (O(HOM) − E(HOM)) / (N − E(HOM)), with E(HOM) = Σ(1 − 2pq) over the sample's non-missing sites (a ratio of sums). In this project p and q are the allele frequencies of the sample's own sampling group, so F_HOM is excess homozygosity relative to that group: a QC measure, not an estimate of the individual's inbreeding. Negative values mean more heterozygous than expected.
**Not to be confused with:** F_ROH (share of the genome in runs of homozygosity); F_PED (expected inbreeding from the pedigree); GCTA's F̂II (also excess homozygosity, but a mean of per-site ratios, not a ratio of sums); Hudson's F_ST (differentiation between groups).
**Source:** PLINK 2 `--het` (method-of-moments F; Purcell et al. 2007, Am J Hum Genet 81:559). Name as in Keller, Visscher & Goddard 2011 (Genetics 189:237), cited from memory and still to be verified. Name and definition: DECISION (director, 2026-11-21).

### Heterozygosity outlier
**Definition:** A sample whose F_HOM lies outside median ± T8 × scaled MAD (MAD × 1.4826) of its sampling group, where the median and MAD come from one sample per individual. If a floor is set, the scaled MAD used is at least that floor (PARAMETER, director, 2026-11-22). Flagged in both directions: below the range (more heterozygous, for example a contaminated library) or above it (less heterozygous, for example an inbred individual or one from another population). A flag, not a conclusion.
**Not to be confused with:** Heterozygote excess, which is a property of a site, not of a sample.
**Source:** Leys et al. 2013 for the scaled MAD. DECISION (director, 2026-11-21); floor approved by the director, 2026-11-22.

### Sample missingness
**Definition:** For one sample, the share of sites where its genotype is missing after the depth mask (genotypes with DP below T1, or without DP, count as missing). Computed on all biallelic SNPs for leaving samples out of site statistics (T6), and on the retained sites for the missingness flag (T7).
**Not to be confused with:** Site call rate (per site, over samples).
**Source:** As PLINK 2 `--missing` (sample report, F_MISS). DECISION (director, 2026-11-21) for which sites are used.

### KING-robust kinship
**Definition:** A kinship coefficient estimated from genotypes by the KING-robust method, which stays usable when samples come from different populations. Expected values: about 0.5 for two samples of the same individual, 0.25 for first-degree relatives (parent-offspring, full sibs), 0.125 for second degree, 0 for unrelated individuals; values below 0 occur for samples from different populations. Computed by PLINK 2 (`--make-king-table`) on the retained sites.
**Not to be confused with:** Relatedness (r, about twice the kinship coefficient); pedigree kinship (expected from the pedigree, Slice 2); F_HOM (a property of one sample, not of a pair).
**Source:** Manichaikul et al. 2010 (Bioinformatics 26:2867); PLINK 2. Approved by the director, 2026-11-21.

### Full-set kinship
**Definition:** KING-robust kinship recomputed by PLINK 2 on every biallelic SNP of a report's input VCF, without the QC's site filters or depth mask (`sciagent check kinship`). Used to separate the effect of the QC's filters from that of the estimator when comparing with a published kinship.
**Not to be confused with:** KING-robust kinship of the QC run (on the retained sites, after the T1 depth mask).
**Source:** DECISION (director, 2026-11-29, ticket 31).

### Published kinship
**Definition:** A kinship matrix published with a dataset by its authors, for example the KING-robust matrix of Chaille et al. 2024 on Dryad. Compared with, never replaced by, this project's own estimates.
**Not to be confused with:** pedigree kinship (expected from a pedigree); the QC run's KING-robust kinship.
**Source:** DECISION (director, 2026-11-29, ticket 31).

### Degree bin
**Definition:** The class of relationship a KING-robust kinship value indicates, using the thresholds T9: duplicate (same individual), first degree, second degree, third degree, unrelated; or "not assessed" when the kinship could not be computed.
**Not to be confused with:** A confirmed relationship: realised kinship varies around its expected value, so a true half-sib pair can fall in the third-degree bin.
**Source:** Manichaikul et al. 2010 (STANDARD). Approved by the director, 2026-11-21.

### Genotype concordance
**Definition:** For two samples, the share of identical genotypes among the retained sites where both are called (after the depth mask). Used as a second, independent line of evidence for declared replicates and duplicate-level pairs (T10).
**Not to be confused with:** KING-robust kinship, which is about 0.5 for duplicates but is a different statistic; concordance can be lowered by genotype-call errors even for true replicates.
**Source:** DECISION (spec, G-Q9; director, 2026-11-20). Approved by the director, 2026-11-21.

### Extreme kinship pattern
**Definition:** A sample whose median KING-robust kinship to the other samples of its own sampling group (declared replicates left out) is below the limit of the rule in use: with T18 > 0 (the default, T18 = 3) its group's median of the per-sample medians minus T18 x scaled MAD (relative rule), or with T18 = 0 T11 (absolute rule). A "needs review" flag: it can reflect contamination or a sample from another population, but also chance (under the absolute rule, about 5% of unrelated samples on simulated data at T11 = −0.05; under the relative rule at k = 3, 16 to 24 of 790 clean samples in the ticket 25 eval).
**Not to be confused with:** A heterozygosity outlier (based on F_HOM, one sample at a time).
**Rules:** relative (T18 = k > 0: below the group's median of the per-sample medians minus k x scaled MAD; ticket 24; the default at k = 3 since ticket 26) or absolute (T18 = 0: median below T11). A config without T18 keeps the absolute rule.
**Source:** DECISION (director, 2026-11-21); relative rule DECISION (director, 2026-11-24); relative rule as the default DECISION (director, 2026-11-25). Approved by the director, 2026-11-21, 2026-11-24 and 2026-11-25.

### Sample swap
**Definition:** Two samples whose DNA was exchanged (for example two tubes swapped in the lab): the VCF column labelled with one sample holds the other's genotypes, while the sample sheet still describes the labels. A swap is detectable only through a link to the DNA's true individual: a replicate of that individual, or a first- or second-degree relative in its true sampling group. A swap within a sampling group without such links is not detectable without a pedigree (Slice 2).
**Not to be confused with:** Duplicate (one individual under two IDs); a sample-sheet error (the sheet itself is wrong, the DNA is not exchanged).
**Source:** DECISION G-Q10 (planted errors) and director, 2026-11-20 (scoring by link). Approved by the director, 2026-11-22.

### Catch rate
**Definition:** In the eval, the share of planted errors of one type that the check expected for that type flags. Errors flagged only by other checks ("other reason") and errors not flagged at all ("missed") do not count as caught.
**Not to be confused with:** False-positive share (flags on clean data); a sensitivity in the diagnostic-test sense, which assumes a real-world prevalence the simulation does not have.
**Source:** DECISION G-Q15. Approved by the director, 2026-11-22.

### False-positive share
**Definition:** In the eval, the share of samples in the clean datasets (no planted errors) that have at least one flag the truth does not explain. A sample with more than one flag counts once.
**Not to be confused with:** The number of false-positive flags (one sample can have several); a false-positive rate per test.
**Source:** DECISION (director, 2026-11-22). Approved by the director, 2026-11-22.

### Variant (sensitivity analysis)
**Definition:** A run of the sensitivity analysis with exactly one threshold changed from its baseline value; all other thresholds and the datasets stay the same.
**Not to be confused with:** A genetic variant (a site in the VCF).
**Source:** DECISION G-Q13, G-Q17. Approved by the director, 2026-11-22.

### Too few sites to assess
**Definition:** Variant QC retained fewer sites than T13 (min_retained_sites), so none of the sample checks (missingness, F_HOM) or pair checks (kinship, concordance) run and none of them raise a flag. Sample-sheet validation and variant QC still run. With no site at all the report says "no retained sites".
**Not to be confused with:** A sampling group too small to assess (fewer individuals than T12); a pair whose kinship is not assessed (see Degree bin).
**Source:** DECISION (director, 2026-11-22; ticket 14). Approved by the director, 2026-11-22.

### Not assessed (eval verdict)
**Definition:** In the eval, a planted error whose sample or pair check could not run because too few sites were retained (T13). It counts as not caught: it is in the catch rate's denominator.
**Not to be confused with:** "Not assessed" as a degree bin (PLINK 2 could not compute a pair's kinship); "missed" (the check ran and did not flag the error).
**Source:** DECISION (director, 2026-11-22; ticket 14). Approved by the director, 2026-11-22.

### Chromosome selection
**Definition:** The optional choice, per dataset, of which chromosomes or scaffolds (VCF CHROM values) enter the QC, by include and exclude lists of names or wildcard patterns. Applied before variant QC; sites removed by it are reported, not counted as filtered.
**Not to be confused with:** Variant QC (removes unreliable sites by their data); LD pruning (removes redundant sites, for the PCA only).
**Source:** DECISION (director, 2026-11-23; Slice 1 extension). Approved by the director, 2026-11-23.

### PCA (principal component analysis)
**Definition:** A description of the main axes of genetic variation among samples, computed by PLINK 2 from the variance-standardized relationship matrix, on the retained sites after LD pruning and one sample per individual from the samples in the site statistics. It shows structure and raises no flags. Allele frequencies come from the PCA samples. With fewer than 50 individuals, LD pruning runs with PLINK 2's --bad-ld and the report warns; below T15 individuals the PCA is not assessed.
**Not to be confused with:** Hudson's F_ST (a single measure of differentiation between two groups); KING-robust kinship (relatedness of pairs).
**Source:** DECISION (director, 2026-11-23); PLINK 2 `--pca`. Approved by the director, 2026-11-23.

### LD pruning
**Definition:** Removing sites so that the remaining ones are in approximate linkage equilibrium: within a sliding window of SNPs, one site of each pair with r² above a threshold is removed (T14: `--indep-pairwise 50 5 0.2`). In this project it is applied only to the sites used for the PCA.
**Not to be confused with:** Variant QC filters (they remove unreliable sites; LD pruning removes reliable but redundant ones); one SNP per RAD locus (not applied).
**Source:** STANDARD (Anderson et al. 2010; PLINK 2 `--pca` help) for the method; PARAMETER for the values. Approved by the director, 2026-11-23.

### Observed heterozygosity (H_O)
**Definition:** The share of a sample's called sites, among the retained sites, at which its genotype is heterozygous. A description of one sample, not compared with any group.
**Not to be confused with:** F_HOM (excess homozygosity relative to the sample's own sampling group); expected heterozygosity (from allele frequencies).
**Source:** STANDARD (a direct count). In this project: DECISION (director, 2026-11-24). Approved by the director, 2026-11-24.

### Projected sample (PCA)
**Definition:** A sample placed onto PCA axes computed without it, using the PCs' allele weights (PLINK 2 `--score`). Used for relatives left out of the unrelated set. A projected sample is pulled towards the origin (projection shrinkage), so it sits nearer the centre than it would if it had been in the PCA.
**Not to be confused with:** a sample in the PCA, which shapes the axes.
**Source:** DECISION (director, 2026-11-24; ticket 23). Shrinkage: STANDARD (Lee, Zou & Wright 2010, Ann. Stat.; Zhang, Dey & Lee 2020, Bioinformatics). Approved by the director, 2026-11-24.

### Related cluster (unrelated set)
**Definition:** PCA samples linked by KING-robust kinship at or above the T9 second-degree bound (0.0884), directly or through other samples. A pair that is not assessed does not link. The unrelated set keeps one sample per cluster.
**Not to be confused with:** a family or pedigree (a cluster can join samples that are unrelated to each other, such as two parents linked through their offspring); the degree bins of single pairs.
**Source:** DECISION (director, 2026-11-24; ticket 23, Q14). Approved by the director, 2026-11-24.

### Unrelated set (PCA)
**Definition:** The PCA samples with no pair at KING-robust >= the T9 second-degree bound inside the set: from each related cluster the sample with the lowest missingness (T6; ties: first in the VCF). Third-degree and more distant pairs stay in it. The second PCA is computed on it.
**Not to be confused with:** a maximal unrelated set (such as PLINK 2 `--king-cutoff`), which can keep more samples per cluster; the site-statistic samples (one per individual, relatives kept).
**Source:** DECISION (director, 2026-11-24; ticket 23, Q14). Approved by the director, 2026-11-24.

### Samples between groups (PCA)
**Definition:** Samples nearer the centre (mean) of another sampling group's unrelated samples than of their own group's, on PC1-PC2 of the unrelated PCA, with the PC scores scaled by sqrt(eigenvalue). Descriptive, not a flag.
**Not to be confused with:** a sample swap (one possible explanation, with migration and admixture); relatives across sampling groups (a pair flag from kinship).
**Source:** ASSUMPTION (ticket 23, Q6, Q15); distance scaling: DECISION (director, 2026-11-24). Approved by the director, 2026-11-24.

### Subpopulation (simulation)
**Definition:** One of the two halves of a subdivided simulated population (for example group3_a and group3_b), split from it `subpopulation_split_generations` ago. Both halves carry the one sampling-group label in the sample sheet; the truth file records which half each individual lives in.
**Not to be confused with:** a sampling group (a label in the sample sheet); a biological population in general.
**Source:** DECISION (director, 2026-11-25; ticket 25). Approved by the director, 2026-11-25.

### Sampling group with substructure
**Definition:** A sampling group whose individuals come from more than one partly separated breeding unit, so that pairs across the units are less related than pairs within them and the group's median kinships are shifted down as a whole. Simulated in ticket 25 by a subdivided population.
**Not to be confused with:** an extreme kinship pattern of one sample; population structure between sampling groups.
**Source:** DECISION (director, 2026-11-25; ticket 25). Approved by the director, 2026-11-25.

### Shared sites (of a pair)
**Definition:** The retained sites where both samples of a pair have a genotype call. KING-robust kinship and concordance rest on them (T17).
**Not to be confused with:** retained sites (the sites kept by variant QC, T13), of which the shared sites are a subset.
**Source:** DECISION (director, 2026-11-24; ticket 20). Approved by the director, 2026-11-24.

### Contig
**Definition:** One sequence named in the VCF's CHROM column: an assembled chromosome, an unplaced scaffold, or (in a de novo VCF) a catalog locus. The QC's chromosome selection and PLINK 2's working files work per contig.
**Not to be confused with:** Chromosome (a biological chromosome; a contig is one only in a chromosome-level assembly); catalog locus.
**Source:** DECISION (director, 2026-11-28, ticket 30).

### Catalog locus
**Definition:** In Stacks de novo output, one RAD locus assembled across all samples and numbered in the catalog; a de novo VCF uses that number as its CHROM. Its position in the genome is unknown.
**Not to be confused with:** Chromosome or contig of a reference genome; a SNP (one catalog locus can hold several SNPs; the Baer's Pochard VCF keeps one per locus).
**Source:** DECISION (director, 2026-11-28, ticket 30); usage as in the Dryad README of Chaille et al. 2024 ("CHROM: Catalog locus").
