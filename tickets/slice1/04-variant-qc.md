# 04: Variant QC (two-stage)

**What to build:** the QC run applies the spec's two-stage variant QC and report section 4
shows how many sites each filter removed, in order. The filtered variant set is written to
the output folder. Sample missingness is now computed after the depth mask and the
biallelic filter, as the spec's step 2 requires (ticket 01 computed it on all input sites).

**Blocked by:** 02, 03

**Status:** done (approved by the director, 2026-11-21)

- [ ] The VCF reader also reads FORMAT DP (moved here from ticket 01; DECISION, director, 2026-11-21)
- [ ] Only biallelic SNPs are kept
- [ ] Genotypes with DP below T1 are set to missing; a genotype with no DP counts as missing (DECISION, spec review)
- [ ] Site statistics leave out samples with missingness above T6; the report says which samples were left out of the site statistics and that they are still checked
- [ ] Filters T3 (site call rate), T4 (MAF), T5 (heterozygote excess per sampling group, only in groups of at least T12) and T2 (maximum mean depth) are applied in a fixed order
- [ ] Report section 4: a table of sites removed per filter, in order, with the threshold used
- [ ] Known-answer tests: hand-made VCFs where the expected surviving sites are known for each filter
- [ ] Planted-error tests: a site with clear heterozygote excess in one group is removed by T5; a very high-depth site is removed by T2; a failed sample does not drive site removal
