# 05: Sample checks and their figures

**What to build:** report section 5 lists per-sample mean depth, missingness and
heterozygosity with flags, each showing value, threshold and evidence, plus two figures.

**Blocked by:** 04

**Status:** done (approved by the director, 2026-11-21)

- [ ] Mean depth per sample is reported
- [ ] Missingness above T7 is flagged
- [ ] Heterozygosity is computed per sampling group with that group's allele frequencies (PLINK 2 `--freq`, then `--read-freq`) without the small-sample correction (DECISION, director, 2026-11-21: PLINK 2's small-sample modifier overrides --read-freq)
- [ ] Outliers outside median ± 3 scaled MAD (T8; MAD × 1.4826, DECISION, director, 2026-11-21) within the sampling group are flagged; groups below T12 are "too small to assess"
- [ ] Every flag shows sample, check, value, threshold and evidence
- [ ] Figures: heterozygosity against missingness per sampling group, and depth per sample, embedded in the report
- [ ] Known-answer test: heterozygosity on a hand-made dataset matches values worked out on paper and PLINK 2's output
- [ ] Planted-error tests: a sample with raised heterozygosity is flagged; a sample with high missingness is flagged; a group with naturally lower diversity is not flagged
