# 07: Simulator tracer: three sampling groups, read level

**What to build:** from a simulation config and a seed, the simulator writes a VCF (GT, DP,
AD), a sample sheet and a truth file for three sampling groups of unrelated individuals,
with read-level depth and genotype calls (spec seam 2).

**Blocked by:** None (can start immediately)

**Status:** done (approved by the director, 2026-11-21)

- [ ] msprime simulates three groups split from a common ancestor; sizes, SNP count, chromosomes and demography come from the config (PARAMETER)
- [ ] Per genotype: depth from a negative binomial (mean from config), reads per allele with a sequencing error rate (config), genotype called from allele depths
- [ ] The VCF has unique positions, names that PLINK 2 accepts, and GT, DP and AD
- [ ] The truth file records the seed, the config and the sample-to-group mapping
- [ ] The same seed gives an identical dataset; a different seed gives a different one
- [ ] Known-answer tests: mean simulated depth is close to the configured mean; genotype calls at high depth match the true genotypes; F_ST between groups falls in the configured target range (about 0.05 to 0.10)
- [ ] Once ticket 01 is done: `sciagent qc` runs on a simulated dataset without errors
