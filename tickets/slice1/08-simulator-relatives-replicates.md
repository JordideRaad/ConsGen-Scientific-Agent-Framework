# 08: Simulator: relatives and replicates

**What to build:** simulated datasets contain known parent-offspring, full-sib and half-sib
pairs within sampling groups, and four declared replicate pairs, all recorded in the truth
file.

**Blocked by:** 07

**Status:** done (approved by the director, 2026-11-21)

- [ ] Relatives are produced with msprime's fixed-pedigree model, or, if that cannot be combined cleanly with the three-group demography, by Mendelian transmission with recombination in our own code (ASSUMPTION; the choice is reported to the director)
- [ ] Four replicate pairs: one individual sequenced twice, with independent reads, sharing an `individual_id`
- [ ] The truth file records the pedigree and the replicate pairs
- [ ] Known-answer tests: parent-offspring pairs share an allele at every site (apart from genotype-call errors); full sibs share about half their alleles identical by descent; replicate pairs have near-identical genotype calls
- [ ] Once tickets 01 and 06 are done: KING places simulated pairs in the expected degree bins
