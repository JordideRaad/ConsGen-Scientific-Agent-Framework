# 06: Pair checks and the kinship figure

**What to build:** report section 6 shows KING-robust kinship for all pairs in degree bins,
genotype concordance where relevant, the four pair flags and the list of within-group close
pairs, plus a kinship figure.

**Blocked by:** 04

**Status:** done (approved by the director, 2026-11-21)

- [ ] KING-robust kinship via PLINK 2 for all pairs, classified into the T9 degree bins
- [ ] Genotype concordance is computed for declared replicate pairs and for any duplicate-level pair
- [ ] Flag a, *duplicate*: undeclared pair at duplicate level and concordance at or above T10
- [ ] Flag b, *replicate discordance*: declared replicates below the duplicate bin or below T10
- [ ] Flag c, "needs review": first- or second-degree pair spanning different sampling groups
- [ ] Flag d, "needs review": median kinship to all other samples below T11
- [ ] First- and second-degree pairs within a sampling group are listed, not flagged
- [ ] Figure: kinship distribution with the degree-bin boundaries, embedded in the report
- [ ] Known-answer tests: identical, parent-offspring and unrelated hand-made pairs fall in the expected bins
- [ ] Planted-error tests: one test per flag a to d
