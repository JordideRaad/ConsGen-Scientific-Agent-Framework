# 20: Report evidence and fixes (findings of the scientific reviews)

**What to build:** the report gives the director the evidence behind each flag and never
contradicts itself, following the two scientific reviews of 2026-11-24 (the level-2 review
of the simulated demo report, and the director's external review of their own dataset's
report). Decided in a grilling round (director, 2026-11-24, Q1, Q3, Q4, Q5, Q9, Q10). No
methodology changes except the new thresholds T16 and T17.

**Blocked by:** None (can start immediately)

**Status:** done (approved by the director, 2026-11-25)

- [x] Undeclared duplicates (Q1): when duplicate-level pairs are not declared as replicates,
  section 3 and the summary say so: "N duplicate-level pairs are not declared as replicates;
  downstream statistics count them as separate individuals; fix the sample sheet and rerun".
  Nothing changes automatically (CLAUDE.md rule 4)
- [x] T11 flag text (Q3): names low heterozygosity (inbreeding, allelic dropout) and chance
  first, then a sample from another population; the flag row shows the sample's H_O and F_HOM
- [x] Heterozygosity flags (Q4): each shows F_HOM at a stricter genotype depth (T16, DP 10,
  PARAMETER) next to the sample's depth and missingness; no automatic "technical" or
  "biological" label; the report never suggests removal
- [x] Shared sites (Q5): every listed or flagged pair shows its number of shared sites; a pair
  with fewer than T17 (1,000, PARAMETER) is "not assessed: too few shared sites", not placed in
  a degree bin
- [x] Third-degree pairs within a sampling group are listed, not flagged, with the lower H_O of
  each pair (Q9; spec change)
- [x] Report text (Q10):
  - one sample per individual in the "most negative pairs" table
  - genotype error as a third, smaller cause of low KING-robust values; the degree bins are
    approximate in an inbred population
  - section 5 points to the sample flags in section 7, and the summary gives flag counts per
    section
  - missingness and depth per batch in section 5
  - the number of individuals for each group tested for heterozygote excess, with a low-power
    note below 10 individuals
- [x] Rendering fixes (Q10): no "Checks not run in this version: ." when the list is empty;
  the garbled F_HOM sentence in section 5; each group's heterozygosity range printed; the
  summary mentions the PCA; the T11 comment in the default config; T2's median shown
  unrounded
- [x] Known-answer and planted-error tests for each behaviour change: an undeclared duplicate
  pair gives the section-3 message; a pair with fewer shared sites than T17 is not assessed;
  a sample whose heterozygous calls are all at DP 6 to 9 shows a changed F_HOM at T16; a
  third-degree pair within a group is listed
- [x] T16 and T17 in the configs, checked like the other thresholds; the spec, the glossary and
  `docs/decisions.md` match the code

Decided by the director (2026-11-24): a pair below T17 whose kinship is at duplicate level
stays not assessed and named in section 7, and also raises a "needs review" flag: "possible
duplicate on too few shared sites". First approved for first and second degree too, then
narrowed to duplicate level only after the planted test showed 4 of 18 unrelated pairs on 30
shared sites in those bins by chance (0.107 to 0.179; the duplicate was 0.500). Known answer:
an undeclared duplicate pair at 30 shared sites with T17 = 50 gets the flag; unrelated pairs
(including those chance values) and declared replicates below T17 do not.
