# 23: PCA with relatives kept and on unrelated individuals, side by side

**What to build:** the report shows two PCAs next to each other: the current one (every
individual, relatives kept) and one computed on unrelated individuals with the relatives
projected onto its axes. Both reviews of 2026-11-24 found that families drive PC2 to PC4;
the unrelated PCA shows structure without them, and the side-by-side view shows the
difference (DECISION, director, 2026-11-24, grilling Q6, Q7, Q12 to Q15).

**Blocked by:** 20

**Status:** done (approved by the director, 2026-11-25)

- [x] The unrelated set (Q14): no pair with KING-robust >= 0.0884 (first or second degree)
  within the set; from each related cluster the sample with the lowest missingness is kept
  (ties: first in the VCF); the others are projected
- [x] The unrelated PCA: PLINK 2 `--pca allele-wts` on the unrelated set (same LD pruning,
  frequencies, T15, T13 and `--bad-ld` rules as the current PCA); every other sample projected
  with PLINK 2 `--score` (glossary: Projected sample)
- [x] If the unrelated set has fewer than T15 individuals, only the unrelated panel is "not
  assessed"; the current PCA is still shown
- [x] Figures (Q12): PC1-PC2 and PC1-PC3, each with two panels side by side, "All individuals
  (relatives kept)" and "Unrelated individuals; relatives projected (open markers)"; the same
  colours (group) and shapes (sex); each panel with its own axis scales
- [x] Tables (Q13): eigenvalues and variance shares for both PCAs side by side; the PC1-PC4
  table per sample with both PCAs' coordinates and a "projected" column
- [x] Between groups (Q6, Q15): samples nearer the centre (mean) of another sampling group's
  unrelated samples than their own group's, on PC1-PC2 of the unrelated PCA, are listed
  (ASSUMPTION; descriptive, not a flag)
- [x] Known-answer test: on a dataset of unrelated individuals the two PCAs agree (up to sign);
  a projected sample lands where it would be if it had been in the PCA (within a tolerance)
- [x] Planted-error test: in a simulated dataset with a large family, the family dominates a PC
  of the current PCA and not of the unrelated one; a swapped sample is listed as between groups
- [x] Off in the eval and the sensitivity analysis, as the current PCA; the spec, the glossary
  and `docs/decisions.md` match the code

Decided by the director before building (2026-11-24):
- A pair that is "not assessed" (fewer than T17 shared sites, or no finite kinship) does not
  link two samples in the unrelated set (ASSUMPTION; as for T11).
- The between-groups distance uses the PC1 and PC2 scores scaled by sqrt(eigenvalue), so each
  PC weighs by the variance it explains.
- The unrelated PCs' signs are aligned with the PCs of the all-individuals PCA for display
  (DISPLAY CHOICE; a sign flip only, stated in the report).

Built (2026-11-24): "every other sample projected" is read as the glossary defines it: the
relatives left out of the unrelated set; left-out replicates and failed samples are still not
projected (spec: PCA). The swapped-sample test uses a two-group synthetic dataset (fast)
rather than the simulator.

After the scientific review (level 3, simulated seed 1; DECISION, director, 2026-11-24): keep
the second-degree bound and state that third-degree pairs stay in the set (seed 1: the
half-sib pair group3_05/06, KING 0.051, drives unrelated PC3); state projection shrinkage;
name the missingness (T6); show per PC the related cluster with the largest share. Quick
check on seed 1, for information: one per cluster keeps 64 (0.0884) or 63 (0.0442) individuals;
PLINK 2 `--king-cutoff` keeps 67 (0.0884) or 66 (0.0442).
