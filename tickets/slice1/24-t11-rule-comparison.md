# 24: T11 rule comparison: absolute or relative

**What to build:** a measurement for the director's choice of the extreme kinship pattern
rule (T11). Both reviews of 2026-11-24 found that the absolute threshold (-0.05) measures each
group's baseline rather than outliers: about 5% of clean simulated samples, and 13 of 14
samples in one group of the director's data (DECISION, director, 2026-11-24, grilling Q2,
Q16: measure first, then decide).

**Blocked by:** 20

**Status:** done (approved by the director, 2026-11-25)

- [x] A relative T11 rule as an option in the QC config (default off): a sample is flagged when
  its median kinship lies below its group's median of the per-sample medians minus k x the
  scaled MAD (k a PARAMETER), as T8 does for F_HOM
- [x] Eval: the absolute rule (-0.05) and the relative rule at k = 3, on the same datasets;
  the catch rates for swaps between groups (linked and unlinked) and the false-positive share
- [x] Sensitivity analysis: the relative rule at k = 2 and k = 4
- [x] A short results note in `evals/results/README.md`, with the numbers traced to the result
  files, and the choice left to the director; T11 stays as it is until the director decides
- [x] Known-answer test: in a group whose median kinship is shifted down as a whole, the
  absolute rule flags every sample and the relative rule flags only the true outlier

Decided by the director before building (2026-11-24): the rule is one optional key, T18
`extreme_kinship_relative_mads` (0 = the absolute rule); no floor on the scaled MAD (a group
whose medians have no spread is not assessed); the comparison runs from a dedicated config,
`evals/t11_rule.toml` (k = 2, 3, 4 on the eval's datasets), and `evals/sensitivity.toml` gets
k = 2 and 4 for future runs.

Run 2026-11-24 (`evals/results/t11_rule_20261124T185920`, commit `56ac4b9`); results note in
`evals/results/README.md`. The choice of rule is open for the director.
