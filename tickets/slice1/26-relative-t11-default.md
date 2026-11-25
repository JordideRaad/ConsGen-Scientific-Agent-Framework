# 26: The relative T11 rule as the default, with group spread in the report

**What to build:** the director's choice after the measurements of tickets 24 and 25
(DECISION, director, 2026-11-25): the extreme kinship pattern uses the relative rule at
k = 3 (T18 = 3) by default. The report adds per sampling group a descriptive line, so that a
group with substructure stays visible and the absolute rule's signal does not disappear. The
claim that the PCA's "samples between groups" list covers the swaps the relative rule misses
is measured instead of assumed.

**Why (from the results notes in `evals/results/README.md`):** on 790 clean samples the
relative rule at k = 3 gave 16 to 24 extreme-kinship flags in all three designs (no, weak and
strong substructure), the absolute rule 20 to 252 (240 of them in one substructured group).
Without substructure k = 3 catches every swap between groups, as the absolute rule does; with
strong substructure it misses about half of the unlinked swaps into the substructured group.

**Blocked by:** 25

**Status:** done (approved by the director, 2026-11-25)

- [x] T18 = 3 in `config/qc_default.toml` and `evals/qc_eval.toml`; T11 stays in the config
  (used by the descriptive count) and the spec, glossary ("Extreme kinship pattern") and
  `docs/decisions.md` say the relative rule is the default
- [x] Report, section 7: per sampling group, descriptive and without a threshold: the number
  of median kinships, their centre (median) and scaled MAD, and the number of samples whose
  median is below T11 (-0.05). Groups that are too small or have no spread say so
- [x] Known-answer test: on the shifted group of ticket 24 (two subpopulations) the report
  shows the group's centre and scaled MAD and that all 21 samples are below -0.05, while only
  the outlier is flagged; planted-error test: a substructured group shows a wider scaled MAD
  than an undivided one
- [x] The existing tests that assume the absolute rule by default are updated, each with a
  comment; tests of the absolute rule keep it by setting T18 = 0
- [x] PCA measurement: the swap cases of `evals/substructure_150.toml` and `evals/config.toml`
  run with the PCA on, and the report says for each swapped sample whether the PCA lists it
  between groups (see question 1)
- [x] The main eval is re-run with the new default (new baseline; the earlier run stays for
  history) and a results note says what changed
- [x] A short results note with the numbers traced to the result files

**Decided by the director (2026-11-25), as proposed below:**
1. How is the PCA's "samples between groups" list scored in the eval? Proposed: a separate,
   descriptive row ("swapped samples listed between groups by the PCA"), not added to the
   swap checks, because the list is not a flag (DECISION, 2026-11-24: descriptive only).
2. The sensitivity analysis varies T11 (-0.025, -0.1), which does nothing once T18 > 0.
   Proposed: replace those two variants by T18 = 2 and 4 (already in `evals/sensitivity.toml`)
   and leave the full sensitivity run for later.

Answers (DECISION, director, 2026-11-25): 1. a separate, descriptive row, not a swap check;
2. the T11 variants are replaced by T18 = 2 and 4, and the full sensitivity run waits.

Before building (DECISION, director, 2026-11-25):
3. Seams: `load_config` (the default); `run_qc` -> pair-check result and section 7 text; eval config, scoring and summary on hand-made outcomes; one small `check_dataset` run with the PCA on.
4. The group spread line: count, centre and scaled MAD over the site-statistic samples' medians (as the T18 limit); the number below T11 over every sample of the group with a median.
5. The PCA runs in both swap cases (within group as the control) and in the clean datasets (background rate). Clean datasets run with the PCA when any case of the eval config sets `pca = true`.

Director review (2026-11-25): glossary change approved; the t11_rule comparison configs (variants 0, 2, 4) agreed; the T12 minimum for the spread table confirmed; the eval results need further discussion before approval.
