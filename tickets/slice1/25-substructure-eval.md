# 25: Measure the T11 rules on a sampling group with substructure

**What to build:** the case behind ticket 24 in the eval. On the default simulation the absolute
and relative T11 rules give the same swap catch rates, because the simulated groups mate at
random within themselves. The director's own data had a group whose baseline kinship was
shifted down (13 of 14 samples flagged at -0.05). This ticket simulates such a group and
measures both rules on it (DECISION, director, 2026-11-25: measure the substructure case
before choosing the T11 rule).

**Blocked by:** 24

**Status:** done (approved by the director, 2026-11-25)

Decided by the director (2026-11-25):
- A separate simulation config, so that the current eval and sensitivity baselines stay
  unchanged: the same 3 groups, but group3 is two subpopulations that split from group3 some
  generations ago, sampled half and half under the one label "group3".
- Two strengths: the subpopulations split 50 and 150 generations ago (expected F_ST between
  the halves about 0.02 and 0.07, from t / (2N + t) with N = 1,000; PARAMETER values, checked
  with the simulator's true F_ST).
- Score swaps between groups (linked and unlinked), the within-group control and the
  clean-data false positives per check and per group; the other planted errors are left out.
- group3's relatives (the full-sib family and the half-sib pair) live in one half
  (group3_a); unrelated founders are split so that each half has about the same number of
  sampled individuals.
- At the groups' own split time (150 generations, the strong level) the halves are two of
  the populations that split at once.

- [x] Simulator: two optional settings, `subdivided_population` (a population name, or
  "" for none, the default) and `subpopulation_split_generations` (more than 1, at most
  `split_generations`); a config without them gives exactly the same data as before
- [x] The truth file records each individual's subpopulation and the true Hudson's F_ST
  between the halves; F_ST between sampling groups still uses the whole group
- [x] Simulation configs `config/sim_substructure_50.toml` and `config/sim_substructure_150.toml`
- [x] Eval configs with only the swap cases (`evals/substructure_50.toml`,
  `evals/substructure_150.toml`) and T11 comparison configs (`evals/t11_rule_substructure_50.toml`,
  `evals/t11_rule_substructure_150.toml`; absolute against relative k = 2, 3, 4)
- [x] Known-answer test: the true F_ST between the halves is near t / (2N + t), and each half
  holds about half of group3; planted-error test: in a substructured group the median
  kinships are shifted down against an unsubdivided group
- [x] Results note in `evals/results/README.md`, numbers traced to the result files; the
  choice of rule stays with the director

Runs 2026-11-25 (`evals/results/t11_rule_substructure_50_20261125T082801` and
`..._150_20261125T083809`, commit `9828db8`); results note in `evals/results/README.md`. The
choice of rule is open for the director.
