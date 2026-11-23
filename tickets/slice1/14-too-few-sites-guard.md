# 14: Too few sites: report "cannot assess" instead of flags

**What to build:** when variant QC leaves too few sites, the sample checks and pair checks
are reported as "too few sites to assess", and raise no flags. This replaces flags computed
from a handful of sites. Found in the ticket 13 sensitivity analysis: with T1 = 10, 0 to 2
of 10,000 sites were retained, and the QC still raised 967 duplicate findings and flagged
75% of clean samples (DECISION, director, 2026-11-22: a new small ticket before the next
work).

**Blocked by:** None (can start immediately; 13 is done)

**Status:** done (approved by the director, 2026-11-23)

Decided before building (director, 2026-11-22, grilling round):
- The guard covers all sample and pair checks (missingness, F_HOM, duplicate, replicate
  discordance, relatives across groups, extreme kinship pattern); sheet validation and
  variant QC still run.
- One minimum for all checks, T13 `min_retained_sites` = 1,000 (PARAMETER); a data-based
  value from thinned clean datasets comes later.
- Counted over the whole dataset, not per sampling group (ASSUMPTION).
- Eval: "not assessed" is its own verdict, counted in the denominator, with its own column;
  the summary states how many clean samples could not be assessed.

- [x] A new threshold in the QC config (PARAMETER, value set by the director), checked like
  the others (type and range), and recorded in the spec's threshold table
- [x] Below it, the affected checks raise no flags, the report states "too few sites to
  assess" with the number retained, and the summary says the run could not assess those checks
- [x] Known-answer test: a dataset with exactly the minimum is assessed; one site fewer is not
- [x] Planted-error test: a dataset where every site but one fails the call rate raises no
  duplicate, kinship or heterozygosity flags
- [x] The eval and the sensitivity analysis score a check that could not be assessed as
  "not assessed", not as caught or missed, and show it in their summaries
- [x] The T1 = 10 variant of the sensitivity analysis re-run to confirm, with the notes in
  `evals/results/README.md` updated
