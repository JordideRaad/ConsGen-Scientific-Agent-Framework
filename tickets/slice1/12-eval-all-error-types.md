# 12: Eval: all error types, published

**What to build:** the eval suite covers every planted error type and strength level, 10
seeds each, and the summary tables are committed and linked from the README.

**Blocked by:** 05, 10, 11

**Status:** done (approved by the director, 2026-11-22)

- [x] Scoring per error type uses the expected checks in the spec's scoring table
- [x] Swaps between groups are scored separately for swapped samples with and without a replicate or close relative in their true group
- [x] The within-group swap control is reported (expected catch rate about 0)
- [x] The paralog batch is reported as the share of planted sites removed by T2 or T5
- [x] Two strength levels for contamination (10%, 30%) and low depth (4, 8)
- [x] Paralog batch: 200 planted paralog sites per dataset (2% of 10,000; PARAMETER, DECISION, director, 2026-11-22)
- [x] Side findings that a planted error causes by design count as expected, not as noise (an empty ID also gives "in VCF only"; an unknown group forms a one-sample group)
- [x] Results with provenance are committed to the eval results folder; the README links to them
- [x] False positives: the headline figure is the share of clean samples with at least one flag, with the per-dataset counts beside it (DECISION, director, 2026-11-22)
- [x] Plausibility check of the results themselves: any catch rate of exactly 0 or 1, or a false-positive rate above 0, is explained in the results notes
