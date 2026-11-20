# 12: Eval: all error types, published

**What to build:** the eval suite covers every planted error type and strength level, 10
seeds each, and the summary tables are committed and linked from the README.

**Blocked by:** 05, 10, 11

**Status:** ready-for-agent

- [ ] Scoring per error type uses the expected checks in the spec's scoring table
- [ ] Swaps between groups are scored separately for swapped samples with and without a replicate or close relative in their true group
- [ ] The within-group swap control is reported (expected catch rate about 0)
- [ ] The paralog batch is reported as the share of planted sites removed by T2 or T5
- [ ] Two strength levels for contamination (10%, 30%) and low depth (4, 8)
- [ ] Results with provenance are committed to the eval results folder; the README links to them
- [ ] Plausibility check of the results themselves: any catch rate of exactly 0 or 1, or a false-positive rate above 0, is explained in the results notes
