# 11: Eval tracer: `sciagent eval` for one error type

**What to build:** one command simulates datasets over several seeds with an undeclared
duplicate planted, runs QC on each, scores the result against the truth, measures the
false-positive rate on clean datasets, and writes a summary table with provenance (spec
seam 3).

**Blocked by:** 06, 09

**Status:** done (approved by the director, 2026-11-22)

- [ ] A catch is counted only when the duplicate finding names the planted pair; a flag from another check on those samples counts as "caught for another reason"
- [ ] False positives are measured on clean datasets with the same seeds; flags the truth explains are not false positives
- [ ] The summary table gives the catch rate, the "other reason" count and the false-positive rate, with provenance
- [ ] `sciagent eval --config` works (one smoke test with a mini config: 2 seeds, small datasets)
- [ ] Planted-error test of the scorer: a deliberately wrong QC result (missed duplicate) is scored as a miss
