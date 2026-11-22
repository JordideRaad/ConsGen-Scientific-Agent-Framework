# 09: Simulator: sample-level planted errors

**What to build:** each sample-level planted error can be switched on separately, and the
truth file records exactly which samples are affected and at what strength.

**Blocked by:** 08

**Status:** done (approved by the director, 2026-11-22)

- [ ] Undeclared duplicate: one individual sequenced twice under two different `individual_id` values
- [ ] Swap between groups: two samples from different sampling groups exchange labels; the truth file records whether each swapped sample has a replicate or a first- or second-degree relative in its true group
- [ ] Swap within a group (the known-undetectable control)
- [ ] Low-depth sample at mean depth 4 and 8
- [ ] Sample-sheet errors: ID in VCF only, ID in sheet only, empty ID, duplicated ID, unknown sampling group
- [ ] Each error type is switchable on its own in the config
- [ ] Tests: for each error type, the truth holds in the written data (for example the duplicate's genotypes match its source; the low-depth sample has the planted mean depth)
