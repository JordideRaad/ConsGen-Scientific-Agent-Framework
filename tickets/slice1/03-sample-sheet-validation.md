# 03: Full sample-sheet validation

**What to build:** report section 3 lists every sample-sheet problem, recognises declared
*replicates*, and marks *sampling groups* too small to assess.

**Blocked by:** 01

**Status:** done (approved by the director, 2026-11-21)

- [ ] Samples in the VCF but not in the sheet, and in the sheet but not in the VCF, are listed
- [ ] Empty and duplicated `sample_id` values are reported
- [ ] Optional `sex` (M, F, unknown) and `batch` are validated and summarised; invalid values are reported
- [ ] Samples sharing an `individual_id` are recognised as declared *replicates* and listed
- [ ] Sampling groups with fewer than T12 samples are reported as "too small to assess"
- [ ] Known-answer test: a clean sheet gives no findings and the expected replicate list
- [ ] Planted-error tests: one test per problem type above, each found and named correctly
