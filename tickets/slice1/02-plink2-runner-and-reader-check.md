# 02: PLINK 2 runner and VCF reader cross-check

**What to build:** the QC run can call PLINK 2, records its build string in provenance, and
fails with a clear message if PLINK 2 is missing. Our VCF reader is shown to agree with
PLINK 2's reading of the same VCF (spec seam 4, DECISION G-Q12).

**Blocked by:** 01

**Status:** done (approved by the director, 2026-11-21)

- [ ] PLINK 2 is found via the `PLINK2` environment variable, then the local tools folder, then `PATH` (ADR 0001)
- [ ] If not found, the error names all three places checked and points to the tools README
- [ ] A non-zero PLINK 2 exit raises an error that quotes the relevant log lines
- [ ] The PLINK 2 build string appears in provenance
- [ ] Known-answer test: on a hand-made VCF, our reader and PLINK 2 agree on every genotype and on per-sample and per-site missingness
- [ ] Planted-error test: a VCF where our reader would mis-parse (for example a missing GT) is detected by the cross-check
- [ ] Tests that need PLINK 2 skip with a clear message when it is absent; the skip count shows in the test summary
