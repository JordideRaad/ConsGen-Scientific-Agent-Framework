# 31: Agreement with the published kinships (Baer's Pochard)

**What to build:** a small, tested, read-only comparison of the QC run's KING-robust kinships
with the kinship matrix that Chaille et al. 2024 published on Dryad, with a provenance record,
so that the agreement can be cited in the README. Added by the director on 2026-11-29, as an
exception to the Slice 1 freeze (conversation, 2026-11-29).

Background: on 2026-11-28 a scratchpad script (not committed, no tests, no provenance) compared
`king.kin0` of the first run with `KinshpMatrix_N141_OriginalWithNegativeValues.txt`: Pearson
r = 0.993 over 9,870 pairs; ours lower by a median of 0.036 (fewer sites after variant QC and
the depth mask); 82% of pairs in the same T9 bin. These numbers are not to be cited until this
ticket has reproduced them.

Facts about the published file (checked 2026-11-28): the first 141 lines are studbook
numbers without leading zeros (`24`; the VCF has `024`), then a tab-separated 141 x 141
matrix in that order, diagonal `-1` (the README's missing-data code); KING-robust from
PLINK v2.00a on all 26,454 SNPs, not LD-pruned (paper, Empirical kinships).

**Blocked by:** 30 (done)

**Status:** in-progress

Open questions for the director (to settle before building):

Settled by the director on 2026-11-29 (conversation):

- [x] DECISION: a `sciagent check` command, `sciagent check kinship` (CLI only, not in the
  MCP server)
- [x] DECISION: it reports Pearson r, Spearman, the median and quartiles of the differences,
  the largest |difference|, the share of pairs in the same T9 bin, and the 10 pairs that differ
  most
- [x] DECISION: the published file is copied into `data/raw/baers_pochard/` with its SHA-256
  in `data/README.md`
- [x] DECISION: also compared against PLINK 2 on the full input VCF (every biallelic SNP, no
  filters, no depth mask)
- [x] DECISION (director, 2026-11-29): pairs below T17 are left out of the same-bin share, as in
  the report; spec section and glossary entries ("published kinship", "full-set kinship") approved
- [x] Agreed by the director (2026-11-29): provenance printed always and written to a new JSON
  file only with `--out`; IDs match exactly or after removing leading zeros (ASSUMPTION)

Acceptance (once the questions are settled):

- [x] test (known answer): a constant shift of 0.01 gives median -0.01 and correlations 1;
  the depth mask separates the QC and full-set comparisons; missing values and the most
  different pair (`tests/test_published_kinship.py`)
- [x] test (planted error): a missing bird, an unknown ID, a non-symmetric matrix, a wrong
  diagonal and a ragged matrix stop with a clear message
- [x] the comparison prints its provenance (inputs and checksums, versions, commit) and writes
  it with `--out`
- [ ] run on the Baer's Pochard rerun; the director approves the numbers before the README
  cites them
