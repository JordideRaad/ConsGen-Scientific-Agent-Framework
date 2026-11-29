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

**Status:** ready-for-agent

Open questions for the director (to settle before building):

- [ ] Where it lives: a `sciagent check` command (reviewer tool, read-only), or a separate
  script for this dataset only
- [ ] What it reports: Pearson r (as in the scratchpad), Spearman, the median and spread of the
  differences, the share of pairs in the same T9 bin, the pairs that differ most
- [ ] How the published file enters: copied into `data/raw/baers_pochard/` with its SHA-256 in
  `data/README.md`, like the VCF
- [ ] Whether to also compare against PLINK 2 run on the authors' full SNP set, to separate
  the effect of our filters from that of the estimator

Acceptance (once the questions are settled):

- [ ] test (known answer): a tiny published matrix and `.kin0` with hand-known values give
  the expected agreement statistics
- [ ] test (planted error): IDs that do not match (for example a missing bird or a wrong
  order), a non-symmetric matrix and a diagonal other than the missing-data code stop with a
  clear message
- [ ] the comparison writes a provenance record (inputs and checksums, versions, commit)
- [ ] run on the Baer's Pochard rerun; the director approves the numbers before the README
  cites them
