# 17: PCA

**What to build:** every QC report includes a principal component analysis as a first look
at the variation in the dataset: a table of eigenvalues and variance shares, the PC1–PC2 and
PC1–PC3 figures coloured by sampling group, and the PC1–PC4 coordinates per sample. It is
descriptive and raises no flags. Spec: Slice 1 extension, PCA (DECISION, director,
2026-11-23).

**Blocked by:** 16

**Status:** in-progress

- [x] LD pruning for the PCA only with T14 (PLINK 2 `--indep-pairwise 50 5 0.2`), added to the
  QC config and checked like the other thresholds; the report gives the sites kept
- [x] PLINK 2 `--pca` (standard computation), up to 10 PCs (at most individuals minus 1), on the
  samples in the site statistics, one per individual (the replicate with the lowest
  missingness); left-out samples listed by name
- [x] Per PC its eigenvalue and its share of the trace of PLINK 2's relationship matrix,
  computed in code
- [x] Figures PC1 vs PC2 and PC1 vs PC3: colour by sampling group, marker shape by sex when
  the sheet has a `sex` column; table of PC1 to PC4 per sample
- [x] Known-answer test (tiny dataset): PC1 and the eigenvalues equal an independent numpy
  computation on the variance-standardized genotype matrix, up to sign
- [x] Known-answer test (simulated): the 3 sampling groups form separate clusters on PC1–PC2
- [x] Planted-error test: a sample swapped between groups sits in its true group's cluster
- [x] Below 50 individuals: frequencies from the PCA samples, LD pruning with `--bad-ld`, and a
  warning in the report; not assessed below T15 individuals (Q19, DECISION, director, 2026-11-23)
- [x] Not assessed when fewer than T13 sites remain after pruning or fewer than T15
  individuals, with the reason in the report
- [x] Off in the eval and the sensitivity analysis (internal option); a test checks that
  `sciagent qc` includes it
- [x] The spec, the glossary and `docs/decisions.md` match the code

Open for the director (2026-11-23): (1) a failed PCA step is "not assessed" with the
reason, and the rest of the QC is still reported (ASSUMPTION, Claude); (2) the glossary entry
"PCA" to mention the Q19 rules (proposal in the status report).
