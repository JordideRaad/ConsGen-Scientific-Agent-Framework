# 19: Report clarity: PCA before relatedness, and what flags and negative kinship mean

**What to build:** three changes that make the QC report easier to read, found when the
director ran the pipeline on their own dataset (2026-11-24):

1. The PCA section comes before the relatedness section, so the report follows the usual
   order of a population-genetic analysis: filtering, sample checks, structure, relatives.
   Only the report order changes; the PCA already uses the filtered sites.
2. Section 5 explains what a heterozygosity flag can mean, per direction, and which columns
   of the report help tell the causes apart.
3. The relatedness section explains why KING-robust kinship can be strongly negative (down
   to −1 and beyond), and shows a short diagnostic of the most negative pairs.

The rest of the director's questions of 2026-11-24 (which relatedness estimator to use for
management: Queller & Goodman, ML estimators in `related`, PC-Relate, NgsRelate) are not part
of this ticket: they go to a grilling round for Slice 2, with an eval on simulated relatives.

**Blocked by:** None (can start immediately; 18 is done)

**Status:** done (approved by the director, 2026-11-24)

- [x] Report order: 6. Population structure (PCA), 7. Relatedness; sections 1 to 5 and 8 to 10
  unchanged. Only the report order changes, not the order of the analyses
- [x] Section 5, below the sample flags, lists the possible causes of a heterozygosity flag
  (ASSUMPTION: candidate explanations, not a diagnosis), each with the columns to check:
  - less heterozygous than its sampling group (high F_HOM): inbreeding; low depth or allelic
    dropout (mean depth, missingness); degraded DNA (missingness); a founder from a less
    diverse source; in a ZW or XY species, the sex chromosomes when they were not excluded
    (sex, chromosome selection)
  - more heterozygous than its sampling group (low F_HOM): contamination (a mixture of two
    samples' DNA); a hybrid or admixed individual; paralogs left after filtering; a batch
    with higher depth (mean depth, batch)
  - the text repeats that F_HOM is a QC measure, not F_PED and not an inbreeding estimate
- [x] Section 7 (relatedness) explains negative KING-robust values: the estimator assumes both
  samples come from one homogeneous population, so pairs across differentiated groups, and
  samples with few heterozygous calls, give negative values, which can pass −1; they do not
  mean "less than unrelated". Source: Manichaikul et al. 2010 and PLINK 2's documentation of
  `--make-king`, both checked, with the formula quoted from the source, not from memory
- [x] Observed heterozygosity (H_O) per sample: the share of its called retained sites that
  are heterozygous, calculated in code (Q3); known-answer test with a sample of known H_O
- [x] Section 7 shows the 10 most negative pairs (Q1) with, per pair: the KING-robust value,
  whether the two samples are in the same sampling group, and the less heterozygous sample
  (lower H_O) with its H_O, F_HOM, missingness and mean depth (nothing new is flagged)
- [x] A figure (Q2): KING-robust kinship of every pair against the lower H_O of the pair,
  colour = within or across sampling groups; in the report, the PDF and the provenance
- [x] Known-answer test: in a simulated dataset with 3 sampling groups, the most negative
  pairs are across groups, and the diagnostic says so
- [x] Planted-error test: a sample with heterozygous calls masked (simulated allelic dropout)
  appears in the most negative pairs, and the diagnostic shows its high F_HOM
- [x] The PDF report follows the same order and shows the new text and table (it is made from
  the same report lines; the line-by-line check covers it)
- [x] Tests that find sections by number are updated; the spec's Report section and
  `docs/decisions.md` match the code

Decided by the director (2026-11-24):
- Q1: the table shows the 10 most negative pairs (a display choice, not a threshold).
- Q2: a figure as well: KING-robust against the lower heterozygosity of each pair.
- Q3: that heterozygosity is the observed heterozygosity H_O (new glossary entry), not F_HOM,
  because F_HOM is relative to each sample's own group and so not comparable across groups.

Decided by the director after the review (2026-11-24): (1) a pair without a finite
KING-robust value is "not assessed", not "unrelated" (found by the planted dropout test);
(2) the causes of a heterozygosity flag are shown only when there is one; (3) the findings
of the scientific review go to ticket 20.
