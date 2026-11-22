# 13: Sensitivity analysis

**What to build:** a table showing how catch rates, false-positive rates and flag counts
change when T1, T4, T5, T8 and T11 are each halved and doubled, one at a time (DECISION
G-Q13, G-Q17).

**Blocked by:** 12

**Status:** done (approved by the director, 2026-11-22)

- [x] Each of T1, T4, T5, T8 and T11 is run at half and double its starting value, one at a time, with all others at their starting values
- [x] Also try a floor on the MAD for the heterozygosity outlier rule (T8): the tracer eval showed about 1.8% of clean samples flagged, clustered in groups where the MAD came out small (DECISION, director, 2026-11-22)
- [x] The table shows the change against the baseline for catch rates per error type, false-positive rate and number of flagged samples
- [x] Results with provenance are committed next to the main eval results
- [x] The summary names which thresholds the results are most sensitive to, as input for the director's decision
