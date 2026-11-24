# 21: Reviewer tools for level-3 scientific review

**What to build:** four read-only tools that the `scientific-review` skill's reviewer can run
at level 3 ("Independent"), so that a review can test alternative explanations instead of
only tracing numbers. Requested by the director on 2026-11-24, after the first level-2 review
recorded checks A8 and C8 as "not run (tool missing)".

Each tool is a `sciagent check <tool>` command and a Python function with the same contract.
They only read: the VCF, the sample sheet, a QC report folder and its provenance record. They
never change data or reports (CLAUDE.md rule 14) and return compact summaries, not files
(rule 13). They do the maths in code (rule 1).

**Blocked by:** None (can start immediately)

**Status:** ready-for-agent

- [ ] `recompute_sample_stats(report, min_dp=...)`: reruns sample missingness, observed
  heterozygosity (H_O) and F_HOM on the report's retained sites with a different genotype depth
  mask, and shows each sample's values next to the report's. Purpose: tell undercalled
  heterozygotes (technical) from real homozygosity (biological): if F_HOM falls at a stricter
  DP, the signal was technical
  - known answer: a sample whose heterozygous calls all have DP 6 to 9 keeps them at
    `min_dp=5` and loses them at `min_dp=10`
  - planted error: a `min_dp` below the report's T1 is refused (it would unmask calls the QC
    treated as missing), with a clear message
- [ ] `pair_overlap(report, sample_a, sample_b)`: the sites a kinship value rests on: sites
  both samples are called at, the heterozygous calls of each there (N_Aa), double
  heterozygotes (N_Aa,Aa), opposite homozygotes (N_AA,aa), and KING-robust recomputed from
  them (Manichaikul et al. 2010, Eq. 11)
  - known answer: on a small dataset the recomputed KING-robust equals PLINK 2's value in the
    report's working files
  - planted error: a pair where one sample is 90% missing shows the low overlap
- [ ] `summarise_by(report, column="batch")`: sample missingness and mean depth per value of a
  sample-sheet column (batch, sampling group, sex), and per replicate copy where samples share
  an individual
  - known answer: two batches with known depths and missingness give those summaries
  - planted error: a batch with lower depth stands out; an unknown column name is refused
- [ ] `check_provenance(report)`: compares the provenance record with the files on disk:
  checksums of every input and output, the config's thresholds against the recorded ones,
  the tool and package versions against those installed, and the git state
  - known answer: an untouched report folder passes every comparison
  - planted error: a changed input file, a changed threshold and a different PLINK 2 version
    are each reported, by name
- [ ] Every tool checks that its report folder holds a provenance record, and stops with a clear
  message if not
- [ ] The commands are listed in the README and in `CLAUDE.md` (the director approves changes to
  `CLAUDE.md`); the `scientific-review` skill's evidence pack can name them (a proposal for the
  director, who owns that skill)

Open questions for the director:
- Q1: may the tools read the director's own (possibly private) data? They run locally and print
  summaries; whether those summaries may go to the reviewer, which is an AI model, falls under
  CLAUDE.md rule 6 and the skill's step 2.
- Q2: `recompute_sample_stats` needs per-group allele frequencies for F_HOM, as the QC does: use
  the same samples and frequencies as the report (proposal), or recompute them at the new DP?
