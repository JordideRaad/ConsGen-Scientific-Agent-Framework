# 15: Slice 1 close-out: from a fresh clone to a QC report and the eval results

**What to build:** someone who clones the repository can follow the README alone to install
the project, run `sciagent qc` on a dataset and get a report, and run the eval. The README
shows the Slice 1 eval results and says Slice 1 is done. This meets the README's "Done when"
for Slice 1 before the milestone (28 November 2026). Proposed by Claude after ticket 14
(DECISION, director, 2026-11-23: close-out before the data-based T13 value and later slices).

**Blocked by:** 14

**Status:** in-progress

- [ ] A fresh-clone check: a new clone in a new folder, set up and run from the README
  instructions only, with every step that needed more than the README fixed in the README
- [ ] A dataset to run `sciagent qc` on, available from a documented command (see open
  question Q1), and recorded in `data/README.md` (source, command, checksums)
- [ ] The README's "Getting started" gives the full set-up (Python environment, PLINK 2,
  the dataset) and drops "R dependencies", because Slice 1 uses no R
- [ ] The README shows the headline eval results (see open question Q3), with a link to
  `evals/results/`, and marks Slice 1 as done once the director approves
- [ ] The "Run QC, run evals" line in `CLAUDE.md` filled in (the director approves changes
  to `CLAUDE.md`)
- [ ] Eval and sensitivity output files are written with LF line endings, tested
- [ ] The eval work folder no longer grows with every run (see open question Q2), tested
- [ ] All tests pass; the eval re-run from the fresh clone gives the same results as
  `config_20261122T124834` (same seeds, same code)

Decided before building (director, 2026-11-23):
- Q1: a `sciagent simulate --seed N --out DIR` command writes one clean simulated dataset
  with the eval's simulation settings (option A). The director will also run the tool on
  their own dataset once this is done: locally, by the director, never shared with Claude
  or any AI service (CLAUDE.md rule 6). The README explains how.
- Q2: each eval and sensitivity run clears its own work folder before it starts; the last
  run's QC reports stay until the next run.
- Q3: the README shows a short table of headline catch rates and the false-positive share,
  with one line on what the results do not show, and links to `evals/results/`.
