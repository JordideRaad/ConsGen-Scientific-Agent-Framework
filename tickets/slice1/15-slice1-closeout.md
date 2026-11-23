# 15: Slice 1 close-out: from a fresh clone to a QC report and the eval results

**What to build:** someone who clones the repository can follow the README alone to install
the project, run `sciagent qc` on a dataset and get a report, and run the eval. The README
shows the Slice 1 eval results and says Slice 1 is done. This meets the README's "Done when"
for Slice 1 before the milestone (28 November 2026). Proposed by Claude after ticket 14
(DECISION, director, 2026-11-23: close-out before the data-based T13 value and later slices).

**Blocked by:** 14

**Status:** done (approved by the director, 2026-11-23)

- [x] A fresh-clone check: a new clone in a new folder, set up and run from the README
  instructions only, with every step that needed more than the README fixed in the README
- [x] A dataset to run `sciagent qc` on, available from a documented command (Q1), and recorded in `data/README.md` (source, command, checksums)
- [x] The README's "Getting started" gives the full set-up (Python environment, PLINK 2,
  the dataset) and drops "R dependencies", because Slice 1 uses no R
- [x] The README shows the headline eval results (Q3), with a link to
  `evals/results/`
- [x] The README marks Slice 1 as done (after the director approves this ticket)
- [x] The "Run QC, run evals" line in `CLAUDE.md` filled in (the director approves changes
  to `CLAUDE.md`)
- [x] Eval and sensitivity output files are written with LF line endings, tested
- [x] The eval work folder no longer grows with every run (Q2), tested
- [x] All tests pass; the eval re-run from the fresh clone gives the same results as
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

Fresh-clone check (2026-11-23): a clone of `chore/slice1-closeout` into a new folder, set
up from the README only (PLINK 2 downloaded from the link in `tools/README.md`, checksum
matched). Every step worked without anything beyond the README. The simulated dataset's
checksums matched `data/README.md`, and the eval (9 minutes; the published run took 11) gave the same counts and catch
rates as `config_20261122T124834` and the same false positives (30 of 790); the only
differences were the "Not assessed" column (all 0) from ticket 14 and the blank approval
form. That reproduction stayed in the scratch folder and is not committed.

Known limitation: a run clears only the folders of its current cases and seeds. Folders of a
case or seed that was later dropped from the config stay until removed by hand (they are in
`data/intermediate/` and can be regenerated).
