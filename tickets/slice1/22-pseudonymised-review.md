# 22: Pseudonymised mode for reviews of real data

**What to build:** an optional mode in which everything an AI reviewer would see about a
dataset is pseudonymised, so that the director can decide to have reports on real data
reviewed by the `scientific-review` skill without sample IDs, group names or file paths
leaving the computer (DECISION, director, 2026-11-24, option B; option A, simulated and public
data only, stays the default).

**Blocked by:** 21

**Status:** ready-for-agent

- [ ] A `--pseudonymise` option for the reviewer tools of ticket 21: sample IDs become S001,
  S002, ... (in VCF order), sampling groups G1, G2, ..., batches B1, B2, ..., and file paths
  their bare file names
- [ ] The same pseudonyms for a copy of the report, its provenance record and the `_work/`
  outputs the reviewer reads, written to a separate review folder; the original report folder
  is never changed
- [ ] The key (pseudonym -> real name) is written only to the director's machine, next to the
  original report, and is never part of what the reviewer receives
- [ ] Known-answer test: on a simulated report, every sample ID, group name and path in the
  pseudonymised copy is replaced, and the numbers are unchanged
- [ ] Planted-error test: a real sample ID left anywhere in the pseudonymised copy (for example
  inside a free-text evidence string or a figure) is detected, and the copy is refused
- [ ] Figures: the pseudonymised copy redraws or leaves out figures that show names
- [ ] The README says what the mode does and does not protect: per-animal statistics stay
  visible under pseudonyms, and whether that is acceptable for a dataset is the data owner's
  and the director's decision

Open questions for the director (to settle before building):
- Q1: are per-animal statistics under pseudonyms acceptable for your data, or does the data
  owner need to agree first?
- Q2: should the pseudonyms change per review (harder to link reviews) or stay the same
  (easier to compare reviews over time)?
