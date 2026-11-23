# 16: Chromosome selection

**What to build:** the director chooses which chromosomes or scaffolds enter the QC, with
include and exclude lists in the QC config (for example: only the `CM` chromosomes, without
the Z and W accessions of a ZW bird). The report states what was selected and how many
sites each choice removed. Spec: Slice 1 extension, Chromosome selection (DECISION,
director, 2026-11-23).

**Blocked by:** None (can start immediately)

**Status:** done (approved by the director, 2026-11-23)

- [x] An optional `[chromosomes]` table with optional `include` and `exclude` lists, checked
  like the rest of the config (lists of text); without it every chromosome is kept
- [x] Exact names and wildcard patterns (`*`, `?`), case-sensitive; include first, then exclude
- [x] Known-answer test: a dataset on 3 chromosomes, with one excluded by name and one
  scaffold group excluded by pattern, keeps exactly the sites of the remaining chromosome
- [x] Planted-error test: an entry that matches no chromosome (a misspelled accession) stops
  the run with an input error that names it
- [x] Applied before variant QC: T13 and every later count use the selected sites only
- [x] The report states the lists, the sites removed per exclude entry (name or pattern), and
  the sites left for variant QC; include removals in one row with up to 10 names (see below); the QC config (with the selection) is in the provenance
- [x] The git hooks keep their test output in a log file (not committed), so an intermittent
  failure can be diagnosed
- [x] The spec, the glossary and `docs/decisions.md` match the code

Decided by the director after the review (2026-11-23): (1) include removals are one row,
followed by up to 10 chromosome names and "and K more"; (2) a selection that leaves no site
is an input error.
