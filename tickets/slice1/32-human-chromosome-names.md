# 32: Stop on contig names that PLINK 2 reads as human chromosomes

**What to build:** before any PLINK 2 working file is written, stop with a message that lists
every contig name PLINK 2 would read as a human chromosome other than an autosome (1 to 22).
Added by the director on 2026-11-29 as an exception to the Slice 1 freeze (conversation,
2026-11-29).

Problem (tested on 2026-11-29 with PLINK v2.0.0-b.1.4 and `--allow-extra-chr`): some names
stop PLINK 2 with an unclear message. Others run without a warning, but their sites are left out
of some analyses, which breaks `CODING_STANDARDS.md` rule 3 (nothing disappears silently). Bird
assemblies can have autosomes with these names. An optional `chr` and upper or lower case make
no difference.

| Name | What PLINK 2 does |
|---|---|
| `X`, `0X`, `chr23` | stops: no sex information |
| `chr27` and higher, `chr024`, `chr001` | stops: invalid chromosome code |
| `Y`, `0Y`, `chr24` | leaves the sites out of KING, `--het`, `--hardy` and sample missingness |
| `M`, `0M`, `MT`, `chr26` | leaves the sites out of KING, `--het` and `--hardy` |
| `chr0`, `chr00` | the sites are in neither output list of the LD pruning, so they do not reach the PCA |
| `XY`, `chr25`, `PAR1`, `PAR2` | used in every step tested, but with a special meaning |
| names such as `chr1` to `chr22`, `chrZ`, `chrW`, `chr1A`, `chr24_random`, `contig_24`, accessions | used as ordinary contigs |

A name made only of digits gets the prefix `loc` (ticket 30), so it is not affected.

Decisions:

- DECISION (director, 2026-11-29): stop and list the names; the user renames them in a copy
  of the VCF or excludes them in the config. No automatic renaming: the tool cannot know
  whether `chr24` is an autosome in the species.
- DECISION (director, 2026-11-29): as a precaution, the rule also covers `XY`, `chr25`,
  `PAR1` and `PAR2`, although they were used in every step tested.
- A name with a space stops the run too (found in code review): PLINK 2 ends a name at the
  first space, so it would read `chr24 ` as `chr24`.
- The check runs after the chromosome selection, so excluded contigs do not stop a **QC run**.

Known limits, in the backlog:

- `check kinship` recomputes KING on the whole input VCF, without the chromosome selection. If
  that VCF has one of these names, the command now stops with the message. Until ticket 32 it
  either stopped with PLINK 2's own error or left out those sites without a warning.
  How the comparison should handle contigs excluded from the QC is a method choice.
- PLINK 2 merges different spellings of one autosome, such as `chr1`, `Chr1` and `chr01`.
  This can affect the LD pruning for the PCA.

How the table was made: one small VCF per name (200 sites on a neutral contig and 100 on the
tested name), run through `--make-king-table`, and for a subset of names also through `--het`,
`--hardy midp`, `--missing sample-only`, `--freq` and `--indep-pairwise 50 5 0.2`. The scripts
were not kept. `tests/test_human_contig_names.py` covers the rule, and checks that accepted
names lose no sites.

**Blocked by:** 30 (done)

**Status:** done (approved by the director, 2026-11-29)

- [x] test (planted error): a VCF with several such names stops before any output is
  written, and the message lists all of them and says what to do
- [x] test: the same VCF runs when those contigs are excluded in the config
- [x] test (known answer): contig names that pass the check give the same results as neutral
  names: missingness, H_O, F_HOM, kinship, its shared sites and the number of PCA sites
- [x] test: the reviewer tools that write their own PLINK 2 files (`check stats`,
  `check kinship`) stop too
- [x] test (planted error): a name with a space stops the run
- [x] spec, decision log, usage guide, README and backlog updated; the spec no longer lists
  `chrZ` as a problem
