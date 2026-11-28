# 30: First QC run on real public data (Baer's Pochard ddRAD)

**What to build:** make `sciagent qc` run on the Baer's Pochard VCF of Chaille et al. 2024
(J Hered 115(1):19–31, doi:10.1093/jhered/esad069; Dryad doi:10.5061/dryad.6t1g1jx3m, CC0),
then run it and review the report as a first observation (no truth file, so no catch rates).

Facts from the files (checked 2026-11-28): Stacks v2.41 de novo; 141 captive birds from 21
North American facilities, no wild birds; 26,454 SNPs, all `PASS`, already filtered by the
authors (MAF ≥ 0.02, r = 0.90) and one SNP per catalog locus; CHROM is the Stacks catalog
locus number (2 to 2,872,665); no sex or batch information in the files.

Problem: PLINK 2 assumes human chromosomes. On this VCF it stops with "Invalid chromosome code
'29'", and loci 23–26 would be read as X, Y, XY and MT.

Decisions (director, 2026-11-28, conversation):
- DECISION: fix in code. In the PLINK 2 working files only, a contig name made only of digits
  gets a prefix (`29` -> `loc29`). The input VCF, the filtered VCF and the report keep the
  original names; the report states that the prefix was used.
- DECISION: sample sheet with one sampling group `captive_NA`; `sample_id` = `individual_id`
  = studbook number as in the VCF (e.g. `024`); sex `unknown`; batch `lane1` (one NovaSeq lane).
- DECISION: Z/W loci cannot be identified (de novo, no sex data). All loci stay in; the
  report records this as an ASSUMPTION/limitation.
- DECISION: run with `config/qc_default.toml` unchanged; the report says the input was
  already filtered by the authors.

**Blocked by:** None

**Status:** in-progress

- [ ] test (known answer): numeric contig names are prefixed in every PLINK 2 working VCF;
  other names are unchanged
- [ ] test (planted error): a VCF with numeric contigs, including 23–26 and one above 26,
  runs through `sciagent qc` (before the fix it stops on PLINK 2)
- [ ] test: a prefixed name that collides with an existing contig name stops the run with
  a clear message
- [ ] report states the prefix rule when it was used
- [ ] raw files in `data/raw/baers_pochard/` (read-only, not committed), documented in
  `data/README.md` with source, licence, SHA-256 and date; sample sheet in
  `data/intermediate/baers_pochard/`
- [ ] QC run, `scientific-review` on the report, first-observation summary for the director
