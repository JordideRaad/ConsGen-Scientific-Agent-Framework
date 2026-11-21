# 01: Tracer bullet: `sciagent qc` end to end

**What to build:** the director runs one command on a tiny VCF, a sample sheet and a QC
config, and gets per-sample missingness, a Markdown report with all nine spec sections and
a provenance record. Most report sections are placeholders that say "not yet implemented";
the "Needs director approval" section is real. This is the thinnest complete path through
the QC run seam.

**Blocked by:** None (can start immediately)

**Status:** done (approved by the director, 2026-11-21)

- [ ] Our own VCF reader reads plain and gzipped VCF: sample names, CHROM, POS, REF, ALT and FORMAT GT (DP moved to ticket 04; AD dropped: DECISION, director, 2026-11-21)
- [ ] The QC config (TOML) is loaded; an unknown or missing key gives an actionable error
- [ ] The sample sheet is read and the required columns (`sample_id`, `individual_id`, `sampling_group`) are checked
- [ ] Per-sample missingness is computed (known-answer test on a hand-made VCF)
- [ ] The QC run function returns a result and writes the report and provenance into the chosen output folder only; inputs are never modified
- [ ] The report has the nine spec sections; unimplemented sections say so plainly (never an implied pass)
- [ ] Provenance records input paths and SHA-256 checksums, config, Python and package versions, git commit and dirty flag, start and end time
- [ ] `sciagent qc --vcf --samples --config --out` works (one smoke test)
- [ ] Planted-error test: a VCF with a malformed line, or a sheet missing a required column, stops with an actionable message
