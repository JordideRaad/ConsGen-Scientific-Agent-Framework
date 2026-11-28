# Example QC report (simulated data)

The output of one `sciagent qc` run, so you can read a report without installing anything.
**No real animals:** the data are simulated (seed 27; 79 samples in 3 sampling groups,
10,000 SNPs) with one planted problem: sample `group3_18_L1` has a mean depth of 4
([`config/sim_demo_low_depth.toml`](../../config/sim_demo_low_depth.toml);
[`data/README.md`](../../data/README.md)).

- [Report (Markdown)](qc_sim_seed27_2026-11-28.md), the same report as
  [PDF](qc_sim_seed27_2026-11-28.pdf)
- [Provenance record](qc_sim_seed27_2026-11-28.provenance.json) and
  [machine-readable summary](qc_sim_seed27_2026-11-28.summary.json)

What to look for:

- **The planted problem is flagged:** `group3_18_L1` for missingness (section 5).
- **One flag on a sample with nothing planted:** `group2_07_L1`, extreme kinship pattern,
  "needs review" (section 7).
- **The report does not decide:** it ends with an approval section for a person (section 10).
  It is left unfilled here: this is an example of the tool's output.

About these files:

- Run from a clean tree at the commit named in the provenance record.
- **Edited after the run:** in the provenance record only, the local folder prefix was
  removed from the file paths, so they are relative to the repository root.
- The filtered VCF and PLINK 2 work files are not committed. `sciagent check` needs them,
  so run the commands in [usage](../usage.md) to make your own report before checking one.
- Committing this report is an exception to the rule that reports are not committed
  ([decision log](../decisions.md), 2026-11-28).
