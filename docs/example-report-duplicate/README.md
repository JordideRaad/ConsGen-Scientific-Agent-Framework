# Example QC report: an undeclared duplicate (simulated data)

The output of one `sciagent qc` run. **No real animals:** the data are simulated (seed 32; 80
samples in 3 sampling groups, 10,000 SNPs) with one planted problem: one individual was
sequenced again under another individual's ID
([`config/sim_demo_duplicate.toml`](../../config/sim_demo_duplicate.toml);
[`data/README.md`](../../data/README.md)).

- [Report (Markdown)](qc_sim_seed32_2026-11-29.md), the same report as
  [PDF](qc_sim_seed32_2026-11-29.pdf)
- [Provenance record](qc_sim_seed32_2026-11-29.provenance.json) and
  [machine-readable summary](qc_sim_seed32_2026-11-29.summary.json)

![KING-robust kinship of every pair; two ringed pairs near 0.48 share sample group3_26_L1, next to four pairs without a ring](qc_sim_seed32_2026-11-29_kinship.png)

What to look for (section 7 of the report):

- **The planted duplicate is flagged.** `group3_26_L1` is really individual `group3_04`, which
  the sample sheet lists with two libraries. It matches both, so two pairs are ringed (kinship
  0.476 and 0.478, concordance 0.981 and 0.982).
- **Four pairs with the same kinship are not flagged.** They are the declared replicates
  (kinship 0.476 to 0.481, concordance 0.981 to 0.985): the sample sheet says each pair is one
  individual. Kinship alone cannot tell the two cases apart; the sample sheet does.
- **Two flags on samples with nothing planted:** `group1_08_L1` and `group1_17_L1`, extreme
  kinship pattern, "needs review". Both are just past the limit (-0.033 and -0.034, against
  -0.031).
- **The report does not decide:** it changes nothing and ends with an approval section for a
  person (section 10). It is left unfilled here: this is an example of the tool's output.

About these files:

- **Not picked for its result.** The config and the seed were committed before the data were
  generated; this is the only run. It is one example, not a catch rate: for those, see the
  [eval results](../../evals/results/README.md).
- Run from a clean tree at the commit named in the provenance record.
- **Edited after the run:** in the provenance record only, the local folder prefix was
  removed from the file paths, so they are relative to the repository root.
- The filtered VCF and PLINK 2 work files are not committed. `sciagent check` needs them,
  so run the commands in [`data/README.md`](../../data/README.md) to make your own report
  before checking one.
- Committing this report is an exception to the rule that reports are not committed
  ([decision log](../decisions.md), 2026-11-29).
