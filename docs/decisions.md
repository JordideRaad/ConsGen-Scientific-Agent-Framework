# Decision log

The director's decisions, in one place: what was decided and where it is applied. Each entry
points to the file that holds the full text; that file stays the source of truth, and this
log is its index. Built on 2026-11-23 from the `DECISION` labels in the repository (retro,
2026-11-23). ADRs in `docs/adr/` are kept for the few decisions that are hard to reverse.

**Keeping it current:** a change that records a new director decision adds a row here in the
same commit (`CODING_STANDARDS.md`, rule 2).

## Slice 1 spec grilling (G-Q labels, 2026-11-20)

G-Q2, G-Q4 and G-Q6 are not referenced anywhere in the repository; their outcome is not
recorded here.

| Label | Decision | Applied in |
|---|---|---|
| G-Q1 | A fixed workflow, not an agent; the MCP server and the investigating agent come after 28 November, measured against this baseline | spec: Overall shape |
| G-Q3 (option C) | Simulated data, with ancestry from msprime | spec: Simulation |
| G-Q5 (option B), G-Q7, G-Q8 (option B) | Two-stage QC procedure | spec: QC procedure; `variantqc.py` |
| G-Q9 | "Needs review" for a first- or second-degree pair spanning sampling groups (relatives across groups) | spec: Flags; glossary |
| G-Q10 | The planted error types, each switchable on its own | spec: Simulation; `plantederrors.py` |
| G-Q11 | Sample sheet: required `sample_id`, `individual_id`, `sampling_group`; optional `sex`, `batch` | spec: Modules 3; `samplesheet.py` |
| G-Q12 | Our own small VCF reader (plain and gzipped), cross-checked against PLINK 2 | spec: Modules; `vcf.py`; ticket 02 |
| G-Q13, G-Q17 | Threshold starting values, all PARAMETER; sensitivity analysis halves and doubles T1, T4, T5, T8, T11 | spec: Thresholds, Sensitivity analysis; `config/qc_default.toml` |
| G-Q14 | Simulation sizes in a config file | `config/sim_default.toml` |
| G-Q15 | Eval scoring: 10 seeds per error type and strength; caught / other reason / missed | spec: Eval scoring; `evaluate.py` |
| G-Q16 | One Markdown report per run, with fixed sections | spec: Report; `report.py` |
| G-Q18 | Heterozygosity per sampling group, with that group's allele frequencies (PLINK 2 `--freq`, `--read-freq`) | spec: QC procedure; `samplechecks.py` |
| G-Q19 | PLINK 2 lookup: `PLINK2` variable, then `tools/plink2/`, then `PATH` | spec: Modules 1; `plink.py`; ADR 0001 |
| G-Q20 | Reports, data and binaries not committed; eval summaries committed and linked from the README | spec: Git and files |
| G-Q21 | Cut order if time runs short | spec; `tickets/slice1/README.md` |
| G-Q22 | Command line `sciagent qc` and `sciagent eval`, each a thin wrapper; settings in TOML files | spec: Overall shape; `cli.py` |

## Director decisions by date

| Date | Decision | Applied in |
|---|---|---|
| 2026-11-20 | Glossary terms from the Slice 1 grilling (sample, replicate, duplicate, Hudson's F_ST, and others) | `knowledge/GLOSSARY.md` |
| 2026-11-20 | Spec review: a genotype without DP is missing; contamination is caught by the heterozygosity outlier check; swaps between groups scored by whether the sample is linked to its true group; paralog scoring as the share of sites removed; a duplicate needs KING at duplicate level and concordance ≥ T10. Threshold sources to be verified (done 2026-11-23) | spec: Further Notes |
| 2026-11-21 | AD not read; half-calls refused; DP read in ticket 04 | spec: Modules 2; tickets 01, 04 |
| 2026-11-21 | Simulation: Hudson's F_ST about 0.05–0.10; 20 chromosomes of about 1 Morgan (1.7e-7 per bp) | spec: Simulation; `config/sim_default.toml` |
| 2026-11-21 | The eval's QC config lists the expected sampling groups | `evals/qc_eval.toml` |
| 2026-11-21 | Sex chromosomes and chromosome names deferred to the Baer's Pochard work (open) | spec: Further Notes |
| 2026-11-22 | Extreme kinship pattern counts as a swap check | spec: Eval scoring; `evals/results/README.md` |
| 2026-11-22 | Headline false-positive share: clean samples with at least one flag | spec; glossary |
| 2026-11-22 | Paralog batch of 200 sites per eval dataset (PARAMETER) | spec: Simulation; `evals/config.toml` |
| 2026-11-22 | T8 floor on the scaled MAD (optional, default 0) tried at 0.015 and 0.020; T1 halved is 3 | spec: Thresholds; `evals/sensitivity.toml` |
| 2026-11-22 | Sensitivity ranking: largest absolute change, top 3 rows; the control and an unassessed false-positive share left out | spec: Sensitivity analysis; `sensitivity.py` |
| 2026-11-22 | Ticket 14: T13 `min_retained_sites` = 1,000 (PARAMETER), over the whole dataset (ASSUMPTION); below it the sample and pair checks are not assessed; "not assessed" counts in the denominator | spec: Thresholds, Eval scoring; ticket 14 |
| 2026-11-22 | Candidate after 28 November: a direct low-depth flag (open) | spec: Further Notes |
| 2026-11-23 | Ticket 15: `sciagent simulate`; each run clears its own dataset folders; headline results in the README | ticket 15; spec: Overall shape |
| 2026-11-23 | Retro: per-test timeout, LF helper, ticket status test, reviewer standards, this log | `CODING_STANDARDS.md`; `tests/test_repo_rules.py` |
| 2026-11-23 | Threshold sources verified. T7 0.20 kept (PARAMETER; basis Marees' relaxed pass and O'Leary's RAD examples); T2 keeps 2 × median (ASSUMPTION; source gives the mode); T3 and T8 basis wording corrected. No value changed | spec: Thresholds; `docs/threshold-sources.md` |
| 2026-11-23 | Slice 1 approved as done (QC workflow and eval); the MCP server and the agent follow | README; ticket 15 |
| 2026-11-23 | A Slice 1 extension comes before the MCP server and agent: chromosome selection, then PCA, then a PDF report, each grilled and specified first | spec: Slice 1 extension |
| 2026-11-23 | Chromosome selection: optional include and exclude lists, exact names and wildcards (`*`, `?` only), a non-matching entry is an input error, applied before variant QC and reported | spec: Slice 1 extension; ticket 16 |
| 2026-11-23 | A chromosome selection that leaves no site is an input error; the include removals are one report row with up to 10 chromosome names | spec: Slice 1 extension; `chromosomes.py`; `report.py` |
| 2026-11-23 | The git hooks keep their test output in `.git/sciagent-hooks/` (last and previous run) | ticket 16; `.githooks/_common.sh` |
| 2026-11-23 | PCA: descriptive only; PLINK 2 `--pca` on LD-pruned retained sites (T14 = 50 5 0.2), one sample per individual, relatives kept; variance share from the trace; PC1–PC2 and PC1–PC3 figures; not assessed below T13 sites after pruning or below T15 individuals (Q19, below) | spec: Slice 1 extension, Thresholds; ticket 17 |
| 2026-11-23 | PCA below 50 individuals (Q19, option B): frequencies from the PCA samples, LD pruning with `--bad-ld`, a warning in the report; not assessed below T15 = 10 individuals (PARAMETER) | spec: Slice 1 extension, Thresholds; ticket 17 |
| 2026-11-23 | A failed PCA step is "not assessed" with the reason; the other checks are still reported. The glossary entry PCA names the Q19 rules | `pca.py`; `qc.py`; glossary |
| 2026-11-23 | A failed PDF leaves the Markdown report and its provenance, with the reason; pypdf is a test-only dependency (also in the CLAUDE.md install line) | `qc.py`; `pyproject.toml`; CLAUDE.md |
| 2026-11-24 | Ticket 19: PCA before relatedness in the report; causes of heterozygosity flags explained; negative KING-robust explained, with the 10 most negative pairs and a figure of KING-robust against the lower observed heterozygosity (H_O, new glossary term) of each pair | ticket 19; glossary |
| 2026-11-24 | A pair without a finite KING-robust value (NaN, or -inf when a sample has no heterozygous call) is "not assessed", not "unrelated", and stays out of T11's median; the heterozygosity causes are shown only when there is such a flag; the scientific review's findings go to ticket 20 | `pairchecks.py`; `report.py`; ticket 19 |
| 2026-11-24 | The AI scientific reviewer (every level, and its tools) is used on simulated and public data only; for the director's own data the tools run locally and the director reads their output (option A). A pseudonymised mode is ticket 22 (option B). Reviewer tools use the report's allele frequencies | tickets 21, 22; CLAUDE.md rule 6 |
| 2026-11-24 | Ticket 21 approved: the `sciagent check` commands are in CLAUDE.md; the `scientific-review` skill names them for level 3 and takes focus areas but no tickets or conversation | CLAUDE.md; `.claude/skills/scientific-review/SKILL.md` |
| 2026-11-24 | The intermittent test failures are PLINK 2 running out of memory under 12 parallel workers (700 MiB each); the hooks keep 12 workers and a failed run is simply re-run | `.githooks`; `tests/conftest.py` |
| 2026-11-24 | The director's `scientific-review` skill is committed to the repository | `.claude/skills/scientific-review/` |
| 2026-11-24 | Findings of the scientific reviews (grilling Q1 to Q18): report evidence and fixes with T16 = DP 10 and T17 = 1,000 shared sites (ticket 20); two PCAs side by side, relatives kept and unrelated with relatives projected (ticket 23); T11 rule chosen by measurement (ticket 24); deferred: frequencies from unrelated only, reference mapping, Z removal, sexing | spec: Findings of the scientific reviews; tickets 20, 23, 24; glossary |
| 2026-11-24 | A pair on fewer than T17 shared sites whose kinship is at duplicate level stays not assessed and gets a 'needs review' flag (possible duplicate on too few shared sites); not for first or second degree, which unrelated pairs reach by chance on few sites (planted test: 4 of 18 on 30 sites); declared replicates keep 'replicates not comparable' | `pairchecks.py`; spec: Flags; ticket 20 |
| 2026-11-24 | Ticket 23: a not-assessed pair does not link two samples in the unrelated set; the between-groups distance uses PC1 and PC2 scaled by sqrt(eigenvalue); the unrelated PCs' signs are aligned with the all-individuals PCA for display | ticket 23 |
| 2026-11-24 | Ticket 23 after the scientific review: the unrelated-set bound stays at the second degree, with the effect of third-degree pairs stated; projection shrinkage stated; the kept sample's missingness named (T6); per PC, the largest share of a related cluster shown without a threshold; glossary terms Related cluster, Unrelated set, Samples between groups | spec: PCA on unrelated individuals; glossary; ticket 23 |
| 2026-11-24 | Ticket 24: the relative T11 rule is one optional key, T18 `extreme_kinship_relative_mads` (0 = the absolute rule, the default); no floor on its scaled MAD; compared in a dedicated run (`evals/t11_rule.toml`, k = 2, 3, 4); T11 stays as it is until the director decides | spec: thresholds; ticket 24 |
| 2026-11-24 | Ticket 24 bug review: under the relative rule a group needs at least T12 site-statistic samples with a median kinship; otherwise the pattern is not assessed for that group | `pairchecks.py`; spec: Flags; ticket 24 |
| 2026-11-25 | Ticket 25: before choosing the T11 rule, measure it on a sampling group with substructure: a separate simulation config where group3 is two subpopulations (split 50 and 150 generations ago; at the groups' own split time the halves split with the groups), relatives in one half; eval of the swaps and the clean data under both rules | spec: Simulation; ticket 25 |
| 2026-11-25 | The extreme kinship pattern uses the relative rule at k = 3 (T18 = 3) by default; the report shows per group the median kinships' centre, scaled MAD and the number below T11, and the PCA's between-groups list is measured on the swaps (ticket 26) | ticket 26 |
| 2026-11-25 | Ticket 26, group spread line in section 7: the number of medians, centre and scaled MAD use the site-statistic samples' medians (as the T18 limit); the number below T11 counts every sample of the group with a median (what the absolute rule would flag); the line says which is which | ticket 26 |
| 2026-11-25 | Ticket 26, PCA in the eval: both swap cases (between groups, and within group as the control) run with the PCA on, and so do the clean datasets (a background rate of samples listed between groups); the list is a separate descriptive table, not a swap check | ticket 26 |
| 2026-11-25 | A QC config without a T18 line keeps the absolute rule (T18 = 0), so an older config reproduces its results; the default config sets T18 = 3 | `config.py`; spec: thresholds; ticket 26 |
| 2026-11-23 | PDF report with fpdf2, from the same content as the Markdown, on every QC run, off in the eval and sensitivity analysis | spec: Slice 1 extension; ticket 18 |
| 2026-11-25 | Priorities to 30 November: an honest README with a reviewer guide, a read-only MCP server over the existing tools (new dependency `mcp` approved), a pilot eval of the AI reviewer on planted-error reports, a one-page explainer | conversation, 2026-11-25 |
| 2026-11-25 | Ticket 26 results: the main eval (`config_20261125T115528`) is the published baseline; the substructure_150 run is approved as a measurement of that design only; the PCA's between-groups list stays descriptive; later, section 7 may point to it when a group's centre is low | `evals/results/README.md`; ticket 26 |
| 2026-11-28 | Ticket 27: a read-only MCP server (`sciagent mcp`, stdio, server `sciagent-qc-review`) with `report_summary` and the four reviewer checks; moved into Slice 1 | ticket 27; spec |
| 2026-11-28 | `sciagent qc` writes `<report>.summary.json` (flags per check, checks not assessed, open items, approval pending), recorded in provenance; `report_summary` reads it | ticket 27 |
| 2026-11-28 | Open items: every section 8 line that mentions ASSUMPTION or PARAMETER, shown with its leading label; one label per line is later work (ticket 29) | ticket 27; ticket 29 |
| 2026-11-28 | `--root` is repeatable; the report and every file its provenance record names must lie inside a root, so the server reads simulated and public data only | ticket 27 |
| 2026-11-28 | Ticket 27 approved; demo run recorded in `docs/mcp-demo.md` (not blind, one run: a demonstration, not a measurement) | ticket 27; `docs/mcp-demo.md` |
| 2026-11-28 | A4: the one-page explainer (`docs/explainer.md`) is for readers without a coding background, linked from the README's reviewer guide | conversation, 2026-11-28 |
| 2026-11-28 | Ticket 30: in PLINK 2's working files only, numeric contig names get the prefix `loc`; a clash with an existing contig name stops the run | ticket 30 |
| 2026-11-28 | Baer's Pochard sample sheet: one sampling group `captive_NA`, sex unknown, batch `lane1`; Z/W loci kept and stated as a limitation; default QC config | ticket 30 |
| 2026-11-28 | B1: an undeclared pair is a duplicate only with KING at duplicate level and concordance >= T19 (PARAMETER; first set to 0.98, then 0.95 = T10 for now, because simulated true duplicates reach only 0.97–0.98); below it "probably close relatives, check against the pedigree" (needs review); T10 = 0.95 still checks declared replicates | ticket 30 |
| 2026-11-28 | C3: candidate explanations ordered by evidence: low heterozygosity first only for a sample flagged less heterozygous; contamination offered only with a flag for more heterozygous; no PCA evidence until a later ticket (unrelated PCA, then an outlier rule) | ticket 30 |
| 2026-11-28 | D3: dataset limitations come from a separate dataset file (`sciagent qc --dataset`), listed in section 9 and in the provenance record | ticket 30 |
| 2026-11-28 | C6: the report says when LD pruning removed no sites and words the G-Q7 limitation for one site per contig | ticket 30 |
| 2026-11-28 | Later tickets: C1 sensitivity run of T1 and T2 on the Baer's Pochard data (after the rerun); rare-allele count and PCA evidence for the explanations | ticket 30 |
| 2026-11-28 | Baer's Pochard 185–199 (concordance 0.953, just above T19 = 0.95) is borderline: not resolvable without a replicate benchmark or the studbook; noted in the dataset file and ticket 30 | ticket 30 |
| 2026-11-28 | Backlog after ticket 30 (not now): duplicates vs close relatives in inbred populations with a real replicate benchmark; T1/T2 sensitivity run; rare-allele count and PCA on unrelated individuals; chromosome naming (X, MT, chrZ); blind pilot of the AI reviewer; literature source for T19. Slice 1 is then frozen | conversation, 2026-11-28 |
| 2026-11-28 | The repository becomes public with its history unchanged; personal wording is neutralised in current files only | conversation, 2026-11-28 |
| 2026-11-28 | The README states: Claude Code wrote the code under the director's direction; the director set the scope, methods and thresholds and approved the results; verification rests primarily on known-answer tests, planted-error evals and AI code review | `README.md` |
| 2026-11-28 | Working files stay visible; placeholder folders and the two skill-planning files are removed; copied skills are credited with their licence | `THIRD_PARTY_NOTICES.md`; `tickets/backlog.md` |
| 2026-11-28 | The README reports the first real-data run with overall numbers and limits, naming no birds; detailed notes are unresolved QC observations | `README.md`; `data/README.md` |
| 2026-11-28 | Exception to G-Q20: one example report from simulated data is committed, without its filtered VCF and work files | spec: Git and files; `docs/example-report/` |
| 2026-11-28 | CI on GitHub (Windows, pinned PLINK 2): lint and fast tests | `.github/workflows/ci.yml` |
| 2026-11-28 | The eval check run `config_20261128T155754` is approved as a check run (scored identically to the baseline, which is unchanged) | `evals/results/README.md` |
| 2026-11-29 | Ticket 31: `sciagent check kinship` (CLI only, not in the MCP server) compares a report's KING-robust kinships with a published matrix: Pearson, Spearman, median and quartiles of the differences, same T9 bin share, the pairs that differ most; once on the QC run's kinships and once recomputed on the full input VCF; the published file in `data/raw/` with its checksum | ticket 31; conversation, 2026-11-29 |
| 2026-11-29 | Ticket 31: provenance printed always, and written to a new JSON file only with `--out` (never overwritten); IDs match exactly or after removing leading zeros (ASSUMPTION) | ticket 31 |
| 2026-11-29 | The G-Q20 exception is extended to a second example report: simulated data with one undeclared duplicate (`config/sim_demo_duplicate.toml`). ASSUMPTION: seed 32, outside the eval seeds (1 to 10), chosen and committed before the data were generated; the report is published whatever it shows | spec: Git and files; `docs/example-report-duplicate/` |
| 2026-11-29 | README figures: an architecture figure and a development-workflow figure (SVG), and the kinship figure of the duplicate example as the lead result; the general building-blocks diagram goes to the explainer; `scientific-review` is described as designed for this project | conversation, 2026-11-29 |
| 2026-11-29 | Ticket 32 (an exception to the Slice 1 freeze): a contig name that PLINK 2 reads as a human chromosome other than 1 to 22 stops the run, and the message lists every such name; no automatic renaming. As a precaution, the rule includes `XY`, `chr25`, `PAR1` and `PAR2`. Spec changes approved | ticket 32; spec: Further Notes |
| 2026-11-29 | README: a section on running the QC on your own data; the explainer is called a short explainer | conversation, 2026-11-29 |
| 2026-11-29 | README: no "Who did what" section, but one sentence on the roles under *How it is built*; `sciagent qc` and `sciagent eval` explained under *What is built*; the supervision section merged into the design principles; the framework comes before the example, results and own-data sections | conversation, 2026-11-29 |
| 2026-11-29 | The repository is renamed `ConsGen-Scientific-Agent-Framework` (it was `Scientific-Agent-Framework`); its title is "Scientific Agent Framework for Conservation Genetics". The package and command stay `sciagent`. The README says the workflow is designed to be reusable for other scientific code, but has only been used for conservation genetics | conversation, 2026-11-29 |
