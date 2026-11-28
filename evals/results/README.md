# Eval results

Each run writes two files named after the eval config and the start time: a summary (`.md`) and
the details with provenance (`.json`: configs with checksums, software versions, git commit).

| Run | What it is |
|---|---|
| [`config_20261128T155754`](config_20261128T155754.md) | Check run before publication: the main eval config at git commit `1d8b845`, clean tree. Its cases, clean-data results and PCA listing are identical to the current baseline's. Approved by the director, 2026-11-28, as a check run; the baseline is unchanged. |
| [`config_20261125T115528`](config_20261125T115528.md) | **Current baseline** (approved by the director, 2026-11-25). Ticket 26: every planted error type, 10 seeds, the relative T11 rule at k = 3 (the new default), the PCA on in the swap cases and the clean datasets; git commit `7e6715d`, clean tree. Notes at the end of this file. |
| [`substructure_150_20261125T121619`](substructure_150_20261125T121619.md) | Ticket 26: the swap cases on the substructured simulation (split 150), relative rule k = 3, PCA on; git commit `76c3f30`, clean tree. Approved as a measurement of this design (2026-11-25). Notes at the end of this file. |
| [`config_20261122T124834`](config_20261122T124834.md) | Earlier baseline (absolute T11 rule). Ticket 12: every planted error type, 10 seeds, git commit `7c441e5`, clean tree. Kept for history; notes below. |
| [`t11_rule_substructure_50_20261125T082801`](t11_rule_substructure_50_20261125T082801.md) | Ticket 25: the T11 rule comparison on a simulation where group3 is two subpopulations split 50 generations ago; git commit `9828db8`, clean tree. Decided: the relative rule at k = 3 (ticket 26). Notes at the end of this file. |
| [`t11_rule_substructure_150_20261125T083809`](t11_rule_substructure_150_20261125T083809.md) | Ticket 25: the same, split 150 generations ago; git commit `9828db8` (marked uncommitted: only the result files of the run before it were present). Decided: the relative rule at k = 3 (ticket 26). |
| [`t11_rule_20261124T185920`](t11_rule_20261124T185920.md) | Ticket 24: the T11 rule comparison (absolute against relative, k = 2, 3, 4), git commit `56ac4b9`, clean tree. Decided: the relative rule at k = 3 (ticket 26). Notes at the end of this file. |
| [`config_20261122T110027`](config_20261122T110027.md) | Ticket 05 tracer run (undeclared duplicate only). Kept for history. |
| [`sensitivity_20261122T192709`](sensitivity_20261122T192709.md) | **Current sensitivity run.** Ticket 14 re-run with the too-few-sites guard (T13 = 1,000), git commit `a2424a3`, clean tree. Same variants and datasets as ticket 13. Awaiting director approval. Notes at the end of this file. |
| [`sensitivity_20261122T151308`](sensitivity_20261122T151308.md) | Ticket 13: sensitivity analysis (T1, T4, T5, T8, T11 halved and doubled; T8 floor), git commit `fec7f71`, clean tree. Approved by the director, 2026-11-22. Notes at the end of this file. |

Run the eval with `sciagent eval --config evals/config.toml` and the sensitivity analysis with
`sciagent sensitivity --config evals/sensitivity.toml`.

**Status: approved by the director, 2026-11-22.** These are measurements, not decisions.

## Notes on the earlier baseline (absolute T11 rule, ticket 12)

The ticket requires an explanation for every catch rate of exactly 0 or 1 and for any false
positives. The data are simulated (3 sampling groups of 25 individuals, 79 samples, 10,000
SNPs). The rates therefore show how the checks behave on this simulation. They do not show how
the checks would perform on a real dataset. The explanations below come from the QC reports
in the eval work folder. Each is labelled **checked** (the reports or truth files show it) or
**ASSUMPTION** (a likely cause that has not been tested).

### Catch rates of 1.00

- **Undeclared duplicate (10/10).** Two samples of one individual give KING-robust kinship
  near 0.5 and concordance near 1, well above the duplicate bin (> 0.354) and T10 (0.95). An
  error this large should always be caught. **Checked.**
- **Swap between groups, linked (7/7).** Every sample also had an extreme kinship pattern
  flag. Most were also caught through their link:
  - 4 by relatives across sampling groups;
  - 1 by a duplicate finding (a replicate of the swapped DNA in its true group);
  - 1 by replicate discordance.

  **Checked.**
- **Swap between groups, unlinked (13/13).** All 13 were caught **only** by the extreme
  kinship pattern. DNA from another sampling group has negative KING kinship to the group on
  its label. The 3 simulated groups are clearly separated, so the median kinship falls below
  T11 (−0.05). This is the director's decision of 2026-11-22 to count the extreme kinship
  pattern as a swap check. Under the earlier scoring this row was 1/14.
  - **ASSUMPTION:** with weaker structure between groups (lower F_ST), this rate would drop.
    The sensitivity analysis on T11 in ticket 13 will show how close the swapped samples sit
    to the threshold.
- **Contamination 30% (10/10).** A 30% mixture adds many heterozygous calls. F_HOM falls far
  below the group range. **Checked.**
- **Low depth 4 and 8 (10/10 each).** At mean depth 4 or 8, many genotypes fall below T1
  (DP < 5 counts as missing). Sample missingness rises above T7. **Checked** for both
  strengths.
  - The two strengths give the same rate, so this test does not show where detection starts
    to fail. A run with a depth between 8 and 15 would show that.
- **Sheet errors (10/10 for each of the 5 types).** These checks are deterministic: a missing,
  extra, empty, duplicated or unknown ID is always found. A rate of 1.00 is expected. The
  side findings that come with these errors by design are counted as expected, not as false
  positives:
  - an empty ID also gives "in VCF, not in sample sheet";
  - an unknown group forms a one-sample group.

  **Checked.**

### Catch rates between 0 and 1, and of 0

- **Swap within a group, control, unlinked (0/11).** This is the expected result: within its
  own group, the swapped DNA looks like any other member. No check can see it without a
  replicate or close relative. This confirms that the checks do not flag swaps they cannot
  detect. **Checked.**
- **Swap within a group, control, linked (4/9).** All 4 caught samples were linked through a
  **replicate**, and were caught by a duplicate finding or replicate discordance. The 5
  missed samples were linked only through **relatives** (half-sibs and full-sibs) in the
  **same** group (for example, seed 3: group2_25_L1 through group2_01, 02 and 04). The
  relatives across sampling groups flag cannot fire when the swap stays within one group. No
  current check compares the declared pedigree with genomic kinship. **Checked.**
  - Slice 2 (the kinship and pedigree consistency checker) is where these swaps would be
    caught.
- **Contamination 10% (7/10).** This result was published by the director's decision of
  2026-11-22. All 3 misses had lower F_HOM than their group median, but stayed inside the
  outlier range (median ± 3 × scaled MAD):

  | Seed | Sample | F_HOM | Group range | Source |
  |---|---|---|---|---|
  | 8 | group3_22_L1 | −0.063 | −0.070 to 0.049 | QC report |
  | 9 | group1_15_L1 | −0.086 | about −0.126 to 0.114 | recomputed from the report's F_HOM table |
  | 10 | group3_16_L1 | −0.080 | about −0.159 to 0.125 | recomputed from the report's F_HOM table |

  In seeds 9 and 10, the group's spread of F_HOM is wide, so the range is wide too. A 10%
  mixture is a weak signal close to the detection limit of a MAD rule, and missing some of
  them is plausible. T8 and the MAD floor are tested in ticket 13. **Checked** (values);
  **ASSUMPTION** (why the spread is wide in those groups has not been investigated).
- **Paralog sites (1,913 of 2,000 = 0.96).** 3 sites were removed by another filter (other
  reason), and 84 sites were kept. Per dataset, 4 to 13 sites were kept. **ASSUMPTION:** the
  kept sites have a low ALT frequency in the true copy, so neither heterozygote excess (T5)
  nor maximum depth (T2) is reached. This has not been checked site by site.

### False positives on clean data: 3.8% of samples (30 of 790)

Over 10 clean datasets there were 34 flags on 30 samples. None of them are explained by the
truth:

- **20 extreme kinship pattern flags** (needs review).
  - 16 of them lie between −0.050 and −0.056, just past T11 (−0.05). T11 sits at the edge of
    the clean distribution in this simulation.
  - Two are clearly lower (−0.080 and −0.091).
  - **Checked** (values). The sensitivity analysis on T11 in ticket 13 shows the trade-off:
    a lower T11 cuts these false positives, but may lose unlinked swaps.
- **14 heterozygosity findings.** These cluster in groups with a small scaled MAD: 6 come from
  groups with a scaled MAD of 0.012, and 7 from groups with 0.020 to 0.022.
  - **Checked** (MAD values).
  - **ASSUMPTION:** a small MAD makes the range narrow, so normal spread falls outside it. A
    MAD floor, which the director asked to try, is part of ticket 13.
- **4 samples have both flags.** **ASSUMPTION:** a sample with more heterozygous calls has
  more negative KING-robust kinship, so the two checks are partly linked.

### What this run does not show

- Performance on real data, or on populations with weaker structure than the simulation.
- How sensitive the results are to the thresholds. That is ticket 13.
- Swaps within a group detected through pedigree relatives. That is Slice 2.

## Notes on the sensitivity analysis (ticket 13)

**Status: approved by the director, 2026-11-22; no threshold changed.** The run changes one threshold at a time over the same
100 datasets as the ticket 12 eval (1,300 QC runs). Its baseline reproduces the ticket 12
results exactly (for example, 30 of 790 clean samples flagged, contamination 10% at 7/10),
so the two runs score the same data in the same way. **Checked.**

### What the results show

- **T1 doubled (10) breaks the QC, it does not tune it.** With mean depth 15 (negative
  binomial, size 5), DP < 10 is common, so most genotypes become missing. The site call rate
  filter (T3, 0.90) then removes 9,996 or more of the 10,000 sites, leaving 0 to 2 sites per
  dataset (baseline: about 6,200). On so few sites, nearly every pair looks like a duplicate
  (967 duplicate findings on clean data) and 75% of clean samples are flagged. The catch
  rates in that column are artefacts, including the control's rise to 0.64. **Checked**
  (retained sites in every clean dataset).
  - This is also an interaction: T1 doubled is really T1 together with T3. A one-at-a-time
    analysis cannot separate them.
  - The QC report gave the number of retained sites, but it did not warn that 0 to 2 sites
    are too few to check anything. This led to ticket 14.
  - **Re-run after ticket 14** (`sensitivity_20261122T192709`): with T13 = 1,000, every
    dataset at T1 = 10 is below the minimum, so the sample and pair checks are "not
    assessed". Every planted-error case except sheet errors and paralog sites is now
    "not assessed" (catch rate 0, counted in the denominator), and 0 of 790 clean samples
    are flagged (was 592), all 790 unassessed. The false-positive share of this variant is
    left out of the ranking (DECISION, director, 2026-11-22). Sheet errors (1.00) and
    paralog sites (0.94) are unchanged, because sheet validation and variant QC still run.
    The baseline and all other variants are identical to the ticket 13 run. **Checked.**
  - T1 still ranks first (-1.00), now through the "not assessed" catch rates. That is a
    real cost of T1 = 10 (the QC cannot check anything), not an artefact.
- **T1 halved (3):** low depth 8 drops from 10/10 to 0/10. Low depth is only detected
  through T1: genotypes with DP below T1 become missing, which raises sample missingness
  above T7. At depth 8, DP < 3 is rare. So the low-depth catch rate is a property of T1, not
  a separate check. **Checked** (2 of the misses were flagged for another reason, 8 not at
  all).
- **T8 is a clear trade-off for contamination 10%:**
  - At 1.5, contamination 10% is caught 9/10, but 16% of clean samples are flagged (116
    heterozygosity findings).
  - At 6, contamination 10% is caught 0/10, and there are no heterozygosity findings on clean
    data. 2.5% of clean samples are flagged, all of them by the extreme kinship pattern.
  - Contamination 30% stays at 10/10 at both values.
- **T11 is a clear trade-off for swaps between groups:**
  - At −0.025, 33% of clean samples are flagged (251 needs-review flags).
  - At −0.10, the false-positive share falls to 1.8%, but unlinked swaps drop from 13/13 to
    6/13 and linked swaps to 6/7.
  - The control rows also move at −0.025 (linked 0.44 to 0.89, unlinked 0 to 0.27). This is
    an artefact of a looser threshold: more samples get flagged, not real detection. It is
    why the control is left out of the ranking.
- **T4, T5 and the T8 floor have hardly any effect** (all changes 0.01 or less):
  - The floor of 0.020 lowers the heterozygosity findings on clean data from 14 to 9 and
    costs no catch.
  - T5 doubled removes 1% more paralog sites.

### Limitations

- These results come from one simulation design (clear structure between groups, mean depth 15).
  The ranking is likely to change with other depth or structure.
- One at a time: interactions (T1 with T3, T8 with its floor) are not tested.
- The ranking orders thresholds by their single largest change, so a collapse (T1 = 10)
  ranks first. Since ticket 14 that collapse shows as "not assessed", not as artefactual
  flags. Read the per-threshold tables, not only the ranking.

## Notes on the T11 rule comparison (ticket 24)

Run: [`t11_rule_20261124T185920`](t11_rule_20261124T185920.md) (details and provenance in the
`.json`), `sciagent sensitivity --config evals/t11_rule.toml`, git commit `56ac4b9`, clean
tree; 100 simulated datasets (the eval's 10 seeds), 400 QC runs, 2026-11-24 18:59 to 19:31
UTC. Baseline: the absolute rule (T11 = -0.05, T18 = 0). Variants: the relative rule at
k = 2, 3 and 4 (T18). The run was not repeated on the final code. The commits after it change
the relative rule only where a group has no spread or fewer than T12 median kinships (now "not
assessed"). Whether that case occurred in the run was not checked; with 10,000 sites per
dataset and T17 = 1,000 it is unlikely (ASSUMPTION). The absolute rule is not touched. The other
changes are refactoring and wording.

These are measurements. **The choice of rule is the director's; T11 stays as it is until then.**

### Swaps and other planted errors (from the `.md` summary)

| Row | Absolute | k = 2 | k = 3 | k = 4 |
|---|---|---|---|---|
| Swap between groups (linked) | 1.00 | 1.00 | 1.00 | 0.86 |
| Swap between groups (unlinked) | 1.00 | 1.00 | 1.00 | 0.85 |
| False-positive share (all checks) | 0.04 | 0.07 | 0.03 | 0.02 |
| Clean samples flagged (of 790) | 30 | 58 | 26 | 18 |

Every other row (duplicates, contamination, low depth, sheet errors, paralogs, the within-group
control) is the same under every rule.

### False positives of the extreme kinship pattern itself

Counted with `evals/results/t11_clean_flags.py` from the `.json` (flags on the 790 clean
samples whose check is "extreme kinship pattern"; samples per simulated group):

| Rule | Extreme kinship pattern flags | Per group | Other flags |
|---|---|---|---|
| Absolute (T11 = -0.05) | 20 | group1 9, group2 3, group3 8 | 14 |
| Relative, k = 2 | 49 | group1 15, group2 15, group3 19 | 14 |
| Relative, k = 3 | 16 | group1 4, group2 4, group3 8 | 14 |
| Relative, k = 4 | 8 | group1 3, group3 5 | 14 |

### What this shows, and what it cannot

- **On this simulation, k = 3 matches the absolute rule on every swap and has slightly fewer
  false positives** (16 against 20 extreme-kinship flags on 790 clean samples). k = 2 doubles
  the false positives; k = 4 misses about 15% of the swaps between groups. **Checked** (the
  tables above).
- **The simulation does not contain the problem the ticket is about.** The simulated groups
  mate at random within themselves, so their median kinships sit near 0 and the absolute rule
  is not shifted. The director's own data had one group where 13 of 14 samples were flagged
  (grilling Q2, Q16): a group whose baseline is shifted down as a whole, for example by
  substructure. The known-answer test
  `tests/test_t11_relative.py::test_a_shifted_group_the_absolute_rule_flags_all_the_relative_rule_only_the_outlier`
  builds such a group (two subpopulations in one sampling group, median kinships -0.065 to
  -0.129, plus one sample from a third population at about -0.33): the absolute rule flags all
  21 samples, the relative rule at k = 3 only the outlier. **Checked** (the test passes).
  That real groups behave like this test is an **ASSUMPTION**.
- **What the relative rule gives up:** it compares each sample with its own group, so it
  cannot see a group that is shifted as a whole, for example a sampling group that is
  entirely mislabelled or mostly contaminated. The other checks (PCA, relatives across groups,
  heterozygosity) still apply. It also needs a spread: a group whose medians have no spread is
  not assessed. **ASSUMPTION** (reasoning, not measured).
- Limits of the measurement: one simulation design (3 groups, 25 individuals, F_ST about 0.05
  to 0.10, random mating within groups), 10 seeds; no group with substructure was simulated.

### For the director

- Choose the rule: keep the absolute T11 (-0.05); switch to the relative rule (T18 = 3 measured
  here as equal on swaps and slightly better on false positives); or first add a simulated
  group with substructure to the eval, to measure the case the ticket is about.

## Notes on the T11 rule comparison with substructure (ticket 25)

Runs: [`t11_rule_substructure_50_20261125T082801`](t11_rule_substructure_50_20261125T082801.md)
(group3's halves split 50 generations ago; true F_ST between the halves expected about 0.02)
and [`t11_rule_substructure_150_20261125T083809`](t11_rule_substructure_150_20261125T083809.md)
(split 150 generations ago, at the groups' own split; expected about 0.07). Both from
`sciagent sensitivity --config evals/t11_rule_substructure_<split>.toml`, git commit `9828db8`;
10 seeds, the swap cases and the clean datasets only (DECISION, director, 2026-11-25). The 150
run's provenance says "uncommitted changes": the only uncommitted files were the result files
of the 50 run, written just before it (checked with `git status`). An earlier pair of runs
was set aside: the 50 run crashed on a bug (msprime events out of order, fixed in `9828db8`)
and the 150 run had an edited test file in the tree.

These are measurements. **The choice of rule is the director's; T11 stays as it is until then.**

### Clean data: extreme kinship pattern flags (of 790 clean samples, about 263 per group)

Counted with `evals/results/t11_clean_flags.py` from the `.json` files:

| Rule | Split 50: flags (group3) | Split 150: flags (group3) |
|---|---|---|
| Absolute (T11 = -0.05) | 46 (35) | 252 (240) |
| Relative, k = 2 | 51 (13) | 39 (11) |
| Relative, k = 3 | 23 (6) | 24 (7) |
| Relative, k = 4 | 12 (4) | 7 (1) |

For comparison, without substructure (ticket 24): absolute 20, k = 3 16.

### Swaps between groups and the within-group control (from the `.md` summaries)

| Row | Split | Absolute | k = 2 | k = 3 | k = 4 |
|---|---|---|---|---|---|
| Swap between groups (linked) | 50 / 150 | 1.00 / 1.00 | 1.00 / 1.00 | 1.00 / 1.00 | 1.00 / 1.00 |
| Swap between groups (unlinked) | 50 / 150 | 1.00 / 1.00 | 1.00 / 0.85 | 0.92 / 0.54 | 0.85 / 0.54 |
| Swap within group (control, unlinked) | 50 / 150 | 0.09 / 0.64 | 0.00 / 0.09 | 0.00 / 0.00 | 0.00 / 0.00 |

### What this shows

- **The absolute rule reproduces the problem from the director's data.** With strong
  substructure (split 150) it flags 240 of group3's clean samples, about 91% (240 of about
  263), against 2 and 10 in the other groups. With weak substructure (split 50) it flags 35 in
  group3, against 5 and 6. **Checked** (table above).
- **The absolute rule's perfect swap scores at split 150 are partly empty.** Because nearly
  every group3 sample is flagged anyway, a swap involving group3 is "caught" whatever its DNA.
  The within-group control, which should stay near 0, is "caught" in 0.64 of cases. That
  control can also swap DNA between group3's two halves, which is then partly detectable.
  **Checked** (the control row) / **ASSUMPTION** (that the control's catches come from the
  blanket flagging, not from cross-half swaps; not separated).
- **The relative rule (k = 3) removes the false positives but misses swaps into a
  substructured group.** At split 150 it catches 7 of 13 unlinked swapped samples. Every miss
  is in a dataset whose swap involves group3; in the two datasets where only the group3-labelled
  sample was scored (seeds 6 and 9), that sample was missed (`.json`, case details). A group
  made of two halves has a wide spread of median kinships, so its limit (median minus 3 scaled
  MADs) sits low, and DNA from another group no longer falls below it. **Checked** (the misses)
  / **ASSUMPTION** (the mechanism, from the rule's form; not measured per sample). At split 50
  it catches 12 of 13.
- **k = 2** at split 150 catches 11 of 13 with 39 clean flags; at split 50 it catches all, but
  with 51 clean flags (more than the absolute rule's 46). **Checked.**

### For the director

There is no rule here that is best on every row. The trade-off, in this simulation:

- Absolute (-0.05): every swap flagged, but a substructured group is flagged almost entirely,
  so its flags carry little information.
- Relative k = 3: few false positives in every design, but at strong substructure about half
  of the unlinked swaps involving that group are missed. The PCA's "samples between groups"
  list is a second, independent check for those, but it is not measured here (the PCA is off
  in the eval).
- Relative k = 2: in between.

Options include choosing one rule, reporting both side by side, or using the relative rule
with a group-level note when a group's medians are spread wide. The decision is the director's.

## Notes on the relative T11 rule as the default (ticket 26)

Runs: [`config_20261125T115528`](config_20261125T115528.md) (the main eval, git commit
`7e6715d`) and [`substructure_150_20261125T121619`](substructure_150_20261125T121619.md) (the
swap cases on the simulation where group3 is two subpopulations split 150 generations ago, git
commit `76c3f30`). Both from a clean tree (provenance: no uncommitted changes), 10 seeds, the
relative rule at k = 3 (T18 = 3; DECISION, director, 2026-11-25). The swap cases and the clean
datasets ran with the PCA on, for its "samples between groups" list (a descriptive table, not a
swap check; DECISION, director, 2026-11-25).

These are measurements; approving them is the director's.

### The new baseline against the old one

- **Catch rates: unchanged in every row** against the earlier baseline
  (`config_20261122T124834`), and equal to the k = 3 column of the ticket 24 comparison
  (`t11_rule_20261124T185920`). **Checked** (the two `.md` summaries).
- **Clean data: 26 of 790 samples flagged (3.3%)**, against 30 (3.8%) under the absolute rule:
  14 heterozygosity findings (unchanged) and 16 extreme kinship pattern flags (20 before). Equal
  to ticket 24's k = 3 run. **Checked.**
- Without substructure the default change therefore costs no swap and removes 4 chance flags.

### The PCA's list on the swaps (from the `.md` summaries)

| Row | Main eval: listed / samples | Substructure 150: listed / samples | Substructure 150: missed by the swap checks, of those listed |
|---|---|---|---|
| Swap between groups (linked) | 7 / 7 | 7 / 7 | 0 of 0 |
| Swap between groups (unlinked) | 13 / 13 | 13 / 13 | 6 of 6 |
| Swap within group (control, linked) | 0 / 9 (2 not in the PCA) | 0 / 9 (2 not in the PCA) | 0 of 5 |
| Swap within group (control, unlinked) | 0 / 11 | 0 / 11 | 0 of 11 |
| Clean samples (background) | 0 / 750 compared (40 not in the PCA) | 0 / 750 compared (40 not in the PCA) | - |

- **At strong substructure the relative rule misses 6 of 13 unlinked swapped samples (0.54),
  as in ticket 25; the PCA lists all 6 between groups.** **Checked** (the table).
- **The list gave no false listings:** 0 of 750 clean samples, also with group3 split in two,
  and 0 of the within-group controls. **Checked.**
- The samples "not in the PCA" are left out of it (one sample per individual, none above T6).
  Each clean dataset has 79 samples of 75 individuals (sample sheets of the main eval's clean
  seeds 1 to 3), so 4 replicates per dataset: 40 over 10 datasets. **Checked** (counts; not
  matched sample by sample).
- Clean data at split 150: 33 of 790 samples flagged (17 findings, 24 needs review); the 24
  extreme kinship pattern flags equal ticket 25's k = 3 run. **Checked.**

### What this shows, and what it cannot

- In this simulation, the relative rule's misses at strong substructure are covered by the
  PCA's list, with no clean sample listed. The claim of ticket 26 holds here.
- **The list is not a flag** and is not in the catch rates: a reader must look at it. A swapped
  sample caught only by the PCA appears in section 6 of the report, not in the flag table.
- **The simulation's groups are far apart on PC1-PC2.** With groups closer together, or a
  swap between two groups that are close, the list would catch fewer swaps and list more
  clean samples. Not measured. **ASSUMPTION.**
- The group spread line in section 7 (ticket 26): in the test design, a substructured group's
  centre and count below T11 separate it clearly from an undivided group, while its scaled MAD
  is wider by only 1.18 to 3.51 times (`group_spread_seeds.md`).
- The sensitivity analysis was not re-run (DECISION, director, 2026-11-25: it waits); it keeps
  the PCA off.

### Director's decisions (2026-11-25)

- The main eval is approved as the published baseline.
- The substructure run is approved as a measurement of this simulation design, not as a
  general claim.
- The PCA's list stays descriptive; making it a flag would be a change of method that needs
  its own grilling and an eval with closer groups.
- Later (not now): section 7 could point to the PCA list in section 6 when a group's centre is
  low, so a swap caught only by the PCA is not overlooked.
