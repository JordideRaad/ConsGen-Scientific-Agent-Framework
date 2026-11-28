"""Ticket 06: pair checks (KING-robust kinship, concordance, the four pair flags), through
the QC run seam. Thresholds are the defaults: T9 bins 0.354 / 0.177 / 0.0884 / 0.0442
(Manichaikul et al. 2010), T10 concordance 0.95, T11 median kinship -0.05.

Relatives are built allele by allele: each child takes one random allele from each parent
at every site (no linkage), so its expected kinship with each parent is 0.25.
"""

import json

import numpy as np
from conftest import ABSOLUTE_RULE_CONFIG, QC_TEST_CONFIG, write_dataset

from sciagent.qc import run_qc

N_SITES = 1500


def founders(rng, n, n_sites=N_SITES, p=None):
    """Haplotypes (sites x n x 2) of unrelated individuals; ALT frequency p per site."""
    p = rng.uniform(0.2, 0.8, size=n_sites) if p is None else p
    return (rng.random((n_sites, n, 2)) < p[:, None, None]).astype(int), p


def child(rng, father, mother):
    """One allele from each parent at every site: haplotypes (sites x 2)."""
    sites = np.arange(len(father))
    from_father = father[sites, rng.integers(0, 2, len(father))]
    from_mother = mother[sites, rng.integers(0, 2, len(mother))]
    return np.column_stack([from_father, from_mother])


def counts(haps):
    """ALT allele counts (sites x individuals) from haplotypes (sites x individuals x 2)."""
    return haps.sum(axis=2)


def set_individual(sheet, sample, individual):
    """Declare `sample` as a library of `individual` in the sample sheet."""
    text = sheet.read_text(encoding="utf-8").replace(
        f"{sample},{sample},", f"{sample},{individual},"
    )
    sheet.write_text(text, encoding="utf-8")


def run(folder, vcf, sheet):
    return run_qc(vcf, sheet, QC_TEST_CONFIG, folder / "out")


def pair(result, a, b):
    return next(p for p in result.pair_checks.pairs if {p.sample_a, p.sample_b} == {a, b})


def flags(result, check):
    return [f for f in result.pair_checks.flags if f.check == check]


def family_dataset(tmp_path, seed=1):
    """Group g: 20 unrelated founders g1..g20 and a child g21 of g1 and g2."""
    rng = np.random.default_rng(seed)
    haps, _ = founders(rng, 20)
    kid = child(rng, haps[:, 0], haps[:, 1])
    genotypes = np.column_stack([counts(haps), kid.sum(axis=1)])
    return write_dataset(tmp_path, [("g", 21)], genotypes)


def test_degree_bins_known_answer(tmp_path, plink2):
    vcf, sheet = family_dataset(tmp_path)

    result = run(tmp_path, vcf, sheet)

    assert pair(result, "g1", "g21").degree == "first degree"  # parent and child
    assert pair(result, "g2", "g21").degree == "first degree"
    assert pair(result, "g1", "g2").degree == "unrelated"  # the two parents
    assert 0.177 <= pair(result, "g1", "g21").kinship <= 0.354


def test_declared_replicates_match(tmp_path, plink2):
    # g22 is a second library of g1: identical genotypes, declared in the sheet.
    rng = np.random.default_rng(2)
    haps, _ = founders(rng, 21)
    genotypes = np.column_stack([counts(haps), counts(haps)[:, 0]])
    vcf, sheet = write_dataset(tmp_path, [("g", 22)], genotypes)
    set_individual(sheet, "g22", "g1")

    result = run(tmp_path, vcf, sheet)

    replicate = pair(result, "g1", "g22")
    assert replicate.degree == "duplicate"
    assert replicate.concordance == 1.0
    assert flags(result, "duplicate") == []  # declared, so not a finding
    assert flags(result, "replicate discordance") == []


def test_undeclared_duplicate_is_a_finding(tmp_path, plink2):
    # g22 has the same genotypes as g1 but its own individual_id: one individual entered twice.
    rng = np.random.default_rng(3)
    haps, _ = founders(rng, 21)
    genotypes = np.column_stack([counts(haps), counts(haps)[:, 0]])
    vcf, sheet = write_dataset(tmp_path, [("g", 22)], genotypes)

    result = run(tmp_path, vcf, sheet)

    found = flags(result, "duplicate")
    assert [(f.sample_a, f.sample_b) for f in found] == [("g1", "g22")]
    assert found[0].kind == "finding"


def test_declared_replicates_that_do_not_match_are_a_finding(tmp_path, plink2):
    # g2 is declared a second library of g1, but its genotypes are another individual's.
    rng = np.random.default_rng(4)
    haps, _ = founders(rng, 21)
    vcf, sheet = write_dataset(tmp_path, [("g", 21)], counts(haps))
    set_individual(sheet, "g2", "g1")

    result = run(tmp_path, vcf, sheet)

    found = flags(result, "replicate discordance")
    assert [(f.sample_a, f.sample_b) for f in found] == [("g1", "g2")]
    assert found[0].kind == "finding"


def test_close_relatives_across_sampling_groups_need_review(tmp_path, plink2):
    # Group a: 20 founders. Group b: 20 founders and a child of a1 and a2 (b21).
    rng = np.random.default_rng(5)
    a, p = founders(rng, 20)
    b, _ = founders(rng, 20, p=p)
    kid = child(rng, a[:, 0], a[:, 1])
    genotypes = np.column_stack([counts(a), counts(b), kid.sum(axis=1)])
    vcf, sheet = write_dataset(tmp_path, [("a", 20), ("b", 21)], genotypes)

    result = run(tmp_path, vcf, sheet)

    found = flags(result, "relatives across sampling groups")
    assert {(f.sample_a, f.sample_b) for f in found} == {("a1", "b21"), ("a2", "b21")}
    assert {f.kind for f in found} == {"needs review"}


def test_close_relatives_within_a_group_are_listed_not_flagged(tmp_path, plink2):
    vcf, sheet = family_dataset(tmp_path)

    result = run(tmp_path, vcf, sheet)

    # First- and second-degree pairs; third-degree pairs within a group are listed too since
    # ticket 20 (Q9), and unrelated founders can fall in that bin by chance.
    close = ("first degree", "second degree")
    listed = {(p.sample_a, p.sample_b) for p in result.pair_checks.listed if p.degree in close}
    assert listed == {("g1", "g21"), ("g2", "g21")}
    assert result.pair_checks.flags == []


def test_a_sample_with_strongly_negative_kinship_to_all_needs_review(tmp_path, plink2):
    # g21 comes from a population with opposite allele frequencies (1 - p at every site), so
    # its KING-robust kinship with every other sample is strongly negative.
    rng = np.random.default_rng(6)
    haps, p = founders(rng, 20)
    stranger, _ = founders(rng, 1, p=1 - p)
    vcf, sheet = write_dataset(
        tmp_path, [("g", 21)], np.column_stack([counts(haps), counts(stranger)])
    )

    # Ticket 26: this tests the absolute rule (T11), no longer the default, so T18 = 0.
    # Under the relative rule (k = 3) g20 (median -0.023) is flagged too: the group's
    # scaled MAD is only 0.008.
    result = run_qc(vcf, sheet, ABSOLUTE_RULE_CONFIG, tmp_path / "out")

    found = flags(result, "extreme kinship pattern")
    assert [f.sample_a for f in found] == ["g21"]
    assert found[0].value < -0.05
    assert found[0].kind == "needs review"


def test_report_section_6_figure_and_provenance(tmp_path, plink2):
    vcf, sheet = family_dataset(tmp_path)

    result = run(tmp_path, vcf, sheet)

    text = result.report_path.read_text(encoding="utf-8")
    section = text.split("## 7. Relatedness")[1].split("## 8.")[0]
    assert "not yet implemented" not in section.lower()
    assert "g1" in section and "g21" in section and "first degree" in section
    figure = result.pair_checks.figure
    assert figure.exists() and f"]({figure.name})" in section
    record = json.loads(result.provenance_path.read_text(encoding="utf-8"))
    assert "figure_kinship" in {item["role"] for item in record["outputs"]}
    assert "relatedness" not in result.checks_not_run


# --- Director decision 2026-11-21: extreme kinship pattern within the sampling group ------


def test_population_structure_alone_does_not_flag_an_extreme_kinship_pattern(tmp_path, plink2):
    # Two clearly differentiated groups of 20 (allele frequencies differ by 0.3 per site).
    # Kinship across groups is negative; measured over all samples, every sample would be
    # flagged. Within each group kinship is near 0, so at most the expected few unrelated
    # samples fall below T11 by chance (about 5% on simulated data, accepted by the
    # director on 2026-11-21 pending the T11 sensitivity analysis).
    rng = np.random.default_rng(7)
    p = rng.uniform(0.2, 0.5, size=N_SITES)
    a, _ = founders(rng, 20, p=p)
    b, _ = founders(rng, 20, p=p + 0.3)
    vcf, sheet = write_dataset(
        tmp_path, [("a", 20), ("b", 20)], np.column_stack([counts(a), counts(b)])
    )

    result = run(tmp_path, vcf, sheet)

    across = [x.kinship for x in result.pair_checks.pairs if x.sample_a[0] != x.sample_b[0]]
    assert np.median(across) < -0.05  # the structure is really there
    assert len(flags(result, "extreme kinship pattern")) <= 0.1 * 40


def test_extreme_kinship_pattern_needs_t12_individuals_in_the_group(tmp_path, plink2):
    # Group "tiny" has 3 individuals (below T12 = 5): its samples are not assessed.
    rng = np.random.default_rng(8)
    haps, _ = founders(rng, 23)
    vcf, sheet = write_dataset(tmp_path, [("big", 20), ("tiny", 3)], counts(haps))

    result = run(tmp_path, vcf, sheet)

    assert "tiny" in result.pair_checks.kinship_pattern_too_small
    assert "tiny1" not in result.pair_checks.median_kinship


# --- Fixes from the ticket 06 reviews: nothing may disappear silently ---------------------


def test_kinship_that_cannot_be_computed_is_not_counted_as_unrelated(tmp_path, plink2):
    # g21 has no called genotype at any site, so PLINK 2 cannot compute its kinship.
    rng = np.random.default_rng(11)
    haps, _ = founders(rng, 21)
    genotypes = counts(haps)
    genotypes[:, 20] = -1
    vcf, sheet = write_dataset(tmp_path, [("g", 21)], genotypes)

    result = run(tmp_path, vcf, sheet)

    assert pair(result, "g1", "g21").degree == "not assessed"
    assert result.pair_checks.degree_counts["not assessed"] == 20


def test_declared_replicates_that_cannot_be_compared_need_review(tmp_path, plink2):
    # g22 is declared a second library of g1 but has no called genotype at any site.
    rng = np.random.default_rng(12)
    haps, _ = founders(rng, 21)
    genotypes = np.column_stack([counts(haps), np.full(N_SITES, -1)])
    vcf, sheet = write_dataset(tmp_path, [("g", 22)], genotypes)
    set_individual(sheet, "g22", "g1")

    result = run(tmp_path, vcf, sheet)

    assert flags(result, "replicate discordance") == []  # no evidence of discordance
    found = flags(result, "replicates not comparable")
    assert [(f.sample_a, f.sample_b, f.kind) for f in found] == [("g1", "g22", "needs review")]


def test_undeclared_duplicate_level_pair_with_low_concordance_needs_review(tmp_path, plink2):
    # g22 copies g1 but with 8% of genotypes changed (as a contaminated or noisy library
    # might look): KING stays at duplicate level, concordance drops below T10 = 0.95.
    rng = np.random.default_rng(13)
    haps, _ = founders(rng, 21)
    genotypes = counts(haps)
    copy = genotypes[:, 0].copy()
    changed = rng.random(N_SITES) < 0.08
    copy[changed] = (copy[changed] + 1) % 3
    vcf, sheet = write_dataset(tmp_path, [("g", 22)], np.column_stack([genotypes, copy]))

    result = run(tmp_path, vcf, sheet)

    assert pair(result, "g1", "g22").degree == "duplicate"
    assert flags(result, "duplicate") == []
    found = flags(result, "duplicate-level pair with low concordance")
    assert [(f.sample_a, f.sample_b, f.kind) for f in found] == [("g1", "g22", "needs review")]


def test_a_duplicate_level_pair_below_t19_is_probably_close_relatives(tmp_path, plink2):
    # B1 (DECISION, director, 2026-11-28, ticket 30): an undeclared pair is a duplicate only
    # if KING is at duplicate level AND concordance >= T19 (0.95 for now, equal to T10).
    # Planted case: g22 copies g1 with 6% of genotypes changed, so KING stays at duplicate
    # level and concordance falls just below T19. It must read as probable close relatives,
    # not as a duplicate, and the report must not tell the director to fix the sample sheet.
    rng = np.random.default_rng(30)
    haps, _ = founders(rng, 21)
    genotypes = counts(haps)
    copy = genotypes[:, 0].copy()
    changed = rng.random(N_SITES) < 0.06
    copy[changed] = (copy[changed] + 1) % 3
    vcf, sheet = write_dataset(tmp_path, [("g", 22)], np.column_stack([genotypes, copy]))

    result = run(tmp_path, vcf, sheet)

    the_pair = pair(result, "g1", "g22")
    assert the_pair.degree == "duplicate"
    assert 0.90 < the_pair.concordance < 0.95  # the planted case is where it should be
    assert flags(result, "duplicate") == []
    (found,) = flags(result, "duplicate-level pair with low concordance")
    assert (found.sample_a, found.sample_b, found.kind) == ("g1", "g22", "needs review")
    assert found.threshold == "concordance < 0.95 (T19)"
    assert "probably close relatives, check against the pedigree" in found.evidence
    assert "contamination" not in found.evidence  # neither sample is more heterozygous
    report = result.report_path.read_text(encoding="utf-8")
    assert "not declared as replicates" not in report
    assert "fix the sample sheet" not in report


def test_close_relatives_of_a_sample_without_a_group_are_listed(tmp_path, plink2):
    vcf, sheet = family_dataset(tmp_path)
    sheet.write_text(
        sheet.read_text(encoding="utf-8").replace("g21,g21,g,", "g21,g21,,"), encoding="utf-8"
    )

    result = run(tmp_path, vcf, sheet)

    # First- and second-degree pairs; third-degree pairs within a group are listed too since
    # ticket 20 (Q9), and unrelated founders can fall in that bin by chance.
    close = ("first degree", "second degree")
    listed = {(p.sample_a, p.sample_b) for p in result.pair_checks.listed if p.degree in close}
    assert listed == {("g1", "g21"), ("g2", "g21")}


def test_a_single_sample_has_no_pairs_and_says_so(tmp_path, plink2):
    rng = np.random.default_rng(14)
    haps, _ = founders(rng, 1)
    vcf, sheet = write_dataset(tmp_path, [("g", 1)], counts(haps))

    result = run(tmp_path, vcf, sheet)

    assert result.pair_checks.status == "fewer than two samples"
    assert result.pair_checks.pairs == []


def test_each_pair_lists_its_own_flags(tmp_path, plink2):
    rng = np.random.default_rng(3)
    haps, _ = founders(rng, 21)
    genotypes = np.column_stack([counts(haps), counts(haps)[:, 0]])
    vcf, sheet = write_dataset(tmp_path, [("g", 22)], genotypes)

    result = run(tmp_path, vcf, sheet)

    assert pair(result, "g1", "g22").flags == ["duplicate"]
    assert pair(result, "g1", "g2").flags == []


# --- Director decisions 2026-11-21: duplicate bin "> 0.354"; check d comparison set ------


def test_a_kinship_exactly_at_the_duplicate_bound_is_not_duplicate(tmp_path, plink2):
    # Manichaikul et al. 2010: duplicate is kinship > 0.354 (strictly). Run once, then set
    # the duplicate bound to exactly the replicate pair's kinship: it must drop to first degree.
    rng = np.random.default_rng(2)
    haps, _ = founders(rng, 21)
    genotypes = np.column_stack([counts(haps), counts(haps)[:, 0]])
    vcf, sheet = write_dataset(tmp_path, [("g", 22)], genotypes)
    set_individual(sheet, "g22", "g1")
    kinship = pair(run(tmp_path, vcf, sheet), "g1", "g22").kinship
    config = tmp_path / "bound.toml"
    text = QC_TEST_CONFIG.read_text(encoding="utf-8")
    config.write_text(
        text.replace("king_duplicate_min = 0.354", f"king_duplicate_min = {kinship}"),
        encoding="utf-8",
    )

    result = run_qc(vcf, sheet, config, tmp_path / "out2")

    assert pair(result, "g1", "g22").degree == "first degree"


def test_failed_samples_do_not_drag_down_other_samples_kinship_medians(tmp_path, plink2):
    # Group g: 10 normal individuals and 12 failed samples (missing at 60% of sites, above
    # T6 = 0.5) from a population with opposite allele frequencies. The failed samples are
    # not used for site statistics, so they are not in the comparison set either: the 10
    # normal samples are compared only with each other, so their medians stay near 0 (at most
    # the chance flag of an unrelated sample, about 5%), far from the strangers' values.
    rng = np.random.default_rng(15)
    normal, p = founders(rng, 10)
    strangers, _ = founders(rng, 12, p=1 - p)
    genotypes = np.column_stack([counts(normal), counts(strangers)])
    genotypes[:, 10:][rng.random((N_SITES, 12)) < 0.6] = -1
    vcf, sheet = write_dataset(tmp_path, [("g", 22)], genotypes)

    result = run(tmp_path, vcf, sheet)

    medians = result.pair_checks.median_kinship
    assert all(medians[f"g{k}"] > -0.1 for k in range(1, 11))  # dragged to about -0.25 before
    assert all(medians[f"g{k}"] < -0.2 for k in range(11, 23))  # the strangers themselves


def test_report_explains_the_kinship_figure_y_axis(tmp_path, plink2):
    # The kinship figure is a one-dimensional dot plot: only the horizontal position means
    # something. The report must say so (director decision, 2026-11-21).
    vcf, sheet = family_dataset(tmp_path)

    result = run(tmp_path, vcf, sheet)

    section = result.report_path.read_text(encoding="utf-8").split("## 7. Relatedness")[1]
    assert "spread vertically" in section.split("## 8.")[0]


def test_section_8_states_the_t19_rule_and_makes_no_sensitivity_claim(tmp_path, plink2):
    # B1 and review finding C7 (ticket 30): section 8 names T19 with its label and basis,
    # and does not claim that T10 or T11 are in the sensitivity analysis
    # (evals/sensitivity.toml varies neither). It names the thresholds as T1 to T19.
    vcf, sheet = family_dataset(tmp_path)

    text = run(tmp_path, vcf, sheet).report_path.read_text(encoding="utf-8")
    section_8 = text.split("## 8. Analytical choices")[1].split("## 9.")[0]

    assert (
        "- PARAMETER (DECISION, director, 2026-11-28, ticket 30): an undeclared pair is a "
        "duplicate only with KING at duplicate level and concordance >= T19 (0.95)"
    ) in section_8
    assert "in the sensitivity analysis" not in section_8
    assert "This version uses T1 to T19" in section_8


def test_contamination_is_offered_only_with_a_heterozygosity_flag(tmp_path, plink2):
    # C3 (DECISION, director, 2026-11-28, ticket 30). Planted contamination: g22 copies g1,
    # but 15% of g1's homozygous genotypes are heterozygous in g22 (a mixture of two birds'
    # DNA adds heterozygous calls). KING stays at duplicate level, concordance falls below
    # T19, and g22 is flagged as more heterozygous than its group, so contamination is
    # offered alongside close relatives.
    rng = np.random.default_rng(31)
    haps, _ = founders(rng, 21)
    genotypes = counts(haps)
    copy = genotypes[:, 0].copy()
    homozygous = np.flatnonzero(copy != 1)
    copy[rng.choice(homozygous, size=int(0.15 * len(homozygous)), replace=False)] = 1
    vcf, sheet = write_dataset(tmp_path, [("g", 22)], np.column_stack([genotypes, copy]))

    result = run(tmp_path, vcf, sheet)

    assert pair(result, "g1", "g22").degree == "duplicate"
    het_flagged = [f.sample for f in result.sample_checks.flags if f.check == "heterozygosity"]
    assert "g22" in het_flagged  # the planted case is where it should be
    (found,) = flags(result, "duplicate-level pair with low concordance")
    assert "probably close relatives, check against the pedigree" in found.evidence
    assert "or contamination: g22 is more heterozygous than its group" in found.evidence


def test_a_config_without_t19_uses_t10_for_undeclared_pairs(tmp_path):
    # Code review (ticket 30): configs written before ticket 30 have no T19. They still load,
    # and T19 takes T10's value, so they behave exactly as before (and `check provenance`
    # can still read the config of an older report).
    from sciagent.config import load_config

    text = QC_TEST_CONFIG.read_text(encoding="utf-8")
    lines = [x for x in text.splitlines() if not x.startswith("duplicate_min_concordance")]
    old = tmp_path / "old.toml"
    old.write_text(
        "\n".join(lines).replace(
            "min_replicate_concordance = 0.95", "min_replicate_concordance = 0.9"
        ),
        encoding="utf-8",
    )

    assert load_config(old)["duplicate_min_concordance"] == 0.9
