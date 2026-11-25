"""Ticket 23: the PCA on unrelated individuals, next to the PCA with relatives kept
(DECISION, director, 2026-11-24, grilling Q6, Q7, Q12 to Q15; and three choices of 2026-11-24
for this ticket: not-assessed pairs do not link, the between-groups distance uses PC scores
scaled by sqrt(eigenvalue), and the unrelated PCs' signs are aligned for display).

The unrelated set: no pair with KING-robust >= the T9 second-degree bound (0.0884) inside it;
from each related cluster the sample with the lowest missingness is kept (ties: first in the
VCF) and the others are projected (glossary: Projected sample). Seams: `unrelated_set` (a
pure function) and run_qc (result.pca.unrelated and the report).
"""

import json

import numpy as np
import pytest
from conftest import QC_TEST_CONFIG, write_dataset
from test_pair_checks import child, counts, founders

from sciagent.config import load_config
from sciagent.pairchecks import PairRow
from sciagent.qc import run_qc

N_SITES = 1500
SECOND_DEGREE = 0.0884  # T9, default


def unlinked(tmp_path, groups, genotypes):
    """Every site on its own chromosome, so LD pruning keeps them all."""
    chroms = [f"c{i + 1}" for i in range(genotypes.shape[0])]
    return write_dataset(tmp_path, groups, genotypes, chroms=chroms)


def config_with(tmp_path, **settings):
    lines = []
    for line in QC_TEST_CONFIG.read_text(encoding="utf-8").splitlines():
        key = line.split("=")[0].strip()
        lines.append(f"{key} = {settings[key]}" if key in settings else line)
    path = tmp_path / "unrelated.toml"
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def run(tmp_path, vcf, sheet, config=QC_TEST_CONFIG):
    return run_qc(vcf, sheet, config, tmp_path / "out", pdf=False)


def coordinates(pca, sample):
    return pca.coordinates[pca.samples.index(sample)]


def family_dataset(tmp_path, n_founders=30, n_sibs=8, seed=23):
    """Founders g1..gN (unrelated) and n_sibs full sibs of g1 and g2 (gN+1 ...). One planted
    site is carried only by the sibs, so it is monomorphic in the unrelated set."""
    rng = np.random.default_rng(seed)
    haps, _ = founders(rng, n_founders)
    sibs = [child(rng, haps[:, 0], haps[:, 1]) for _ in range(n_sibs)]
    genotypes = np.column_stack([counts(haps), *[s.sum(axis=1) for s in sibs]])
    genotypes[0, :] = 0
    genotypes[0, n_founders:] = 1  # only the sibs carry ALT here
    family = ["g1", "g2"] + [f"g{n_founders + k}" for k in range(1, n_sibs + 1)]
    vcf, sheet = unlinked(tmp_path, [("g", n_founders + n_sibs)], genotypes)
    return vcf, sheet, family


# --- The unrelated set (pure function) --------------------------------------------------


def pair(a, b, kinship, degree):
    return PairRow(a, b, kinship, degree, None, False, shared_sites=1000)


def test_the_unrelated_set_keeps_one_sample_per_related_cluster():
    from sciagent.pca import unrelated_set

    samples = ["s1", "s2", "s3", "s4", "s5", "s6", "s7"]
    missingness = {"s1": 0.1, "s2": 0.0, "s3": 0.0, "s4": 0.0, "s5": 0.2, "s6": 0.0, "s7": 0.5}
    pairs = [
        pair("s1", "s2", 0.25, "first degree"),
        pair("s2", "s3", 0.10, "second degree"),  # a chain: s1, s2, s3 are one cluster
        pair("s4", "s5", 0.50, "duplicate"),
        pair("s4", "s6", 0.30, "not assessed"),  # below T17: says nothing, does not link
        pair("s1", "s4", 0.05, "third degree"),  # below the second-degree bound
        pair("s6", "s7", SECOND_DEGREE, "second degree"),  # exactly at the bound: links
    ]
    thresholds = load_config(QC_TEST_CONFIG)

    kept, projected = unrelated_set(samples, pairs, missingness, thresholds)

    # {s1, s2, s3}: s2 and s3 tie at 0.0, s2 is first in the VCF; {s4, s5}: s4; {s6, s7}: s6.
    assert kept == ["s2", "s4", "s6"]
    assert set(projected) == {"s1", "s3", "s5", "s7"}
    assert "s2" in projected["s1"]  # the reason names the sample kept for the cluster


def test_pairs_outside_the_samples_are_ignored():
    from sciagent.pca import unrelated_set

    pairs = [pair("s1", "r1", 0.5, "duplicate")]  # r1 is a left-out replicate, not in the PCA
    kept, projected = unrelated_set(
        ["s1", "s2"], pairs, {"s1": 0, "s2": 0}, load_config(QC_TEST_CONFIG)
    )

    assert kept == ["s1", "s2"] and projected == {}


# --- Known answers ----------------------------------------------------------------------


def test_without_relatives_the_two_pcas_agree(tmp_path, plink2):
    # Known answer: 60 unrelated individuals: nothing is projected and the unrelated PCA is the
    # same PCA; after the sign alignment the coordinates are equal, not only up to sign.
    rng = np.random.default_rng(231)
    haps, _ = founders(rng, 60)
    vcf, sheet = unlinked(tmp_path, [("g", 60)], counts(haps))

    result = run(tmp_path, vcf, sheet)

    full, unrelated = result.pca, result.pca.unrelated
    assert unrelated.status == "assessed"
    assert unrelated.projected == []
    assert unrelated.samples == full.samples
    assert np.allclose(unrelated.eigenvalues, full.eigenvalues, rtol=1e-6)
    assert np.allclose(unrelated.coordinates, full.coordinates, atol=1e-6)


def test_a_projected_duplicate_lands_on_its_twin(tmp_path, plink2):
    # Known answer: g41 is an undeclared copy of g1 (KING 0.5). Equal missingness, so g1 (first
    # in the VCF) is kept and g41 is projected. Its projection must land where g1 is.
    rng = np.random.default_rng(232)
    haps, _ = founders(rng, 40)
    genotypes = counts(haps)
    vcf, sheet = unlinked(tmp_path, [("g", 41)], np.column_stack([genotypes, genotypes[:, 0]]))

    result = run(tmp_path, vcf, sheet)

    unrelated = result.pca.unrelated
    assert unrelated.projected == ["g41"]
    assert "g41" not in result.pca.unrelated.samples[: unrelated.n_individuals]
    assert np.allclose(coordinates(unrelated, "g41"), coordinates(unrelated, "g1"), atol=1e-4)


# --- Planted errors ---------------------------------------------------------------------


def family_share(pca, family, pcs=3):
    """Per PC, the share of the squared PC scores carried by the family members in the PCA."""
    in_pca = pca.samples[: pca.n_individuals]
    scores = pca.coordinates[: pca.n_individuals, :pcs] ** 2
    members = [k for k, s in enumerate(in_pca) if s in family]
    return scores[members].sum(axis=0) / scores.sum(axis=0)


def test_a_large_family_dominates_a_pc_only_with_relatives_kept(tmp_path, plink2):
    # Planted error: 8 full sibs of g1 and g2 among 30 founders. With relatives kept the family
    # carries most of a PC; in the unrelated PCA one family member is left and none does. The
    # planted site carried only by the sibs is monomorphic in the unrelated set and must not
    # stop the unrelated PCA.
    vcf, sheet, family = family_dataset(tmp_path)

    result = run(tmp_path, vcf, sheet)

    full, unrelated = result.pca, result.pca.unrelated
    assert full.status == "assessed" and unrelated.status == "assessed"
    assert max(family_share(full, family)) > 0.5
    in_pca = unrelated.samples[: unrelated.n_individuals]
    assert sum(s in family for s in in_pca) == 1
    assert set(unrelated.projected) == set(family) - set(in_pca)
    assert max(family_share(unrelated, family)) < 0.3


def test_a_sample_from_another_group_is_listed_between_groups(tmp_path, plink2):
    # Planted error: b1 is labelled group b but its DNA is drawn from group a's frequencies.
    # It is listed (descriptive, not a flag): nearer group a's centre than group b's.
    rng = np.random.default_rng(233)
    p_a = rng.uniform(0.1, 0.9, N_SITES)
    p_b = np.clip(p_a + rng.normal(0, 0.25, N_SITES), 0.05, 0.95)
    a = rng.binomial(2, p_a[:, None], (N_SITES, 20))
    b = rng.binomial(2, p_b[:, None], (N_SITES, 20))
    b[:, 0] = rng.binomial(2, p_a)
    vcf, sheet = unlinked(tmp_path, [("a", 20), ("b", 20)], np.column_stack([a, b]))

    result = run(tmp_path, vcf, sheet)

    listed = result.pca.unrelated.between_groups
    assert [(x.sample, x.own_group, x.nearer_group) for x in listed] == [("b1", "b", "a")]
    assert listed[0].distance_nearer < listed[0].distance_own
    assert not any("between groups" in f.check for f in result.sample_checks.flags)


def test_too_few_unrelated_individuals_leave_only_the_unrelated_pca_not_assessed(tmp_path, plink2):
    # 9 founders and 4 sibs of g1 and g2: 13 individuals in the current PCA, but only 8 in the
    # unrelated set, below T15 = 10.
    vcf, sheet, _ = family_dataset(tmp_path, n_founders=9, n_sibs=4)

    result = run(tmp_path, vcf, sheet, config_with(tmp_path, pca_min_individuals=10))

    assert result.pca.status == "assessed"
    assert result.pca.unrelated.status.startswith("not assessed")
    assert "T15" in result.pca.unrelated.status
    assert all(f.is_file() for f in result.pca.figures)
    section = result.report_path.read_text(encoding="utf-8").split("## 6.")[1].split("## 7.")[0]
    assert "Unrelated individuals: not assessed" in section
    # Review finding: no projection ran, so nothing may be presented as projected.
    assert result.pca.unrelated.projected == []
    assert "open markers" not in section.split("Unrelated individuals: not assessed")[0]
    record = json.loads(result.provenance_path.read_text(encoding="utf-8"))
    assert record["pca"]["unrelated"]["projected"] == []


# --- Report, figures, provenance --------------------------------------------------------


def test_the_report_shows_both_pcas_side_by_side(tmp_path, plink2):
    vcf, sheet, family = family_dataset(tmp_path)

    result = run(tmp_path, vcf, sheet)

    text = result.report_path.read_text(encoding="utf-8")
    section = text.split("## 6. Population structure (PCA)")[1].split("## 7.")[0]
    # Eigenvalues and shares of both PCAs in one table; PC1-PC4 of both per sample.
    assert (
        "| PC | Eigenvalue (all) | Share (all) | Eigenvalue (unrelated) | Share (unrelated) |"
        in section
    )
    header = next(
        line for line in section.splitlines() if line.startswith("| Sample | Sampling group")
    )
    assert (
        "PC1 (all)" in header and "PC1 (unrelated)" in header and header.endswith("| Projected |")
    )
    projected = result.pca.unrelated.projected
    rows = [line for line in section.splitlines() if line.startswith(f"| `{projected[0]}` |")]
    assert rows and rows[0].endswith("| yes |")
    assert "Samples between groups" in section
    assert "DISPLAY CHOICE" in text and "sign" in text  # the sign alignment is stated
    # Two panels side by side: the figures are wide.
    import matplotlib.image

    for figure in result.pca.figures:
        height, width = matplotlib.image.imread(figure).shape[:2]
        assert width > 1.6 * height, figure.name
    record = json.loads(result.provenance_path.read_text(encoding="utf-8"))
    commands = record["pca"]["unrelated"]["commands"]
    assert any("--score" in c for c in commands) and any("allele-wts" in c for c in commands)
    assert record["pca"]["unrelated"]["projected"] == projected


def test_the_unrelated_pca_is_off_with_the_pca(tmp_path, plink2):
    vcf, sheet, _ = family_dataset(tmp_path, n_founders=12, n_sibs=2)

    result = run_qc(vcf, sheet, QC_TEST_CONFIG, tmp_path / "out", pca=False, pdf=False)

    assert result.pca is None
    record = json.loads(result.provenance_path.read_text(encoding="utf-8"))
    assert record["pca"] is None


def test_a_failure_in_the_unrelated_pca_leaves_the_first_pca(tmp_path, plink2, monkeypatch):
    # Planted error (review finding): any failure after PLINK 2 in the unrelated PCA makes only
    # that PCA "not assessed"; the PCA with relatives kept is still shown.
    import sciagent.pca

    def broken(*args, **kwargs):
        raise RuntimeError("planted")

    monkeypatch.setattr(sciagent.pca, "between_groups", broken)
    vcf, sheet, _ = family_dataset(tmp_path, n_founders=12, n_sibs=2)

    result = run(tmp_path, vcf, sheet)

    assert result.pca.status == "assessed"
    assert result.pca.unrelated.status.startswith("not assessed")
    assert "planted" in result.pca.unrelated.status


def test_a_failing_unrelated_panel_leaves_the_first_pca(tmp_path, plink2, monkeypatch):
    # Planted error (bug review): drawing the unrelated panel fails. Only the unrelated PCA is
    # not assessed; the first PCA and its figures are still shown.
    import sciagent.figures

    real = sciagent.figures._pca_panel

    def broken(ax, pca, *args, **kwargs):
        if pca.projected:  # only the unrelated PCA has projected relatives here
            raise RuntimeError("planted panel failure")
        return real(ax, pca, *args, **kwargs)

    monkeypatch.setattr(sciagent.figures, "_pca_panel", broken)
    vcf, sheet, _ = family_dataset(tmp_path, n_founders=12, n_sibs=2)

    result = run(tmp_path, vcf, sheet)

    assert result.pca.status == "assessed"
    assert result.pca.unrelated.status.startswith("not assessed")
    assert "planted panel failure" in result.pca.unrelated.status
    assert result.pca.figures and all(f.is_file() for f in result.pca.figures)


def test_a_failed_pca_step_records_no_unrelated_pca(tmp_path, plink2, monkeypatch):
    # Planted error (bug review): the figure step fails as a whole, so the PCA is not assessed;
    # the provenance must not keep an assessed unrelated PCA next to it.
    import sciagent.qc

    def broken(*args, **kwargs):
        raise ValueError("planted figure failure")

    monkeypatch.setattr(sciagent.qc, "pca_figure", broken)
    vcf, sheet, _ = family_dataset(tmp_path, n_founders=12, n_sibs=2)

    result = run(tmp_path, vcf, sheet)

    assert result.pca.status.startswith("not assessed")
    record = json.loads(result.provenance_path.read_text(encoding="utf-8"))
    assert record["pca"].get("unrelated") is None


def test_the_provenance_names_the_sample_kept_for_each_cluster(tmp_path, plink2):
    vcf, sheet, family = family_dataset(tmp_path, n_founders=12, n_sibs=2)

    result = run(tmp_path, vcf, sheet)

    record = json.loads(result.provenance_path.read_text(encoding="utf-8"))
    kept_for = record["pca"]["unrelated"]["projected_why"]
    assert kept_for == result.pca.unrelated.projected_why and set(kept_for) <= set(family)


# --- After the scientific review (DECISION, director, 2026-11-24) ------------------------


def test_related_clusters_come_from_the_projected_relatives():
    from sciagent.pca import related_clusters

    clusters = related_clusters({"s1": "s2", "s3": "s2", "s5": "s4"})

    assert clusters == {"s2": ["s2", "s1", "s3"], "s4": ["s4", "s5"]}


def test_the_largest_cluster_share_of_a_pc_is_a_known_answer():
    # Known answer: PC1 scores 3, 4, 0, 0 -> the cluster {a, b} carries (9 + 16) / 25 = 100 %
    # of PC1's sum of squares; PC2 scores 1, 1, 1, 1 -> 2 / 4 = 50 %, its even share.
    from sciagent.pca import PcaResult, largest_cluster_share

    pca = PcaResult(status="assessed", n_individuals=4, samples=["a", "b", "c", "d"])
    pca.coordinates = np.array([[3.0, 1.0], [4.0, 1.0], [0.0, 1.0], [0.0, 1.0]])

    rows = largest_cluster_share(pca, {"a": ["a", "b"]})

    assert [(r.pc, r.cluster, r.size) for r in rows] == [(1, "a", 2), (2, "a", 2)]
    assert np.allclose([r.share for r in rows], [1.0, 0.5])
    assert np.allclose([r.even_share for r in rows], [0.5, 0.5])


def test_the_report_names_the_family_behind_a_pc_and_the_limits_of_the_method(tmp_path, plink2):
    # Planted error: the family of g1 (g1, g2 and 8 sibs) drives a PC with relatives kept; the
    # report shows that cluster's share per PC. The report also states the projection's
    # shrinkage, that third-degree pairs stay in the unrelated set, and which missingness
    # chooses the sample kept per cluster.
    vcf, sheet, family = family_dataset(tmp_path)

    result = run(tmp_path, vcf, sheet)

    section = result.report_path.read_text(encoding="utf-8").split("## 6.")[1].split("## 7.")[0]
    lines = section.splitlines()
    head = next(k for k, x in enumerate(lines) if x.startswith("| PC (all) | Related cluster"))
    rows = [x for x in lines[head + 2 : head + 6] if x.startswith("| PC")]
    assert len(rows) == 4
    shares = [float(r.split("|")[4].strip().rstrip("%")) for r in rows]
    assert max(shares) > 50
    assert all("`g1`" in r for r in rows)  # g1 is kept for the family (first in the VCF)
    assert "| 10 |" in rows[0]  # the family's size
    assert "towards the origin" in section  # projection shrinkage
    assert "third-degree" in section  # pairs below the bound stay in the set
    assert "lowest missingness (T6" in section


@pytest.mark.xfail(strict=True, reason="ticket 26 review: not built yet")
def test_only_samples_with_a_group_centre_count_as_compared():
    # Planted error (bug review): a sample without a group, or whose group has no unrelated
    # sample (only projected relatives), is not compared by the between-groups list, so it
    # must not count as 'compared' (it would read as 'not listed').
    from sciagent.pca import PcaResult, between_groups_compared

    result = PcaResult(
        status="assessed",
        n_individuals=3,
        samples=["a1", "b1", "n1", "a2", "c1"],  # a2 and c1 are projected relatives
        eigenvalues=[2.0, 1.0],
        coordinates=np.array([[1.0, 0], [-1, 0], [0, 1], [0.9, 0], [0, -1]]),
    )
    groups = {"a1": "A", "a2": "A", "b1": "B", "n1": "", "c1": "C"}

    assert between_groups_compared(result, groups) == ["a1", "b1", "a2"]
