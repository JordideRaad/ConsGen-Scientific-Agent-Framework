"""Ticket 17: PCA (spec: Slice 1 extension, PCA; DECISION, director, 2026-11-23).

Descriptive only. PLINK 2 `--pca` (standard computation) on the retained sites after LD
pruning (T14), on the samples in the site statistics (one per individual). Allele
frequencies come from those samples (`--freq`, `--read-freq`). Below 50 individuals the LD
pruning uses `--bad-ld` and the report warns (Q19); below T15 individuals, or below T13
sites after pruning, the PCA is not assessed. Seam: run_qc (result.pca and the report).
"""

import json

import numpy as np
import pytest
from conftest import DEFAULT_QC_CONFIG, QC_TEST_CONFIG, hwe_genotypes, write_dataset

from sciagent.config import load_config
from sciagent.errors import QcInputError
from sciagent.qc import run_qc


def unlinked_dataset(tmp_path, n_individuals, n_sites=300, seed=17):
    """HWE genotypes, no missing calls, every site on its own chromosome: LD pruning (which
    works within a chromosome) keeps every site, so the PCA sees all retained sites."""
    rng = np.random.default_rng(seed)
    genotypes = hwe_genotypes(rng, n_individuals, n_sites, 0.2, 0.8)
    chroms = [f"c{i + 1}" for i in range(n_sites)]
    return write_dataset(tmp_path, [("g", n_individuals)], genotypes, chroms=chroms)


def missing_at_every_pca_site(tmp_path):
    """20 individuals, 60 unlinked sites. Sites 1-30 are monomorphic (removed by the MAF
    filter, T4) and g1 is called there; sites 31-60 are polymorphic and g1 is missing there.
    g1's missingness is 0.5 (not above T6), so it is in the site statistics and the PCA, but
    missing at every site the PCA uses."""
    rng = np.random.default_rng(174)
    genotypes = np.vstack([np.zeros((30, 20), dtype=int), hwe_genotypes(rng, 20, 30, 0.3, 0.7)])
    genotypes[30:, 0] = -1
    chroms = [f"c{i + 1}" for i in range(60)]
    return write_dataset(tmp_path, [("g", 20)], genotypes, chroms=chroms)


def config_with(tmp_path, **settings):
    """The test config with the given thresholds changed."""
    lines = []
    for line in QC_TEST_CONFIG.read_text(encoding="utf-8").splitlines():
        key = line.split("=")[0].strip()
        lines.append(f"{key} = {settings[key]}" if key in settings else line)
    path = tmp_path / "pca.toml"
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


# --- T14 and T15 in the config ----------------------------------------------------------


@pytest.mark.parametrize(
    ("key", "value"),
    [
        ("pca_ld_window", 1),
        ("pca_ld_step", 0),
        ("pca_ld_max_r2", 1.5),
        ("pca_min_individuals", 3),  # PC1 to PC3 are drawn: at least 4 individuals
    ],
)
def test_an_impossible_pca_setting_is_refused(tmp_path, key, value):
    with pytest.raises(QcInputError, match=key):
        load_config(config_with(tmp_path, **{key: value}))


def test_the_default_pca_settings_are_the_decided_values():
    thresholds = load_config(DEFAULT_QC_CONFIG)
    assert (thresholds["pca_ld_window"], thresholds["pca_ld_step"]) == (50, 5)
    assert thresholds["pca_ld_max_r2"] == 0.2
    assert thresholds["pca_min_individuals"] == 10


# --- Known answer: PLINK 2 against an independent numpy computation ---------------------


def test_the_pca_matches_an_independent_computation(tmp_path, plink2):
    # Known answer: the variance-standardized relationship matrix computed with numpy,
    # GRM = X X^T / M with X[i, j] = (g_ij - 2 p_j) / sqrt(2 p_j (1 - p_j)), p_j from the PCA
    # samples. PLINK 2's eigenvalues, PC1 (up to sign) and variance shares must match it.
    vcf, sheet = unlinked_dataset(tmp_path, 60)

    result = run_qc(vcf, sheet, QC_TEST_CONFIG, tmp_path / "out")

    pca = result.pca
    assert pca.status == "assessed" and pca.warning is None  # 60 individuals: no warning
    assert pca.n_sites_pruned == result.variant_qc.n_retained  # unlinked: nothing pruned
    header = next(x for x in vcf.read_text(encoding="utf-8").splitlines() if x.startswith("#CHROM"))
    vcf_samples = header.split("\t")[9:]  # retained_genotypes is in VCF sample order
    columns = [vcf_samples.index(s) for s in pca.samples]
    g = result.variant_qc.retained_genotypes.astype(float)[:, columns]
    p = g.mean(axis=1) / 2
    x = ((g - 2 * p[:, None]) / np.sqrt(2 * p * (1 - p))[:, None]).T
    grm = x @ x.T / x.shape[1]
    values, vectors = np.linalg.eigh(grm)
    values, vectors = values[::-1], vectors[:, ::-1]

    k = len(pca.eigenvalues)
    assert k == 10
    assert np.allclose(pca.eigenvalues, values[:k], rtol=1e-3)
    assert np.allclose(pca.variance_share, values[:k] / np.trace(grm), rtol=1e-3)
    assert abs(np.corrcoef(pca.coordinates[:, 0], vectors[:, 0])[0, 1]) > 0.999


# --- Small samples (Q19) and not assessed -----------------------------------------------


def test_fewer_than_50_individuals_run_with_a_warning(tmp_path, plink2):
    vcf, sheet = unlinked_dataset(tmp_path, 20)

    result = run_qc(vcf, sheet, QC_TEST_CONFIG, tmp_path / "out")

    assert result.pca.status == "assessed"
    assert "20 individuals" in result.pca.warning and "fewer than 50" in result.pca.warning
    section = result.report_path.read_text(encoding="utf-8").split("## 6.")[1].split("## 7.")[0]
    assert "**Warning:" in section and "20 individuals" in section


def test_fewer_than_t15_individuals_are_not_assessed(tmp_path, plink2):
    vcf, sheet = unlinked_dataset(tmp_path, 8)

    result = run_qc(vcf, sheet, QC_TEST_CONFIG, tmp_path / "out")

    assert result.pca.status == "not assessed: 8 individuals, minimum 10 (T15)"
    assert result.pca.figures == []
    section = result.report_path.read_text(encoding="utf-8").split("## 6.")[1].split("## 7.")[0]
    assert "Not assessed: 8 individuals, minimum 10 (T15)." in section


def test_too_few_sites_after_pruning_are_not_assessed(tmp_path, plink2):
    # Planted error: 30 sites on one chromosome, but only 5 distinct genotype patterns, each
    # repeated 6 times (r^2 = 1 within a repeat). The checks (T13 = 25) run on 30 sites; LD
    # pruning keeps about 5, below T13, so the PCA is not assessed.
    rng = np.random.default_rng(171)
    patterns = hwe_genotypes(rng, 20, 5, 0.3, 0.7)
    genotypes = np.repeat(patterns, 6, axis=0)
    vcf, sheet = write_dataset(tmp_path, [("g", 20)], genotypes)

    result = run_qc(vcf, sheet, config_with(tmp_path, min_retained_sites=25), tmp_path / "out")

    assert result.pair_checks.status == "assessed"
    assert result.pca.status.startswith("not assessed: too few sites to assess after LD pruning (")
    assert "minimum 25" in result.pca.status
    assert result.pca.warning is None  # a not-assessed PCA carries no small-sample warning
    section = result.report_path.read_text(encoding="utf-8").split("## 6.")[1].split("## 7.")[0]
    assert "Not assessed: too few sites to assess after LD pruning (" in section


def test_a_replicate_is_left_out_and_listed(tmp_path, plink2):
    vcf, sheet = unlinked_dataset(tmp_path, 20)
    text = sheet.read_text(encoding="utf-8").replace("g2,g2,g,", "g2,g1,g,")  # g2: g1 again
    sheet.write_text(text, encoding="utf-8")

    result = run_qc(vcf, sheet, QC_TEST_CONFIG, tmp_path / "out")

    assert len(result.pca.samples) == 19
    (left_out,) = set(result.pca.left_out)
    assert left_out in {"g1", "g2"}
    section = result.report_path.read_text(encoding="utf-8").split("## 6.")[1].split("## 7.")[0]
    assert f"`{left_out}`" in section


# --- Report, figures, provenance, and the eval switch -----------------------------------


def test_the_report_figures_and_provenance_show_the_pca(tmp_path, plink2):
    vcf, sheet = unlinked_dataset(tmp_path, 60)

    result = run_qc(vcf, sheet, QC_TEST_CONFIG, tmp_path / "out")

    text = result.report_path.read_text(encoding="utf-8")
    section = text.split("## 6. Population structure (PCA)")[1].split("## 7.")[0]
    # Since ticket 23 both PCAs are shown side by side (60 unrelated: nothing projected).
    assert "| PC | Eigenvalue (all) | Share (all) |" in section
    assert "| Sample | Sampling group | PC1 (all) | PC2 (all) | PC3 (all) | PC4 (all) |" in section
    assert "## 10. Needs director approval" in text
    assert [f.name.split("_pca_")[1] for f in result.pca.figures] == ["1_2.png", "1_3.png"]
    assert all(f.is_file() for f in result.pca.figures)
    record = json.loads(result.provenance_path.read_text(encoding="utf-8"))
    roles = {o["role"] for o in record["outputs"]}
    assert {"figure_pca_1_2", "figure_pca_1_3"} <= roles
    assert any("--pca" in c for c in record["pca"]["commands"])


def test_the_pca_can_be_switched_off(tmp_path, plink2):
    vcf, sheet = unlinked_dataset(tmp_path, 20)

    result = run_qc(vcf, sheet, QC_TEST_CONFIG, tmp_path / "out", pca=False)

    assert result.pca is None
    assert not list((tmp_path / "out").glob("*_pca_*"))
    section = result.report_path.read_text(encoding="utf-8").split("## 6.")[1].split("## 7.")[0]
    assert "Not run: switched off for this run (eval or sensitivity analysis)." in section


@pytest.mark.slow
def test_the_eval_runs_without_the_pca(tmp_path, plink2):
    from test_eval import eval_config

    from sciagent.evaluate import run_eval

    run_eval(eval_config(tmp_path, seeds=(1,)))

    assert not list((tmp_path / "work").rglob("*_pca_*"))


# --- Simulated data: structure and a planted swap ---------------------------------------


def _centroids(pca, group_of, leave_out=()):
    """The mean PC1-PC2 position of each sampling group (leaving out some samples)."""
    points = {}
    for sample, row in zip(pca.samples, pca.coordinates[:, :2], strict=True):
        if sample not in leave_out:
            points.setdefault(group_of[sample], []).append(row)
    return {g: np.mean(rows, axis=0) for g, rows in points.items()}


def _nearest_group(position, centroids):
    return min(centroids, key=lambda g: np.linalg.norm(position - centroids[g]))


def _groups(sheet_path):
    import csv

    with open(sheet_path, encoding="utf-8") as handle:
        return {r["sample_id"]: r["sampling_group"] for r in csv.DictReader(handle)}


@pytest.mark.slow
def test_the_simulated_sampling_groups_form_separate_clusters(tmp_path, plink2):
    # Known answer: 3 simulated groups (Hudson's F_ST about 0.05 to 0.10). On PC1-PC2 every
    # sample is closer to its own group's centre than to any other group's.
    from sciagent.simulate import simulate

    sim = simulate("config/sim_default.toml", 1, tmp_path / "data")

    result = run_qc(sim.vcf, sim.sample_sheet, DEFAULT_QC_CONFIG, tmp_path / "out")

    group_of = _groups(sim.sample_sheet)
    centroids = _centroids(result.pca, group_of)
    for sample, position in zip(result.pca.samples, result.pca.coordinates[:, :2], strict=True):
        assert _nearest_group(position, centroids) == group_of[sample], sample


@pytest.mark.slow
def test_a_sample_swapped_between_groups_sits_with_its_true_group(tmp_path, plink2):
    # Planted error: a swap between groups. The swapped sample's DNA comes from another
    # group; on PC1-PC2 it sits nearest that group's centre, not its label's.
    from sciagent.evaluate import simulate_dataset

    task = {
        "folder": str(tmp_path / "swap"),
        "sim_config": "config/sim_default.toml",
        "planted": {"swap_between_groups": True},
        "seed": 3,
    }
    sim = simulate_dataset(task)
    truth = json.loads(sim.truth.read_text(encoding="utf-8"))
    (swap,) = [e for e in truth["planted_errors"] if e["type"] == "swap between groups"]

    result = run_qc(sim.vcf, sim.sample_sheet, DEFAULT_QC_CONFIG, tmp_path / "out")

    assert result.pca.status == "assessed"
    group_of = _groups(sim.sample_sheet)
    centroids = _centroids(result.pca, group_of, leave_out=swap["samples"])
    a, b = swap["samples"]
    checked = 0
    for sample, dna_from in ((a, b), (b, a)):
        if sample in result.pca.samples:
            position = result.pca.coordinates[result.pca.samples.index(sample), :2]
            assert _nearest_group(position, centroids) == group_of[dna_from], sample
            checked += 1
    assert checked >= 1  # at least one swapped sample is in the PCA


def test_a_pca_that_plink_cannot_compute_does_not_stop_the_qc(tmp_path, plink2):
    # Planted error: g1 is missing at every site the PCA uses (see missing_at_every_pca_site),
    # so PLINK 2's relationship matrix has a NaN and --pca stops. The PCA is then not
    # assessed, with PLINK 2's reason; every other check still runs.
    vcf, sheet = missing_at_every_pca_site(tmp_path)

    result = run_qc(vcf, sheet, QC_TEST_CONFIG, tmp_path / "out")

    assert result.pca.status.startswith("not assessed: PLINK 2 could not compute the PCA")
    assert "NaN" in result.pca.status
    assert result.pair_checks.status == "assessed"
    section = result.report_path.read_text(encoding="utf-8").split("## 6.")[1].split("## 7.")[0]
    assert "Not assessed: PLINK 2 could not compute the PCA" in section


# --- Review findings (ticket 17) --------------------------------------------------------


def test_the_qc_command_writes_the_pca_figures(tmp_path, plink2):
    from sciagent.cli import main

    vcf, sheet = unlinked_dataset(tmp_path, 20)
    out = tmp_path / "out"

    code = main(
        [
            "qc",
            "--vcf",
            str(vcf),
            "--samples",
            str(sheet),
            "--config",
            str(QC_TEST_CONFIG),
            "--out",
            str(out),
        ]
    )

    assert code == 0
    assert len(list(out.glob("*_pca_1_2.png"))) == 1 and len(list(out.glob("*_pca_1_3.png"))) == 1


def test_a_failed_pca_carries_no_small_sample_warning(tmp_path, plink2):
    vcf, sheet = missing_at_every_pca_site(tmp_path)

    result = run_qc(vcf, sheet, QC_TEST_CONFIG, tmp_path / "out")

    assert result.pca.status.startswith("not assessed: PLINK 2 could not compute the PCA")
    assert result.pca.warning is None


@pytest.mark.slow
def test_the_sensitivity_analysis_runs_without_the_pca(tmp_path, plink2):
    from test_sensitivity import sensitivity_config

    from sciagent.sensitivity import run_sensitivity

    run_sensitivity(sensitivity_config(tmp_path, [("min_maf", 0.04)]))

    assert not list((tmp_path / "sens_work").rglob("*_pca_*"))


# --- Bug-review findings (ticket 17) ----------------------------------------------------


def test_the_variance_share_uses_the_matrix_the_pca_decomposes(tmp_path, plink2):
    # Known answer with missing genotypes: the eigenvalues of PLINK 2's --make-rel matrix
    # (whose trace is the denominator of the variance share) must equal the eigenvalues
    # --pca reports, so both come from the same matrix, missing calls handled the same way.
    rng = np.random.default_rng(172)
    genotypes = hwe_genotypes(rng, 30, 200, 0.2, 0.8)
    holes = rng.random(genotypes.shape) < 0.05  # 5% missing calls, spread over samples
    genotypes[holes] = -1
    chroms = [f"c{i + 1}" for i in range(200)]
    vcf, sheet = write_dataset(tmp_path, [("g", 30)], genotypes, chroms=chroms)

    result = run_qc(vcf, sheet, QC_TEST_CONFIG, tmp_path / "out")

    rel = next((tmp_path / "out").glob("*_work/pca_rel.rel"))
    values = np.sort(np.linalg.eigvalsh(np.loadtxt(rel)))[::-1]
    k = len(result.pca.eigenvalues)
    assert np.allclose(result.pca.eigenvalues, values[:k], rtol=1e-3)


def test_no_more_pcs_are_asked_for_than_the_sites_allow(tmp_path, plink2):
    # 12 individuals but only 3 unlinked sites (T13 = 1): at most 2 PCs. The PC1-PC3 figure
    # is then left out rather than drawn from a PC that does not exist.
    rng = np.random.default_rng(173)
    vcf, sheet = write_dataset(
        tmp_path, [("g", 12)], hwe_genotypes(rng, 12, 3, 0.3, 0.7), chroms=["c1", "c2", "c3"]
    )

    result = run_qc(vcf, sheet, QC_TEST_CONFIG, tmp_path / "out")

    assert result.pca.status == "assessed"
    assert len(result.pca.eigenvalues) == 2
    assert [f.name.split("_pca_")[1] for f in result.pca.figures] == ["1_2.png"]


def test_any_failure_in_the_pca_step_leaves_the_rest_of_the_qc(tmp_path, plink2, monkeypatch):
    # Planted error: the figure code fails. The PCA is not assessed with the reason, and the
    # report and provenance of the other checks are still written.
    import sciagent.qc

    def broken(*args, **kwargs):
        raise ValueError("planted figure failure")

    monkeypatch.setattr(sciagent.qc, "pca_figure", broken)
    vcf, sheet = unlinked_dataset(tmp_path, 20)

    result = run_qc(vcf, sheet, QC_TEST_CONFIG, tmp_path / "out")

    assert result.pca.status.startswith("not assessed: the PCA step failed")
    assert "planted figure failure" in result.pca.status
    assert result.report_path.is_file() and result.provenance_path.is_file()
