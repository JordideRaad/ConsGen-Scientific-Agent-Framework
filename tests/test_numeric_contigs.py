"""Ticket 30: numeric contig names (Stacks de novo catalog loci) in PLINK 2's working files.

PLINK 2 assumes human chromosomes: a CHROM of 23-26 is read as X, Y, XY or MT, and a number
above 26 stops the run ("Invalid chromosome code"). DECISION (director, 2026-11-28, ticket
30): in PLINK 2's working files only, a contig name made only of digits gets the prefix
"loc" (29 -> loc29). The input VCF, the filtered VCF and the report keep the original names.
"""

import numpy as np
import pytest
from conftest import QC_TEST_CONFIG, hwe_genotypes, write_dataset

from sciagent.errors import QcInputError
from sciagent.qc import run_qc

N_SITES = 300  # one site per contig, as in a Stacks de novo VCF with one SNP per locus


def one_site_per_contig(tmp_path, names):
    """20 individuals in HWE at 300 sites, each on its own contig with the given names."""
    tmp_path.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(30)
    genotypes = hwe_genotypes(rng, 20, N_SITES, 0.2, 0.8)
    return write_dataset(tmp_path, [("g", 20)], genotypes, chroms=names)


def run(tmp_path, names):
    vcf, sheet = one_site_per_contig(tmp_path, names)
    return run_qc(vcf, sheet, QC_TEST_CONFIG, tmp_path / "out", pdf=False)


NUMERIC = [str(i + 1) for i in range(N_SITES)]  # includes 23-26 and numbers above 26
TEXT = [f"c{i + 1}" for i in range(N_SITES)]  # names PLINK 2 does not read as human


def test_numeric_locus_names_give_the_same_results_as_text_names(tmp_path, plink2):
    # Planted error: before ticket 30 this run stopped on PLINK 2 ("Invalid chromosome
    # code '27'"), and contigs 23-26 would have been read as human sex chromosomes and MT.
    # Known answer: the same genotypes under text names, which PLINK 2 reads as ordinary
    # contigs, give the same sites, sample statistics and kinships.
    numeric = run(tmp_path / "numeric", NUMERIC)
    text = run(tmp_path / "text", TEXT)

    assert numeric.variant_qc.n_retained == text.variant_qc.n_retained
    for a, b in zip(numeric.sample_checks.rows, text.sample_checks.rows, strict=True):
        assert (a.sample, a.missingness, a.obs_het) == (b.sample, b.missingness, b.obs_het)
        assert a.het_f == pytest.approx(b.het_f, abs=1e-9)
    kin_numeric = {(p.sample_a, p.sample_b): p.kinship for p in numeric.pair_checks.pairs}
    kin_text = {(p.sample_a, p.sample_b): p.kinship for p in text.pair_checks.pairs}
    assert kin_numeric == pytest.approx(kin_text, abs=1e-9)
    assert (numeric.pca is None) == (text.pca is None)


def test_the_report_states_the_prefix_only_when_it_was_used(tmp_path, plink2):
    # Known answer: 300 numeric contig names were prefixed; none of the text names were.
    numeric = run(tmp_path / "numeric", NUMERIC).report_path.read_text(encoding="utf-8")
    text = run(tmp_path / "text", TEXT).report_path.read_text(encoding="utf-8")

    line = (
        "Contig names in PLINK 2's working files (DECISION, director, 2026-11-28, ticket 30): "
        "300 contig names made only of digits were given the prefix `loc` (for example `1` -> "
        "`loc1`), so that PLINK 2 does not read them as human chromosomes. The input VCF, the "
        "filtered VCF and this report keep the original names; PLINK 2's own tables in the "
        "work folder use the prefixed names."
    )
    assert line in numeric
    assert "prefix `loc`" not in text


def test_a_prefixed_name_that_matches_another_contig_stops_the_run(tmp_path, plink2):
    # Planted error: contigs "29" and "loc29" would both be "loc29" in PLINK 2's working
    # files, merging two loci into one contig. The run must stop and name the clash.
    names = TEXT[:-2] + ["29", "loc29"]
    vcf, sheet = one_site_per_contig(tmp_path, names)

    with pytest.raises(QcInputError, match=r"'29'.*'loc29'"):
        run_qc(vcf, sheet, QC_TEST_CONFIG, tmp_path / "out", pdf=False)


def test_check_stats_runs_on_a_report_with_numeric_contigs(tmp_path, plink2):
    # The reviewer tools write their own PLINK 2 working file from the filtered VCF, which
    # keeps the numeric names. Known answer: at the report's own depth mask (T1 = 5) the
    # recomputed values equal the report's.
    from sciagent.reviewtools import recompute_sample_stats

    result = run(tmp_path, NUMERIC)

    stats = {s.sample: s for s in recompute_sample_stats(result.report_path, min_dp=5)}

    for row in result.sample_checks.rows:
        assert stats[row.sample].missingness_new == pytest.approx(row.missingness)
        assert stats[row.sample].obs_het_new == pytest.approx(row.obs_het)
        assert stats[row.sample].f_hom_new == pytest.approx(row.het_f, abs=1e-6)


def test_one_site_per_contig_is_stated_in_the_pca_and_the_limitations(tmp_path, plink2):
    # C6 (approved by the director, 2026-11-28, ticket 30). Known answer: with one retained
    # site per contig (as in a de novo VCF with one SNP per RAD locus), PLINK 2's LD pruning,
    # which works within a contig, can remove nothing; the report says so, and section 9 no
    # longer says that linked SNPs on a contig remain. With all sites on one contig, the
    # old limitation stays.
    one_each = run(tmp_path / "one_each", TEXT).report_path.read_text(encoding="utf-8")
    shared = run(tmp_path / "shared", ["c1"] * N_SITES).report_path.read_text(encoding="utf-8")

    pca = one_each.split("## 6.")[1].split("## 7.")[0]
    assert (
        "LD pruning removed no sites: every contig holds one retained site, and PLINK 2 "
        "prunes only within a contig."
    ) in pca
    limits = one_each.split("## 9. Limitations")[1].split("## 10.")[0]
    assert (
        "- ASSUMPTION (G-Q7): every contig holds one retained site (for example one SNP per "
        "RAD locus), so no two sites are on the same contig. Whether loci are physically "
        "linked is unknown (no chromosome positions); linkage between loci can still bias "
        "heterozygosity and kinship."
    ) in limits
    assert "Linked SNPs remain" not in limits
    assert "Linked SNPs remain" in shared
    assert "every contig holds one retained site" not in shared


def test_plink_sees_prefixed_names_and_the_filtered_vcf_keeps_the_original_ones(tmp_path, plink2):
    # Known answer (ticket 30, small fixes): PLINK 2's HWE table, made from the variant QC
    # working VCF, names the contigs loc1, loc2, ...; the filtered VCF keeps 1, 2, ...
    result = run(tmp_path, NUMERIC)

    (hardy,) = result.report_path.parent.glob("*_work/hwe_*.hardy")
    plink_names = [line.split("\t")[0] for line in hardy.read_text().splitlines()[1:]]
    assert plink_names == [f"loc{name}" for name in NUMERIC]
    vcf_lines = result.variant_qc.filtered_vcf.read_text(encoding="utf-8").splitlines()
    vcf_names = [line.split("\t")[0] for line in vcf_lines if not line.startswith("#")]
    assert vcf_names == NUMERIC


def test_the_reviewer_tools_refuse_a_filtered_vcf_with_a_name_clash(tmp_path, plink2):
    # Planted error (ticket 30, small fixes): the QC run refuses "29" next to "loc29", but the
    # reviewer tools read the filtered VCF on disk. If it holds such a clash (for example
    # after a hand edit), they must stop too rather than merge two contigs in PLINK 2.
    from sciagent.reviewtools import recompute_sample_stats

    names = NUMERIC[:-1] + ["c300"]
    result = run(tmp_path, names)
    filtered = result.variant_qc.filtered_vcf
    text = filtered.read_text(encoding="utf-8")
    filtered.write_text(text.replace("\nc300\t", "\nloc29\t"), encoding="utf-8")

    with pytest.raises(QcInputError, match=r"'29'.*'loc29'"):
        recompute_sample_stats(result.report_path, min_dp=5)
