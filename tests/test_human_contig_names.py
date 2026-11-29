"""Ticket 32: contig names that PLINK 2 reads as human chromosomes other than 1 to 22.

Some of these names stop PLINK 2. Others (for example chr24, chrY, chrM) run without a warning,
but PLINK 2 leaves their sites out of some analyses. DECISION (director, 2026-11-29): the QC
stops before PLINK 2 and lists the names; nothing is renamed automatically, because the tool
cannot know whether chr24 is an autosome in the species.
"""

import numpy as np
import pytest
from conftest import QC_TEST_CONFIG, hwe_genotypes, write_dataset

from sciagent.errors import QcInputError
from sciagent.qc import run_qc

N_SITES = 300

# Names that PLINK 2 (v2.0.0-b.1.4) stopped on, left out of an analysis, or gives a special
# meaning (tested directly on 2026-11-29; the table is in the ticket).
REFUSED = [
    "X", "chrX", "x", "CHRX", "0X", "chr0X", "chr23",  # stops: no sex information
    "chr27", "chr39", "chr100", "chr024", "chr001",  # stops: invalid chromosome code
    "Y", "chrY", "y", "0Y", "chr24", "Chr24", "CHR24",  # sites left out without a warning
    "M", "chrM", "0M", "MT", "chrMT", "mt", "chr26",  # sites left out without a warning
    "chr0", "chr00",  # sites left out of the LD pruning, so out of the PCA
    "XY", "chrXY", "chr25", "PAR1", "chrPAR2",  # used, but with a special meaning
]  # fmt: skip

# Names that PLINK 2 uses as ordinary contigs. The digits-only names get the prefix "loc".
ACCEPTED = [
    "chr1", "Chr2", "CHR3", "chr04", "chr22", "24", "0", "024",
    "Z", "chrZ", "W", "chrW", "chr1A", "4A", "24A", "chr25LG1", "chrLGE22", "chrUn",
    "chr1_random", "chrX_random", "chr24_random", "chr_24", "chr24.1", "chrchr24", "X1",
    "0MT", "0XY", "LG24", "SUPER_24", "SUPER_Z", "contig_24", "CM059454.1", "JASCYN000000001",
]  # fmt: skip


def dataset(folder, chroms):
    """20 individuals in HWE at 300 sites on the given contigs; the genotypes never differ."""
    folder.mkdir(parents=True, exist_ok=True)
    genotypes = hwe_genotypes(np.random.default_rng(32), 20, N_SITES, 0.2, 0.8)
    return write_dataset(folder, [("g", 20)], genotypes, chroms=chroms)


def blocks(names):
    """The contig of each site: equal, consecutive blocks of sites in the order of names."""
    return [names[i * len(names) // N_SITES] for i in range(N_SITES)]


def run(folder, chroms, config=QC_TEST_CONFIG):
    vcf, sheet = dataset(folder, chroms)
    return run_qc(vcf, sheet, config, folder / "out", pdf=False)


@pytest.mark.parametrize("name", REFUSED)
def test_a_human_chromosome_name_stops_the_run_before_any_output(tmp_path, name):
    # Planted error: one contig has the name. No plink2 fixture: PLINK 2 is never reached.
    with pytest.raises(QcInputError, match="human chromosomes") as error:
        run(tmp_path, blocks(["contig_1", name, "contig_2"]))

    assert f"'{name}'" in str(error.value)
    assert "contig_1" not in str(error.value)
    assert not (tmp_path / "out").exists()


@pytest.mark.parametrize("name", ["chr24 ", "24 ", "MT x", "contig 1"])
def test_a_name_with_a_space_stops_the_run_before_any_output(tmp_path, name):
    # Planted error (code review): PLINK 2 ends a name at the first space, so it would read
    # "chr24 " as chr24, and "24 " would not get the prefix "loc".
    with pytest.raises(QcInputError, match="contain spaces") as error:
        run(tmp_path, blocks(["contig_1", name, "contig_2"]))

    assert f"'{name}'" in str(error.value)
    assert not (tmp_path / "out").exists()


MIXED = ["chr1", "chr24", "chr26", "chr39", "chrM", "chrZ"]  # 50 sites each


def test_the_message_lists_every_name_and_says_what_to_do(tmp_path):
    with pytest.raises(QcInputError) as error:
        run(tmp_path, blocks(MIXED))

    message = str(error.value)
    assert "'chr24', 'chr26', 'chr39', 'chrM'" in message
    assert "'chr1'" not in message and "'chrZ'" not in message
    assert "rename" in message and "copy of the VCF" in message
    assert "[chromosomes]" in message and "exclude" in message


def test_excluded_contigs_do_not_stop_the_run(tmp_path, plink2):
    # Known answer: the VCF of the test above; 200 of its 300 sites are on the four names that
    # stop the run, so 100 sites (chr1 and chrZ) are left when these are excluded.
    config = tmp_path / "exclude.toml"
    config.write_text(
        QC_TEST_CONFIG.read_text(encoding="utf-8")
        + '\n[chromosomes]\nexclude = ["chr24", "chr26", "chr39", "chrM"]\n',
        encoding="utf-8",
    )

    result = run(tmp_path / "data", blocks(MIXED), config)

    assert result.variant_qc.n_input == 100


def test_names_that_pass_lose_no_sites(tmp_path, plink2):
    # Known answer: the same genotypes on contigs with neutral names. If PLINK 2 left out the
    # sites of one accepted name, missingness, F_HOM, kinship, its shared sites or the number
    # of sites in the PCA would differ.
    neutral = [f"ctg{i}" for i in range(len(ACCEPTED))]
    named = run(tmp_path / "named", blocks(ACCEPTED))
    reference = run(tmp_path / "neutral", blocks(neutral))

    assert named.variant_qc.n_retained == reference.variant_qc.n_retained
    for a, b in zip(named.sample_checks.rows, reference.sample_checks.rows, strict=True):
        assert (a.sample, a.missingness, a.obs_het) == (b.sample, b.missingness, b.obs_het)
        assert a.het_f == pytest.approx(b.het_f, abs=1e-9)
    for a, b in zip(named.pair_checks.pairs, reference.pair_checks.pairs, strict=True):
        assert (a.sample_a, a.sample_b) == (b.sample_a, b.sample_b)
        assert a.kinship == pytest.approx(b.kinship, abs=1e-9)
        assert a.shared_sites == b.shared_sites  # PLINK 2's own count of the sites it used
    assert named.pca.status == reference.pca.status == "assessed"
    assert named.pca.n_sites_before == reference.pca.n_sites_before
    assert named.pca.n_sites_pruned == reference.pca.n_sites_pruned


def test_the_reviewer_tools_stop_on_a_human_chromosome_name(tmp_path, plink2):
    # Planted error: the filtered VCF of a finished report holds chr24 (for example a report
    # made before ticket 32). The tools write their own PLINK 2 files, so they must stop too.
    from sciagent.reviewtools import recompute_sample_stats

    result = run(tmp_path, blocks(["contig_1", "contig_2"]))
    filtered = result.variant_qc.filtered_vcf
    text = filtered.read_text(encoding="utf-8")
    filtered.write_text(text.replace("\ncontig_2\t", "\nchr24\t"), encoding="utf-8")

    with pytest.raises(QcInputError, match="human chromosomes.*'chr24'"):
        recompute_sample_stats(result.report_path, min_dp=5)


def test_check_kinship_stops_on_a_contig_that_the_qc_run_excluded(tmp_path, plink2):
    # `check kinship` recomputes KING on the whole input VCF, without the QC's chromosome
    # selection. It stops with the message rather than leave out chr24's sites silently.
    # Comparing such a report is in the backlog: what to do with the contigs is a method choice.
    from sciagent.published_kinship import compare_published_kinship

    config = tmp_path / "exclude.toml"
    config.write_text(
        QC_TEST_CONFIG.read_text(encoding="utf-8") + '\n[chromosomes]\nexclude = ["chr24"]\n',
        encoding="utf-8",
    )
    result = run(tmp_path / "data", blocks(["chr1", "chr24"]), config)
    ids = [f"g{k}" for k in range(1, 21)]
    matrix = [["-1" if a == b else "0.1" for b in ids] for a in ids]
    published = tmp_path / "published.txt"
    published.write_text("\n".join(ids + ["\t".join(row) for row in matrix]), encoding="utf-8")

    with pytest.raises(QcInputError, match="human chromosomes.*'chr24'"):
        compare_published_kinship(result.report_path, published)
