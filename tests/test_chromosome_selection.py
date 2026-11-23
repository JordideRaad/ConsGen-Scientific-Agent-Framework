"""Ticket 16: chromosome selection (spec: Slice 1 extension; DECISION, director, 2026-11-23).

An optional [chromosomes] table in the QC config, with optional `include` and `exclude`
lists of exact names or wildcard patterns (`*`, `?`), matched case-sensitively against the
VCF CHROM values. Include is applied first, then exclude. An entry that matches no
chromosome is an input error. Applied before variant QC, so T13 and every later count use
the selected sites only; the report states the lists and the sites removed.
"""

import re

import numpy as np
import pytest
from conftest import QC_TEST_CONFIG, hwe_genotypes, write_dataset

from sciagent.config import load_config
from sciagent.errors import QcInputError
from sciagent.qc import run_qc

# A bird-like layout (simulated data): two chromosomes named by GenBank accession, and two
# unplaced scaffolds. 10 + 10 + 5 + 5 = 30 sites.
CHROMS = (
    ["CM059454.1"] * 10 + ["CM059455.1"] * 10 + ["JASCYN000000001"] * 5 + ["JASCYN000000002"] * 5
)


def bird_dataset(tmp_path):
    """20 individuals in HWE at 30 sites on the CHROMS layout; every site passes variant QC."""
    rng = np.random.default_rng(16)
    genotypes = hwe_genotypes(rng, 20, len(CHROMS), 0.3, 0.7)
    return write_dataset(tmp_path, [("g", 20)], genotypes, chroms=CHROMS)


def config_with(tmp_path, table, minimum=1):
    """The test config with a [chromosomes] table (TOML text) and T13 = minimum."""
    text = QC_TEST_CONFIG.read_text(encoding="utf-8")
    text = text.replace("min_retained_sites = 1", f"min_retained_sites = {minimum}")
    path = tmp_path / "selection.toml"
    path.write_text(text + "\n" + table, encoding="utf-8")
    return path


# --- The config table -------------------------------------------------------------------


@pytest.mark.parametrize(
    ("table", "message"),
    [
        ('[chromosomes]\nexclude = "CM059455.1"\n', "list"),  # text instead of a list
        ("[chromosomes]\nexclude = [1, 2]\n", "text"),  # numbers instead of names
        ('[chromosomes]\nexclude = [""]\n', "empty"),
        ('[chromosomes]\nexlcude = ["CM059455.1"]\n', "exlcude"),  # a typo in the key
    ],
)
def test_a_badly_written_selection_is_refused(tmp_path, table, message):
    with pytest.raises(QcInputError, match=message):
        load_config(config_with(tmp_path, table))


# --- Known answers ----------------------------------------------------------------------


def test_an_excluded_name_and_pattern_leave_only_the_other_chromosome(tmp_path, plink2):
    # Known answer: exclude one chromosome by name and the scaffolds by pattern; only the
    # 10 sites of CM059454.1 enter variant QC.
    vcf, sheet = bird_dataset(tmp_path)
    table = '[chromosomes]\nexclude = ["CM059455.1", "JASCYN*"]\n'

    result = run_qc(vcf, sheet, config_with(tmp_path, table), tmp_path / "out")

    assert result.variant_qc.n_input == 10
    assert result.variant_qc.n_retained == 10
    text = result.report_path.read_text(encoding="utf-8")
    assert "30 sites in the input VCF; 10 after chromosome selection" in text
    assert "| `CM059455.1` | exclude, name | 1 | 10 |" in text
    assert "| `JASCYN*` | exclude, pattern | 2 | 10 |" in text


def test_include_first_then_exclude(tmp_path, plink2):
    # Known answer: include the CM chromosomes (20 sites), then exclude one (10 left).
    vcf, sheet = bird_dataset(tmp_path)
    table = '[chromosomes]\ninclude = ["CM*"]\nexclude = ["CM059455.1"]\n'

    result = run_qc(vcf, sheet, config_with(tmp_path, table), tmp_path / "out")

    assert result.variant_qc.n_input == 10
    text = result.report_path.read_text(encoding="utf-8")
    assert "| not in the include list | include | 2 | 10 |" in text
    assert "| `CM059455.1` | exclude, name | 1 | 10 |" in text


def test_without_a_selection_every_chromosome_is_kept(tmp_path, plink2):
    vcf, sheet = bird_dataset(tmp_path)

    result = run_qc(vcf, sheet, QC_TEST_CONFIG, tmp_path / "out")

    assert result.variant_qc.n_input == 30
    text = result.report_path.read_text(encoding="utf-8")
    assert "Chromosome selection: none (every chromosome is kept)." in text


def test_the_minimum_retained_sites_counts_only_selected_sites(tmp_path, plink2):
    # T13 = 15: all 30 sites would be enough, the 10 selected are not.
    vcf, sheet = bird_dataset(tmp_path)
    table = '[chromosomes]\nexclude = ["CM059455.1", "JASCYN*"]\n'

    result = run_qc(vcf, sheet, config_with(tmp_path, table, minimum=15), tmp_path / "out")

    assert result.pair_checks.status == "too few sites to assess (10 retained, minimum 15)"


# --- Planted errors ---------------------------------------------------------------------


@pytest.mark.parametrize(
    "table",
    [
        '[chromosomes]\nexclude = ["CM05945.1"]\n',  # a misspelled accession
        '[chromosomes]\nexclude = ["cm059455.1"]\n',  # wrong case: names are case-sensitive
        '[chromosomes]\ninclude = ["CM*", "chrZ"]\n',  # a name the VCF does not have
    ],
)
def test_an_entry_that_matches_no_chromosome_stops_the_run(tmp_path, table):
    # Planted error: a misspelled exclusion would silently keep the chromosome (for example
    # the Z of a ZW bird). The run stops before any output, naming the entry.
    vcf, sheet = bird_dataset(tmp_path)
    entry = table.split('"')[-2]

    with pytest.raises(QcInputError, match=re.escape(entry)):
        run_qc(vcf, sheet, config_with(tmp_path, table), tmp_path / "out")
    assert not (tmp_path / "out").exists()


def test_a_selection_that_leaves_no_sites_stops_the_run(tmp_path):
    vcf, sheet = bird_dataset(tmp_path)
    table = '[chromosomes]\ninclude = ["JASCYN*"]\nexclude = ["JASCYN00000000?"]\n'

    with pytest.raises(QcInputError, match="no sites"):
        run_qc(vcf, sheet, config_with(tmp_path, table), tmp_path / "out")


# --- Review findings (ticket 16) --------------------------------------------------------


def test_a_square_bracket_is_part_of_a_name_not_a_wildcard(tmp_path, plink2):
    # Only * and ? are wildcards (DECISION, director, 2026-11-23). "chr[1]" is an exact name.
    rng = np.random.default_rng(17)
    chroms = ["chr[1]"] * 10 + ["chr1"] * 10
    vcf, sheet = write_dataset(
        tmp_path, [("g", 20)], hwe_genotypes(rng, 20, 20, 0.3, 0.7), chroms=chroms
    )

    result = run_qc(
        vcf, sheet, config_with(tmp_path, '[chromosomes]\nexclude = ["chr[1]"]\n'), tmp_path / "out"
    )

    assert result.variant_qc.n_input == 10  # only chr1 is left, not the other way round
    text = result.report_path.read_text(encoding="utf-8")
    assert "| `chr[1]` | exclude, name | 1 | 10 |" in text


def test_the_provenance_records_the_selection(tmp_path, plink2):
    import json

    vcf, sheet = bird_dataset(tmp_path)
    table = '[chromosomes]\nexclude = ["CM059455.1", "JASCYN*"]\n'

    result = run_qc(vcf, sheet, config_with(tmp_path, table), tmp_path / "out")

    record = json.loads(result.provenance_path.read_text(encoding="utf-8"))
    selection = record["chromosome_selection"]
    assert selection["include"] == [] and selection["exclude"] == ["CM059455.1", "JASCYN*"]
    assert (selection["n_input"], selection["n_selected"]) == (30, 10)


def test_an_entry_that_removes_nothing_says_why(tmp_path, plink2):
    # JASCYN* matches the scaffolds, but include already removed them: 0 sites, explained.
    vcf, sheet = bird_dataset(tmp_path)
    table = '[chromosomes]\ninclude = ["CM*"]\nexclude = ["JASCYN*"]\n'

    result = run_qc(vcf, sheet, config_with(tmp_path, table), tmp_path / "out")

    text = result.report_path.read_text(encoding="utf-8")
    assert "| `JASCYN*` | exclude, pattern | 0 | 0 |" in text
    assert "`JASCYN*` removed no sites: its chromosomes were already removed" in text


# --- Bug-review findings (ticket 16) ----------------------------------------------------


def _vcf_data(chrom, meta):
    """A minimal VcfData: one sample, the given CHROM per site, the given header lines."""
    from sciagent.vcf import VcfData

    n = len(chrom)
    return VcfData(
        samples=["s1"], chrom=chrom, pos=np.arange(1, n + 1), ref=["A"] * n, alt=["G"] * n,
        genotypes=np.zeros((n, 1, 2), dtype=int), depths=np.full((n, 1), 10),
        ids=["."] * n, qual=["."] * n, filter=["PASS"] * n, info=["."] * n, meta=meta,
    )  # fmt: skip


def test_only_the_contig_lines_of_removed_chromosomes_are_dropped():
    # ID need not come first in a ##contig line; a declared contig without sites stays.
    from sciagent.chromosomes import ChromosomeSelection, select_chromosomes

    meta = [
        "##contig=<length=100,ID=chrA>",
        "##contig=<ID=chrB,length=100>",
        "##contig=<ID=chrUnused,length=50>",
        "##source=test",
    ]
    data = _vcf_data(["chrA", "chrB"], meta)

    selected, _ = select_chromosomes(data, ChromosomeSelection(exclude=["chrA"]))

    assert selected.meta == meta[1:]


def test_a_selection_on_a_vcf_without_sites_says_so():
    from sciagent.chromosomes import ChromosomeSelection, select_chromosomes

    with pytest.raises(QcInputError, match="has no sites"):
        select_chromosomes(_vcf_data([], []), ChromosomeSelection(exclude=["chrZ"]))


def test_a_backtick_in_a_name_does_not_break_the_report(tmp_path, plink2):
    rng = np.random.default_rng(18)
    chroms = ["chr`Z"] * 10 + ["chr1"] * 10
    vcf, sheet = write_dataset(
        tmp_path, [("g", 20)], hwe_genotypes(rng, 20, 20, 0.3, 0.7), chroms=chroms
    )
    config = config_with(tmp_path, '[chromosomes]\nexclude = ["chr`Z"]\n')

    result = run_qc(vcf, sheet, config, tmp_path / "out")

    text = result.report_path.read_text(encoding="utf-8")
    assert "| `` chr`Z `` | exclude, name | 1 | 10 |" in text


# --- Director decisions of 2026-11-23 (review of ticket 16) -----------------------------

DECISION_XFAIL = pytest.mark.xfail(strict=True, reason="ticket 16 decision: not implemented yet")


@DECISION_XFAIL
def test_the_include_row_names_up_to_ten_dropped_chromosomes(tmp_path, plink2):
    # DECISION (director, 2026-11-23): include removals stay one row, followed by the names
    # of up to 10 dropped chromosomes and "and K more".
    rng = np.random.default_rng(19)
    chroms = ["CM059454.1"] * 10 + [f"JASCYN{k:09d}" for k in range(1, 13)]
    vcf, sheet = write_dataset(
        tmp_path, [("g", 20)], hwe_genotypes(rng, 20, len(chroms), 0.3, 0.7), chroms=chroms
    )
    config = config_with(tmp_path, '[chromosomes]\ninclude = ["CM*"]\n')

    result = run_qc(vcf, sheet, config, tmp_path / "out")

    text = result.report_path.read_text(encoding="utf-8")
    assert "| not in the include list | include | 12 | 12 |" in text
    names = ", ".join(f"`JASCYN{k:09d}`" for k in range(1, 11))
    assert f"Not in the include list: {names} and 2 more." in text
