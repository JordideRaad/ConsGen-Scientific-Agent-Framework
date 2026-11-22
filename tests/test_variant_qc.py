"""Ticket 04: two-stage variant QC, tested through the QC run seam.

Each test builds a small VCF by hand, so the expected surviving sites can be worked out on
paper. Thresholds are the defaults (config/qc_default.toml): T1 depth 5, T3 call rate 0.90,
T4 MAF 0.02, T5 heterozygote excess p < 0.001, T6 lax missingness 0.50, T2 depth 2 x median,
T12 at least 5 individuals per group.
"""

import pytest
from conftest import DEFAULT_CONFIG

from sciagent.qc import run_qc
from sciagent.vcf import read_vcf

HEADER = (
    "##fileformat=VCFv4.2\n"
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">\n'
)


def make_dataset(folder, sites, groups, replicates=None):
    """Write a VCF and a sample sheet.

    sites: list of (ref, alt, genotypes), where genotypes is one "GT:DP" text per sample
        (or a single string used for every sample).
    groups: list of (group name, number of individuals).
    replicates: individual name -> number of extra samples of that individual (each extra
        sample copies the genotypes of the individual's first sample unless the site gives
        per-sample genotypes).
    Returns (vcf path, sheet path, list of sample names).
    """
    replicates = replicates or {}
    samples, rows = [], []
    for group, n in groups:
        for k in range(1, n + 1):
            individual = f"{group}{k}"
            for library in range(1 + replicates.get(individual, 0)):
                sample = f"{individual}_L{library + 1}"
                samples.append(sample)
                rows.append(f"{sample},{individual},{group},unknown,b1")
    lines = [
        HEADER + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples)
    ]
    for i, (ref, alt, genotypes) in enumerate(sites, start=1):
        cells = [genotypes] * len(samples) if isinstance(genotypes, str) else list(genotypes)
        assert len(cells) == len(samples), "one genotype per sample"
        lines.append(f"1\t{i * 100}\t.\t{ref}\t{alt}\t.\tPASS\t.\tGT:DP\t" + "\t".join(cells))
    vcf = folder / "data.vcf"
    vcf.write_text("\n".join(lines) + "\n", encoding="utf-8")
    sheet = folder / "samples.csv"
    sheet.write_text(
        "sample_id,individual_id,sampling_group,sex,batch\n" + "\n".join(rows) + "\n",
        encoding="utf-8",
    )
    return vcf, sheet, samples


def run(folder, vcf, sheet):
    return run_qc(vcf, sheet, DEFAULT_CONFIG, folder / "out")


def removed_by(result):
    """{filter step: number of sites removed} from the variant QC result."""
    return {step.name: step.removed for step in result.variant_qc.steps}


HET, HOM_REF, HOM_ALT = "0/1:10", "0/0:10", "1/1:10"


def mixed(n):
    """Genotypes for n samples with a common allele and no HWE problem: 1/4 0/0, 1/2 0/1,
    1/4 1/1 (rounded), all at depth 10."""
    pattern = [HOM_REF, HET, HET, HOM_ALT]
    return [pattern[i % 4] for i in range(n)]


def test_only_biallelic_snps_are_kept(tmp_path, plink2):
    sites = [
        ("A", "G", mixed(10)),  # biallelic SNP: kept
        ("A", "G,T", mixed(10)),  # two ALT alleles
        ("AT", "A", mixed(10)),  # deletion
        ("A", "AT", mixed(10)),  # insertion
        ("A", ".", "0/0:10"),  # no ALT allele
    ]
    vcf, sheet, _ = make_dataset(tmp_path, sites, [("g", 10)])

    result = run(tmp_path, vcf, sheet)

    assert result.variant_qc.n_input == 5
    assert removed_by(result)["not a biallelic SNP"] == 4
    assert result.variant_qc.n_retained == 1


def test_low_depth_and_missing_depth_genotypes_are_masked(tmp_path, plink2):
    # Sample g1 has DP 4 (< T1 = 5) at site 1 and no DP value at site 2: both count as
    # missing, so its missingness over the 4 sites is 2/4 = 0.5. Sample g2 is unaffected.
    g1 = ["0/1:4", "0/1:.", HET, HET]
    sites = [("A", "G", [g1[i]] + mixed(10)[1:]) for i in range(4)]
    vcf, sheet, samples = make_dataset(tmp_path, sites, [("g", 10)])

    result = run(tmp_path, vcf, sheet)

    assert result.sample_missingness[samples[0]] == pytest.approx(0.5)
    assert result.sample_missingness[samples[1]] == pytest.approx(0.0)


def test_site_call_rate_below_t3_is_removed(tmp_path, plink2):
    # 10 samples. Site 1: 1 missing -> call rate 0.9, kept (not below 0.90).
    # Site 2: 2 missing -> 0.8, removed. Missing genotypes are spread over samples so that
    # no sample is above the lax missingness limit T6.
    site1 = ["./.:0"] + mixed(10)[1:]
    site2 = mixed(10)[:8] + ["./.:0", "./.:0"]
    vcf, sheet, _ = make_dataset(tmp_path, [("A", "G", site1), ("A", "G", site2)], [("g", 10)])

    result = run(tmp_path, vcf, sheet)

    assert removed_by(result)["site call rate"] == 1
    assert result.variant_qc.n_retained == 1


def test_minor_allele_frequency_below_t4_is_removed(tmp_path, plink2):
    # 30 individuals = 60 alleles. One ALT allele: MAF 1/60 = 0.017 < 0.02, removed.
    # Two ALT alleles (two heterozygotes): 2/60 = 0.033, kept.
    one_alt = [HET] + [HOM_REF] * 29
    two_alt = [HET, HET] + [HOM_REF] * 28
    vcf, sheet, _ = make_dataset(tmp_path, [("A", "G", one_alt), ("A", "G", two_alt)], [("g", 30)])

    result = run(tmp_path, vcf, sheet)

    assert removed_by(result)["minor allele frequency"] == 1
    assert result.variant_qc.n_retained == 1


def test_replicates_count_once_in_site_statistics(tmp_path, plink2):
    # 30 individuals; individual g1 has two samples and is the only carrier of the ALT
    # allele. Counted once: MAF 1/60 = 0.017, removed. Counted twice it would be
    # 2/62 = 0.032 and kept, so this shows replicates are counted once (DECISION, Q2).
    genotypes = [HET, HET] + [HOM_REF] * 29  # g1_L1, g1_L2, then g2 ... g30
    vcf, sheet, samples = make_dataset(tmp_path, [("A", "G", genotypes)], [("g", 30)], {"g1": 1})

    result = run(tmp_path, vcf, sheet)

    assert removed_by(result)["minor allele frequency"] == 1
    assert len(result.variant_qc.site_stat_samples) == 30


def test_heterozygote_excess_in_a_group_is_removed_but_deficit_is_kept(tmp_path, plink2):
    # Group "a" (20 individuals). Site 1: everyone heterozygous: strong excess, removed.
    # Site 2: 10 x 0/0 and 10 x 1/1, no heterozygotes: strong deficit, kept (only excess
    # is filtered). Site 3: a normal mix, kept.
    deficit = [HOM_REF] * 10 + [HOM_ALT] * 10
    sites = [("A", "G", [HET] * 20), ("A", "G", deficit), ("A", "G", mixed(20))]
    vcf, sheet, _ = make_dataset(tmp_path, sites, [("a", 20)])

    result = run(tmp_path, vcf, sheet)

    assert removed_by(result)["heterozygote excess"] == 1
    assert result.variant_qc.n_retained == 2
    assert result.variant_qc.hwe_groups == ["a"]


def test_heterozygote_excess_is_not_tested_in_groups_below_t12(tmp_path, plink2):
    # Group "big" has 20 individuals with a normal mix; group "tiny" has 4 individuals,
    # all heterozygous. "tiny" is below T12 = 5 individuals, so it is not tested.
    genotypes = mixed(20) + [HET] * 4
    vcf, sheet, _ = make_dataset(tmp_path, [("A", "G", genotypes)], [("big", 20), ("tiny", 4)])

    result = run(tmp_path, vcf, sheet)

    assert removed_by(result)["heterozygote excess"] == 0
    assert result.variant_qc.hwe_groups == ["big"]


def test_site_with_very_high_mean_depth_is_removed(tmp_path, plink2):
    # Four sites at depth 10 and one at depth 50: the median of the mean site depths is 10,
    # and 50 > 2 x 10, so the deep site is removed (T2).
    deep = [g.replace(":10", ":50") for g in mixed(10)]
    sites = [("A", "G", mixed(10))] * 4 + [("A", "G", deep)]
    vcf, sheet, _ = make_dataset(tmp_path, sites, [("g", 10)])

    result = run(tmp_path, vcf, sheet)

    assert removed_by(result)["maximum mean depth"] == 1
    assert result.variant_qc.n_retained == 4


def test_a_failed_sample_does_not_drive_site_removal(tmp_path, plink2):
    # 5 individuals. Sample g1 is missing at 3 of 4 sites (missingness 0.75 > T6 = 0.50),
    # so it is left out of the site statistics. With g1 included, sites 1-3 would have call
    # rate 4/5 = 0.8 and be removed; without it they have 4/4 and are kept.
    sites = [("A", "G", ["./.:0"] + mixed(5)[1:]) for _ in range(3)] + [("A", "G", mixed(5))]
    vcf, sheet, samples = make_dataset(tmp_path, sites, [("g", 5)])

    result = run(tmp_path, vcf, sheet)

    assert result.variant_qc.left_out_of_site_statistics == {samples[0]: "missingness 0.750 > 0.5"}
    assert removed_by(result)["site call rate"] == 0
    assert result.variant_qc.n_retained == 4


def test_a_site_failing_two_filters_is_counted_under_the_first(tmp_path, plink2):
    # 30 individuals. The site has 4 missing genotypes (call rate 26/30 = 0.87 < 0.90) and
    # a single ALT allele (MAF 1/52 = 0.019 < 0.02): counted under "site call rate" only.
    genotypes = ["./.:0"] * 4 + [HET] + [HOM_REF] * 25
    vcf, sheet, _ = make_dataset(
        tmp_path, [("A", "G", genotypes), ("A", "G", mixed(30))], [("g", 30)]
    )

    result = run(tmp_path, vcf, sheet)

    assert removed_by(result)["site call rate"] == 1
    assert removed_by(result)["minor allele frequency"] == 0


def test_filtered_variant_set_and_report_section(tmp_path, plink2):
    sites = [("A", "G", mixed(10)), ("A", "G,T", mixed(10)), ("C", "T", mixed(10))]
    vcf, sheet, samples = make_dataset(tmp_path, sites, [("g", 10)])

    result = run(tmp_path, vcf, sheet)

    filtered = read_vcf(result.variant_qc.filtered_vcf)
    assert result.variant_qc.filtered_vcf.parent == tmp_path / "out"
    assert filtered.samples == samples  # no sample is ever removed
    assert list(filtered.pos) == [100, 300]
    text = result.report_path.read_text(encoding="utf-8")
    section = text.split("## 4. Variant QC")[1].split("## 5.")[0]
    for step in ["not a biallelic SNP", "site call rate", "minor allele frequency",
                 "heterozygote excess", "maximum mean depth"]:  # fmt: skip
        assert step in section
    assert "not yet implemented" not in section.lower()


# --- Fixes from the ticket 04 reviews ------------------------------------------------------


def test_filtered_vcf_keeps_the_input_id_qual_filter_info_and_contigs(tmp_path, plink2):
    samples = [f"g{k}_L1" for k in range(1, 11)]
    lines = [
        "##fileformat=VCFv4.2",
        "##contig=<ID=chr1,length=1000>",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples),
        "chr1\t100\tlocus7_12\tA\tG\t38.5\tLowQual\tNS=10\tGT:DP\t" + "\t".join(mixed(10)),
    ]
    vcf = tmp_path / "data.vcf"
    vcf.write_text("\n".join(lines) + "\n", encoding="utf-8")
    sheet = tmp_path / "samples.csv"
    sheet.write_text(
        "sample_id,individual_id,sampling_group\n" + "".join(f"{s},{s[:-3]},g\n" for s in samples),
        encoding="utf-8",
    )

    result = run(tmp_path, vcf, sheet)

    text = result.variant_qc.filtered_vcf.read_text(encoding="utf-8")
    assert "##contig=<ID=chr1,length=1000>" in text
    assert "chr1\t100\tlocus7_12\tA\tG\t38.5\tLowQual\tNS=10\tGT:DP\t" in text


def test_depth_baseline_ignores_sites_without_any_depth(tmp_path, plink2):
    # Two sites at depth 10, one at depth 15 and three with no DP at all (they fail the
    # call rate). The baseline is the median over sites that have depth: 10, so the
    # depth-15 site is kept (15 < 2 x 10). Counting the no-DP sites as depth 0 would give
    # a median of (0, 0, 0, 10, 10, 15) = 5 and wrongly remove it (15 > 2 x 5).
    no_depth = ["./.:."] * 10
    deep = [g.replace(":10", ":15") for g in mixed(10)]
    sites = [("A", "G", mixed(10))] * 2 + [("A", "G", deep)] + [("A", "G", no_depth)] * 3
    vcf, sheet, _ = make_dataset(tmp_path, sites, [("g", 10)])

    result = run(tmp_path, vcf, sheet)

    assert removed_by(result)["maximum mean depth"] == 0
    assert removed_by(result)["site call rate"] == 3


def test_duplicated_sheet_row_uses_the_first_row_for_the_group(tmp_path, plink2):
    # Every sample is in group "a" (20 individuals). Duplicated rows put a1_L1 ... a5_L1 in
    # group "b". The first row counts, so "b" does not exist; if the last row counted, "b"
    # would have 5 individuals (= T12) and be tested for heterozygote excess.
    vcf, sheet, _ = make_dataset(tmp_path, [("A", "G", mixed(20))], [("a", 20)])
    with open(sheet, "a", encoding="utf-8") as handle:
        handle.write("".join(f"a{k}_L1,a{k},b,unknown,b1\n" for k in range(1, 6)))

    result = run(tmp_path, vcf, sheet)

    assert result.variant_qc.hwe_groups == ["a"]


def test_provenance_records_the_filtered_variant_set(tmp_path, plink2):
    import hashlib
    import json

    vcf, sheet, _ = make_dataset(tmp_path, [("A", "G", mixed(10))], [("g", 10)])

    result = run(tmp_path, vcf, sheet)

    record = json.loads(result.provenance_path.read_text(encoding="utf-8"))
    outputs = {item["role"]: item for item in record["outputs"]}
    filtered = result.variant_qc.filtered_vcf
    assert outputs["filtered_vcf"]["sha256"] == hashlib.sha256(filtered.read_bytes()).hexdigest()


# --- Director decisions of 2026-11-21: FILTER column and work folder -----------------------


def test_sites_marked_by_the_caller_are_counted_but_not_filtered(tmp_path, plink2):
    vcf, sheet, _ = make_dataset(tmp_path, [("A", "G", mixed(10))] * 3, [("g", 10)])
    lines = vcf.read_text(encoding="utf-8").splitlines()
    lines[-1] = lines[-1].replace("\tPASS\t", "\tLowQual\t")  # the caller flagged site 3
    lines[-2] = lines[-2].replace("\tPASS\t", "\t.\t")  # "." means no filter was applied
    vcf.write_text("\n".join(lines) + "\n", encoding="utf-8")

    result = run(tmp_path, vcf, sheet)

    assert result.variant_qc.not_pass_counts == {"LowQual": 1}
    assert result.variant_qc.n_retained == 3  # not removed for it
    section = result.report_path.read_text(encoding="utf-8").split("## 4. Variant QC")[1]
    assert "LowQual: 1" in section.split("## 5.")[0]


def test_work_folder_keeps_plink_logs_but_not_the_vcf_copy(tmp_path, plink2):
    vcf, sheet, _ = make_dataset(tmp_path, [("A", "G", mixed(10))], [("g", 10)])

    result = run(tmp_path, vcf, sheet)

    work = result.variant_qc.filtered_vcf.parent / (result.report_path.stem + "_work")
    assert any(work.glob("*.log"))
    assert not any(work.glob("*.vcf"))


@pytest.mark.xfail(strict=True, reason="ticket 12: per-site filter not recorded yet")
def test_each_site_records_the_filter_that_removed_it(tmp_path, plink2):
    # Ticket 12 scores planted paralog sites by the filter that removed them.
    sites = [("A", "G", mixed(10)), ("A", "G,T", mixed(10)), ("A", "G", [HET] + [HOM_REF] * 9)]
    vcf, sheet, _ = make_dataset(tmp_path, sites, [("g", 10)])

    result = run(tmp_path, vcf, sheet)

    assert result.variant_qc.removed_by == ["", "not a biallelic SNP", "minor allele frequency"]
