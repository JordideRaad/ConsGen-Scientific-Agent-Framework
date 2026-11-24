"""Read-only reviewer tools for level-3 scientific review (ticket 21; director, 2026-11-24).

Each tool reads a finished QC report folder: the report (`.md`), its provenance record
(`.provenance.json`), the filtered VCF (the retained sites, with the T1 depth mask applied and
raw DP kept) and the PLINK 2 outputs in `<report>_work/`. None of them changes a file in that
folder; temporary files go to a temporary folder that is removed afterwards.

DECISION (director, 2026-11-24, option A): the AI reviewer, and these tools when it runs them,
are used on simulated and public data only. They print sample IDs, sampling groups and
per-animal statistics, so for the director's own data they are run locally and their output
is read by the director (CLAUDE.md rule 6). A pseudonymised mode is ticket 22.
"""

import json
import math
import tempfile
from dataclasses import dataclass, field
from importlib import metadata
from pathlib import Path

import numpy as np

from sciagent.config import load_config
from sciagent.errors import QcInputError
from sciagent.plink import (
    find_plink2,
    plink2_version,
    plink_number,
    read_plink_table,
    run_plink2,
)
from sciagent.provenance import sha256
from sciagent.samplesheet import first_rows, read_sample_sheet
from sciagent.vcf import VcfData, read_vcf

MISSING = -1


# --- The report folder ------------------------------------------------------------------


@dataclass
class ReportFolder:
    """The files of one QC report, found through its provenance record."""

    report: Path
    record: dict
    inputs: dict[str, Path]
    outputs: dict[str, Path]
    work: Path

    @property
    def thresholds(self) -> dict:
        return self.record["thresholds"]


def open_report(report: Path) -> ReportFolder:
    """Find a report's provenance record and files; stop with a clear message if any is
    missing. `report` is the report's `.md` file."""
    report = Path(report)
    provenance = report.with_name(report.stem + ".provenance.json")
    if not provenance.is_file():
        raise QcInputError(
            f"no provenance record next to {report} (expected {provenance.name}); the reviewer "
            "tools need it to find the report's inputs, outputs and thresholds"
        )
    record = json.loads(provenance.read_text(encoding="utf-8"))
    inputs = {i["role"]: Path(i["path"]) for i in record["inputs"]}
    outputs = {o["role"]: Path(o["path"]) for o in record["outputs"]}
    return ReportFolder(report, record, inputs, outputs, report.with_name(report.stem + "_work"))


def _filtered(folder: ReportFolder) -> VcfData:
    """The report's retained sites (T1-masked genotypes, raw DP)."""
    path = folder.outputs.get("filtered_vcf")
    if path is None or not path.is_file():
        raise QcInputError(f"the filtered VCF of {folder.report.name} is missing ({path})")
    return read_vcf(path)


def _alt_counts(data: VcfData) -> np.ndarray:
    """ALT allele counts per site and sample (sites x samples); -1 where missing."""
    missing = data.genotypes[:, :, 0] == MISSING
    return np.where(missing, MISSING, data.genotypes.sum(axis=2))


def _sample_index(data: VcfData, sample: str) -> int:
    if sample not in data.samples:
        raise QcInputError(f"sample {sample!r} is not in the report's VCF")
    return data.samples.index(sample)


# --- recompute_sample_stats ---------------------------------------------------------------


@dataclass
class SampleStats:
    """One sample at the report's depth mask (T1) and at a stricter one (min_dp).

    missingness: share of retained sites where the genotype is missing.
    obs_het: observed heterozygosity H_O (share of called sites that are heterozygous).
    f_hom: F_HOM against the report's allele frequencies of the sample's sampling group
        (PLINK 2 --het); None when the report did not assess the group.
    """

    sample: str
    group: str
    missingness_report: float
    missingness_new: float
    obs_het_report: float
    obs_het_new: float
    f_hom_report: float | None
    f_hom_new: float | None


def _write_gt_vcf(path: Path, data: VcfData, counts: np.ndarray, ids: list[str]) -> None:
    """A GT-only VCF of the given ALT counts, with PLINK 2 site IDs from the report."""
    code = {MISSING: "./.", 0: "0/0", 1: "0/1", 2: "1/1"}
    with open(path, "w", encoding="utf-8", newline="\n") as out:
        out.write(
            '##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        )
        out.write(
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
            + "\t".join(data.samples)
            + "\n"
        )
        for i in range(len(data.pos)):
            cells = "\t".join(code[int(c)] for c in counts[i])
            out.write(
                f"{data.chrom[i]}\t{data.pos[i]}\t{ids[i]}\t{data.ref[i]}\t{data.alt[i]}\t.\t.\t.\tGT\t{cells}\n"
            )


def _report_frequencies(folder: ReportFolder, data: VcfData) -> list[tuple[Path, Path]]:
    """Per assessed sampling group: (its samples file, its allele-frequency file) from the
    report's work folder (DECISION, director, 2026-11-24, Q2: the report's frequencies)."""
    groups = []
    k = 1
    while (folder.work / f"het_group{k}_freq.afreq").is_file():
        groups.append(
            (folder.work / f"het_group{k}_all.txt", folder.work / f"het_group{k}_freq.afreq")
        )
        k += 1
    return groups


def _site_ids(afreq: Path, data: VcfData) -> list[str]:
    """The report's PLINK 2 site IDs, matched to the filtered VCF by order. PLINK 2 writes
    sites in file order, and the filtered VCF holds the same retained sites in the same order;
    chromosome and alleles are checked site by site, so a mismatch stops the tool."""
    rows = read_plink_table(afreq)
    if len(rows) != len(data.pos):
        raise QcInputError(f"{afreq.name} has {len(rows)} sites, the filtered VCF {len(data.pos)}")
    for i, row in enumerate(rows):
        if (row["CHROM"], row["REF"], row["ALT"]) != (data.chrom[i], data.ref[i], data.alt[i]):
            raise QcInputError(f"{afreq.name} and the filtered VCF disagree at site {i + 1}")
    return [row["ID"] for row in rows]


def _f_hom(folder: ReportFolder, data: VcfData, counts: np.ndarray, temp: Path, tag: str) -> dict:
    """F_HOM per sample with PLINK 2 --het, against each group's report frequencies."""
    values: dict[str, float] = {}
    groups = _report_frequencies(folder, data)
    if not groups:
        return values
    ids = _site_ids(groups[0][1], data)
    vcf = temp / f"{tag}.vcf"
    _write_gt_vcf(vcf, data, counts, ids)
    for k, (samples, afreq) in enumerate(groups, start=1):
        prefix = temp / f"{tag}_het{k}"
        run_plink2(
            ["--vcf", str(vcf), "--allow-extra-chr", "--keep", str(samples),
             "--read-freq", str(afreq), "--het"],
            prefix,
        )  # fmt: skip
        for row in read_plink_table(prefix.with_suffix(".het")):
            values[row["IID"]] = plink_number(row["F"])
    return values


def _missing_and_het(counts: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    called = counts >= 0
    n_called = called.sum(axis=0)
    missingness = 1 - n_called / counts.shape[0]
    with np.errstate(invalid="ignore", divide="ignore"):
        obs_het = np.where(
            n_called > 0, (counts == 1).sum(axis=0) / np.maximum(n_called, 1), np.nan
        )
    return missingness, obs_het


def recompute_sample_stats(report: Path, min_dp: int) -> list[SampleStats]:
    """Sample missingness, H_O and F_HOM on the report's retained sites, at the report's depth
    mask (T1) and at a stricter one (min_dp). If F_HOM falls at a stricter depth, the signal
    came from shallow, undercalled heterozygotes (technical), not from real homozygosity."""
    folder = open_report(report)
    t1 = folder.thresholds["min_genotype_depth"]
    if min_dp < t1:
        raise QcInputError(
            f"min_dp {min_dp} is below the report's T1 ({t1}): the QC already set calls below "
            "T1 to missing, so a lower depth cannot bring them back"
        )
    data = _filtered(folder)
    counts = _alt_counts(data)
    stricter = np.where(data.depths >= min_dp, counts, MISSING)
    miss_t1, het_t1 = _missing_and_het(counts)
    miss_new, het_new = _missing_and_het(stricter)
    rows = first_rows(read_sample_sheet(folder.inputs["sample_sheet"]))
    with tempfile.TemporaryDirectory() as scratch:
        f_t1 = _f_hom(folder, data, counts, Path(scratch), "t1")
        f_new = _f_hom(folder, data, stricter, Path(scratch), f"dp{min_dp}")
    return [
        SampleStats(
            sample=s,
            group=rows[s].sampling_group if s in rows else "",
            missingness_report=float(miss_t1[j]),
            missingness_new=float(miss_new[j]),
            obs_het_report=float(het_t1[j]),
            obs_het_new=float(het_new[j]),
            f_hom_report=f_t1.get(s),
            f_hom_new=f_new.get(s),
        )
        for j, s in enumerate(data.samples)
    ]


# --- pair_overlap -------------------------------------------------------------------------


@dataclass
class PairOverlap:
    """The sites a pair's KING-robust kinship rests on (Manichaikul et al. 2010, Eq. 11).

    shared_sites: retained sites where both samples are called.
    het_a, het_b: heterozygous calls of each sample at those sites (N_Aa).
    double_het: sites where both are heterozygous (N_Aa,Aa).
    opposite_hom: sites where they are opposite homozygotes (N_AA,aa).
    king: KING-robust recomputed from these counts; king_report: PLINK 2's value in the
        report's work folder (None if not found).
    """

    sample_a: str
    sample_b: str
    shared_sites: int
    het_a: int
    het_b: int
    double_het: int
    opposite_hom: int
    king: float
    king_report: float | None


def _king_from_counts(het_i: int, het_j: int, double_het: int, opposite_hom: int) -> float:
    """Eq. 11 of Manichaikul et al. 2010, with i the less heterozygous sample."""
    low, high = min(het_i, het_j), max(het_i, het_j)
    if low == 0:
        return -math.inf if double_het - 2 * opposite_hom <= 0 else math.inf
    return (double_het - 2 * opposite_hom) / (2 * low) + 0.5 - (low + high) / (4 * low)


def _report_king(folder: ReportFolder, a: str, b: str) -> float | None:
    path = folder.work / "king.kin0"
    if not path.is_file():
        return None
    for row in read_plink_table(path):
        if {row["IID1"], row["IID2"]} == {a, b}:
            return plink_number(row["KINSHIP"])
    return None


def pair_overlap(report: Path, sample_a: str, sample_b: str) -> PairOverlap:
    """Count the shared sites behind a pair's kinship, and recompute KING-robust from them."""
    folder = open_report(report)
    data = _filtered(folder)
    counts = _alt_counts(data)
    a, b = counts[:, _sample_index(data, sample_a)], counts[:, _sample_index(data, sample_b)]
    shared = (a >= 0) & (b >= 0)
    het_a, het_b = int(((a == 1) & shared).sum()), int(((b == 1) & shared).sum())
    double_het = int(((a == 1) & (b == 1)).sum())
    opposite = int((((a == 0) & (b == 2)) | ((a == 2) & (b == 0))).sum())
    return PairOverlap(
        sample_a, sample_b, int(shared.sum()), het_a, het_b, double_het, opposite,
        _king_from_counts(het_a, het_b, double_het, opposite),
        _report_king(folder, sample_a, sample_b),
    )  # fmt: skip


# --- summarise_by -------------------------------------------------------------------------


@dataclass
class SampleSummary:
    sample: str
    missingness: float
    mean_depth: float


@dataclass
class GroupSummary:
    """Samples sharing one value of a sample-sheet column, with their mean missingness and
    mean depth (each sample's mean raw DP over the retained sites with a known DP)."""

    value: str
    samples: int
    mean_missingness: float
    mean_depth: float


@dataclass
class Summary:
    column: str
    groups: list[GroupSummary]
    replicate_copies: dict[str, list[SampleSummary]] = field(default_factory=dict)


SHEET_COLUMNS = {"sampling_group", "individual_id", "sex", "batch"}


def summarise_by(report: Path, column: str = "batch") -> Summary:
    """Missingness and depth per value of a sample-sheet column, and per replicate copy."""
    if column not in SHEET_COLUMNS:
        raise QcInputError(f"unknown column {column!r}; choose one of {sorted(SHEET_COLUMNS)}")
    folder = open_report(report)
    data = _filtered(folder)
    missingness, _ = _missing_and_het(_alt_counts(data))
    depths = np.where(data.depths >= 0, data.depths, np.nan)
    with np.errstate(invalid="ignore"):
        mean_depth = np.nanmean(depths, axis=0)
    rows = first_rows(read_sample_sheet(folder.inputs["sample_sheet"]))
    per_sample = {
        s: SampleSummary(s, float(missingness[j]), float(mean_depth[j]))
        for j, s in enumerate(data.samples)
    }
    by_value: dict[str, list[SampleSummary]] = {}
    by_individual: dict[str, list[SampleSummary]] = {}
    for s in data.samples:
        record = rows.get(s)
        value = getattr(record, column) if record else "(not in the sample sheet)"
        by_value.setdefault(value or "(empty)", []).append(per_sample[s])
        if record:
            by_individual.setdefault(record.individual_id, []).append(per_sample[s])
    groups = [
        GroupSummary(
            value,
            len(members),
            float(np.mean([m.missingness for m in members])),
            float(np.nanmean([m.mean_depth for m in members])),
        )
        for value, members in sorted(by_value.items())
    ]
    copies = {ind: members for ind, members in by_individual.items() if len(members) > 1}
    return Summary(column, groups, copies)


# --- check_provenance ---------------------------------------------------------------------


@dataclass
class ProvenanceCheck:
    """One comparison of the provenance record with the files and tools on disk. ok is True
    for a match, or for an item that is only reported (the git state)."""

    item: str
    ok: bool
    detail: str


def check_provenance(report: Path) -> list[ProvenanceCheck]:
    """Compare the provenance record with the files on disk: checksums of every input and
    output, the config's thresholds, the package and PLINK 2 versions, and the git state."""
    folder = open_report(report)
    checks = []
    for kind, files in (("input", folder.record["inputs"]), ("output", folder.record["outputs"])):
        for f in files:
            path = Path(f["path"])
            if not path.is_file():
                checks.append(ProvenanceCheck(f"{kind} {f['role']}", False, f"missing: {path}"))
                continue
            now = sha256(path)
            same = now == f["sha256"]
            checks.append(
                ProvenanceCheck(
                    f"{kind} {f['role']}",
                    same,
                    "checksum matches"
                    if same
                    else f"checksum changed: {f['sha256'][:12]} -> {now[:12]}",
                )
            )
    config = folder.inputs.get("config")
    if config and config.is_file():
        current = load_config(config)
        for name, recorded in folder.thresholds.items():
            same = current.get(name) == recorded
            checks.append(
                ProvenanceCheck(
                    f"threshold {name}",
                    same,
                    f"{recorded}" if same else f"{recorded} -> {current.get(name)}",
                )
            )
    for name, recorded in folder.record["software"]["packages"].items():
        try:
            installed = metadata.version(name)
        except metadata.PackageNotFoundError:
            installed = "not installed"
        checks.append(
            ProvenanceCheck(
                f"package {name}", installed == recorded, f"{recorded} (now {installed})"
            )
        )
    plink = folder.record["software"]["tools"].get("plink2")
    if plink:
        installed = plink2_version(find_plink2())
        checks.append(
            ProvenanceCheck(
                "tool plink2 version",
                installed == plink["version"],
                f"{plink['version']} (now {installed})",
            )
        )
    git = folder.record.get("git", {})
    checks.append(
        ProvenanceCheck(
            "git state at the run (reported only)",
            True,
            f"commit {git.get('commit')}, uncommitted changes: {git.get('uncommitted_changes')} "
            "(untracked files count as uncommitted)",
        )
    )
    return checks
