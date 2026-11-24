"""Read-only reviewer tools for level-3 scientific review (ticket 21; director, 2026-11-24).

Each tool reads a finished QC report folder: the report (`.md`), its provenance record
(`.provenance.json`), the filtered VCF (the retained sites, with the T1 depth mask applied and
raw DP kept) and the PLINK 2 outputs in `<report>_work/`. The report's own outputs are found
next to the report, where it is now, so a moved or copied folder still works; the inputs
(VCF, sample sheet, config) are found at the paths the provenance record gives. None of the
tools changes a file; temporary files go to a temporary folder that is removed afterwards.

DECISION (director, 2026-11-24, option A): the AI reviewer, and these tools when it runs them,
are used on simulated and public data only. They print sample IDs, sampling groups and
per-animal statistics, so for the director's own data they are run locally and their output
is read by the director (CLAUDE.md rule 6). A pseudonymised mode is ticket 22.
"""

import json
import math
import re
import subprocess
import tempfile
import warnings
from dataclasses import dataclass, field
from importlib import metadata
from pathlib import Path

import numpy as np

from sciagent.config import load_config
from sciagent.errors import QcInputError, ToolNotFoundError, ToolRunError
from sciagent.plink import find_plink2, plink2_version, plink_number, read_plink_table, run_plink2
from sciagent.provenance import sha256
from sciagent.samplesheet import first_rows, read_sample_sheet
from sciagent.vcf import VcfData, read_vcf

MISSING = -1  # a missing genotype, as in the VCF reader
GROUP_FILE = re.compile(r"het_group(\d+)_freq\.afreq$")
SHEET_COLUMNS = ("sampling_group", "sex", "batch")  # the columns summarise_by accepts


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
    """Find a report's provenance record and files; stop with a clear message if the record
    is missing or incomplete. `report` is the report's `.md` file."""
    report = Path(report)
    provenance = report.with_name(report.stem + ".provenance.json")
    if not provenance.is_file():
        raise QcInputError(
            f"no provenance record next to {report} (expected {provenance.name}); the reviewer "
            "tools need it to find the report's inputs, outputs and thresholds"
        )
    try:
        record = json.loads(provenance.read_text(encoding="utf-8"))
        inputs = {i["role"]: Path(i["path"]) for i in record["inputs"]}
        # The report's own outputs sit next to it: found by file name, where the report is now.
        outputs = {o["role"]: report.parent / Path(o["path"]).name for o in record["outputs"]}
        for key in ("thresholds", "software"):
            record[key]  # noqa: B018 (checks that the key exists)
    except json.JSONDecodeError as error:
        raise QcInputError(
            f"provenance record {provenance.name} is not valid JSON: {error}"
        ) from None
    except (KeyError, TypeError) as error:
        raise QcInputError(f"provenance record {provenance.name} lacks {error}") from None
    for role in ("sample_sheet", "config"):
        if role not in inputs:
            raise QcInputError(f"provenance record {provenance.name} lacks the input {role!r}")
    return ReportFolder(report, record, inputs, outputs, report.with_name(report.stem + "_work"))


def _filtered(folder: ReportFolder) -> VcfData:
    """The report's retained sites (T1-masked genotypes, raw DP)."""
    path = folder.outputs.get("filtered_vcf")
    if path is None or not path.is_file():
        raise QcInputError(f"the filtered VCF of {folder.report.name} is missing ({path})")
    data = read_vcf(path)
    if len(data.pos) == 0:
        raise QcInputError(f"{folder.report.name} has no retained sites: nothing to recompute")
    return data


def _alt_counts(data: VcfData) -> np.ndarray:
    """ALT allele counts per site and sample (sites x samples); -1 where missing."""
    missing = data.genotypes[:, :, 0] == MISSING
    return np.where(missing, MISSING, data.genotypes.sum(axis=2))


def _missing_and_het(counts: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Per sample: missingness over the sites, and observed heterozygosity H_O."""
    called = counts >= 0
    n_called = called.sum(axis=0)
    missingness = 1 - n_called / counts.shape[0]
    heterozygous = (counts == 1).sum(axis=0)
    obs_het = np.full(counts.shape[1], np.nan)
    np.divide(heterozygous, n_called, out=obs_het, where=n_called > 0)
    return missingness, obs_het


# --- recompute_sample_stats ---------------------------------------------------------------


@dataclass
class SampleStats:
    """One sample at the report's depth mask (T1) and at a stricter one (min_dp).

    missingness: share of retained sites where the genotype is missing.
    obs_het: observed heterozygosity H_O (share of called sites that are heterozygous).
    f_hom: F_HOM against the report's allele frequencies of the sample's sampling group
        (PLINK 2 --het); None when the report did not assess the group. The "report" values
        are recomputed at T1 the same way, and equal the report's (a test checks this).
    """

    sample: str
    group: str
    missingness_report: float
    missingness_new: float
    obs_het_report: float
    obs_het_new: float
    f_hom_report: float | None
    f_hom_new: float | None


def _report_groups(folder: ReportFolder) -> list[tuple[Path, Path]]:
    """Every assessed sampling group of the report: (its samples file, its allele-frequency
    file), found by listing the work folder (so a gap in the numbering drops nothing)
    (DECISION, director, 2026-11-24, Q2: the report's frequencies)."""
    found = sorted(
        (int(m.group(1)), path)
        for path in folder.work.glob("het_group*_freq.afreq")
        if (m := GROUP_FILE.search(path.name))
    )
    return [(folder.work / f"het_group{k}_all.txt", path) for k, path in found]


def _site_ids(afreq: Path, data: VcfData) -> list[str]:
    """The report's PLINK 2 site IDs for the filtered VCF's sites.

    ASSUMPTION (Claude, ticket 21; verified by a known-answer test): PLINK 2 writes sites in
    file order, and the filtered VCF holds the same retained sites in the same order, so the
    two are matched row by row. Checked: the same number of sites, the same REF and ALT at
    every site, and the chromosome changing at the same sites (PLINK 2 may rename
    chromosomes, for example chr1 to 1, so the names themselves are not compared)."""
    rows = read_plink_table(afreq)
    if len(rows) != len(data.pos):
        raise QcInputError(f"{afreq.name} has {len(rows)} sites, the filtered VCF {len(data.pos)}")
    for i, row in enumerate(rows):
        same_alleles = (row["REF"], row["ALT"]) == (data.ref[i], data.alt[i])
        new_chrom_plink = i > 0 and row["CHROM"] != rows[i - 1]["CHROM"]
        new_chrom_vcf = i > 0 and data.chrom[i] != data.chrom[i - 1]
        if not same_alleles or new_chrom_plink != new_chrom_vcf:
            raise QcInputError(f"{afreq.name} and the filtered VCF disagree at site {i + 1}")
    return [row["ID"] for row in rows]


def _write_gt_vcf(path: Path, data: VcfData, counts: np.ndarray, ids: list[str]) -> None:
    """A GT-only VCF of the given ALT counts, with the report's PLINK 2 site IDs."""
    code = {MISSING: "./.", 0: "0/0", 1: "0/1", 2: "1/1"}
    header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(data.samples)
    with open(path, "w", encoding="utf-8", newline="\n") as out:
        out.write('##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n')
        out.write(header + "\n")
        for i in range(len(data.pos)):
            cells = "\t".join(code[int(c)] for c in counts[i])
            site = f"{data.chrom[i]}\t{data.pos[i]}\t{ids[i]}\t{data.ref[i]}\t{data.alt[i]}"
            out.write(f"{site}\t.\t.\t.\tGT\t{cells}\n")


def _f_hom(folder: ReportFolder, data: VcfData, counts: np.ndarray, temp: Path, tag: str) -> dict:
    """F_HOM per sample with PLINK 2 --het, against each group's report frequencies."""
    values: dict[str, float] = {}
    for k, (samples, afreq) in enumerate(_report_groups(folder), start=1):
        vcf = temp / f"{tag}_group{k}.vcf"
        _write_gt_vcf(vcf, data, counts, _site_ids(afreq, data))
        prefix = temp / f"{tag}_het{k}"
        run_plink2(
            ["--vcf", str(vcf), "--allow-extra-chr", "--keep", str(samples),
             "--read-freq", str(afreq), "--het"],
            prefix,
        )  # fmt: skip
        for row in read_plink_table(prefix.with_suffix(".het")):
            values[row["IID"]] = plink_number(row["F"])
    return values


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
    king: KING-robust recomputed from these counts, or None when it is undefined (king_note
        says why); king_report: PLINK 2's value in the report's work folder (None if absent).
    """

    sample_a: str
    sample_b: str
    shared_sites: int
    het_a: int
    het_b: int
    double_het: int
    opposite_hom: int
    king: float | None
    king_note: str
    king_report: float | None


def king_from_counts(het_i: int, het_j: int, double_het: int, opposite_hom: int) -> float | None:
    """Eq. 11 of Manichaikul et al. 2010, with i the less heterozygous sample. None when that
    sample has no heterozygous call at the shared sites: the denominator is 0, so the value
    is undefined (the report calls such a pair "not assessed"; DECISION, director,
    2026-11-24)."""
    low, high = min(het_i, het_j), max(het_i, het_j)
    if low == 0:
        return None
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
    if sample_a == sample_b:
        raise QcInputError(f"pair_overlap compares two samples; {sample_a!r} was given with itself")
    folder = open_report(report)
    data = _filtered(folder)
    counts = _alt_counts(data)
    for sample in (sample_a, sample_b):
        if sample not in data.samples:
            raise QcInputError(f"sample {sample!r} is not in the report's VCF")
    a = counts[:, data.samples.index(sample_a)]
    b = counts[:, data.samples.index(sample_b)]
    shared = (a >= 0) & (b >= 0)
    het_a, het_b = int(((a == 1) & shared).sum()), int(((b == 1) & shared).sum())
    double_het = int(((a == 1) & (b == 1)).sum())
    opposite = int((((a == 0) & (b == 2)) | ((a == 2) & (b == 0))).sum())
    king = king_from_counts(het_a, het_b, double_het, opposite)
    note = (
        "undefined: a sample has no heterozygous call at the shared sites (denominator 0)"
        if king is None
        else "Manichaikul et al. 2010, Eq. 11"
    )
    return PairOverlap(
        sample_a, sample_b, int(shared.sum()), het_a, het_b, double_het, opposite,
        king, note, _report_king(folder, sample_a, sample_b),
    )  # fmt: skip


# --- summarise_by -------------------------------------------------------------------------


@dataclass
class SampleSummary:
    sample: str
    missingness: float
    mean_depth: float


@dataclass
class GroupSummary:
    """Samples sharing one value of a sample-sheet column. mean_missingness and mean_depth are
    means over the samples of each sample's own value (DISPLAY CHOICE: every sample counts
    once); a sample's depth is its mean raw DP over the retained sites with a known DP."""

    value: str
    samples: int
    mean_missingness: float
    mean_depth: float


@dataclass
class Summary:
    column: str
    groups: list[GroupSummary]
    replicate_copies: dict[str, list[SampleSummary]] = field(default_factory=dict)


def _mean(values: list[float]) -> float:
    """The mean of the finite values, NaN when there is none (without a numpy warning)."""
    finite = [v for v in values if math.isfinite(v)]
    return sum(finite) / len(finite) if finite else math.nan


def summarise_by(report: Path, column: str = "batch") -> Summary:
    """Missingness and depth per value of a sample-sheet column (batch, sampling group or
    sex), and per replicate copy of every individual with more than one sample."""
    if column not in SHEET_COLUMNS:
        raise QcInputError(f"unknown column {column!r}; choose one of {list(SHEET_COLUMNS)}")
    folder = open_report(report)
    data = _filtered(folder)
    missingness, _ = _missing_and_het(_alt_counts(data))
    depths = np.where(data.depths >= 0, data.depths, np.nan)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)  # a sample without any DP: NaN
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
            _mean([m.missingness for m in members]),
            _mean([m.mean_depth for m in members]),
        )
        for value, members in sorted(by_value.items())
    ]
    copies = {ind: members for ind, members in by_individual.items() if len(members) > 1}
    return Summary(column, groups, copies)


# --- check_provenance ---------------------------------------------------------------------


@dataclass
class ProvenanceCheck:
    """One comparison of the provenance record with the files and tools on disk.
    ok: True for a match, False for a mismatch, None for an item that is reported only."""

    item: str
    ok: bool | None
    detail: str


def _file_checks(folder: ReportFolder) -> list[ProvenanceCheck]:
    checks = []
    for kind, paths, records in (
        ("input", folder.inputs, folder.record["inputs"]),
        ("output", folder.outputs, folder.record["outputs"]),
    ):
        for f in records:
            path = paths[f["role"]]
            item = f"{kind} {f['role']}"
            if not path.is_file():
                checks.append(ProvenanceCheck(item, False, f"missing: {path}"))
                continue
            now = sha256(path)
            detail = (
                "checksum matches"
                if now == f["sha256"]
                else (f"checksum changed: {f['sha256'][:12]} -> {now[:12]}")
            )
            checks.append(ProvenanceCheck(item, now == f["sha256"], detail))
    return checks


def _threshold_checks(folder: ReportFolder) -> list[ProvenanceCheck]:
    try:
        current = load_config(folder.inputs["config"])
    except QcInputError as error:
        return [ProvenanceCheck("config", False, f"cannot be read now: {error}")]
    recorded = folder.thresholds
    checks = []
    for name in sorted(set(recorded) | set(current)):
        was, now = recorded.get(name, "(not recorded)"), current.get(name, "(not in config)")
        checks.append(
            ProvenanceCheck(
                f"threshold {name}", was == now, f"{was}" if was == now else f"{was} -> {now}"
            )
        )
    return checks


def _software_checks(folder: ReportFolder) -> list[ProvenanceCheck]:
    checks = []
    for name, recorded in folder.record["software"].get("packages", {}).items():
        try:
            installed = metadata.version(name)
        except metadata.PackageNotFoundError:
            installed = "not installed"
        checks.append(
            ProvenanceCheck(
                f"package {name}", installed == recorded, f"{recorded} (now {installed})"
            )
        )
    plink = folder.record["software"].get("tools", {}).get("plink2")
    if plink:
        try:
            installed = plink2_version(find_plink2())
        except (ToolNotFoundError, ToolRunError) as error:
            checks.append(
                ProvenanceCheck("tool plink2 version", False, f"{plink['version']} (now: {error})")
            )
        else:
            same = installed == plink["version"]
            checks.append(
                ProvenanceCheck(
                    "tool plink2 version", same, f"{plink['version']} (now {installed})"
                )
            )
    return checks


def _git_note(folder: ReportFolder) -> ProvenanceCheck:
    """The git state at the run, next to the current commit. Reported, not judged: code
    usually moves on after a run (ok=None)."""
    git = folder.record.get("git", {})
    try:
        head = subprocess.run(
            ["git", "-C", str(Path(__file__).resolve().parent), "rev-parse", "HEAD"],
            capture_output=True, text=True, check=True,
        ).stdout.strip()  # fmt: skip
    except (OSError, subprocess.CalledProcessError):
        head = "unknown"
    return ProvenanceCheck(
        "git state at the run (reported only)",
        None,
        f"run at commit {git.get('commit')} "
        f"(uncommitted changes: {git.get('uncommitted_changes')}; untracked files count); "
        f"the code is now at {head}",
    )


def check_provenance(report: Path) -> list[ProvenanceCheck]:
    """Compare the provenance record with the files on disk: checksums of every input and
    output, the config's thresholds (recorded and current), the package and PLINK 2 versions;
    and report the git state. Problems become FAIL lines; the check itself does not stop."""
    folder = open_report(report)
    return (
        _file_checks(folder)
        + _threshold_checks(folder)
        + _software_checks(folder)
        + [_git_note(folder)]
    )
