"""Agreement of a QC report's kinships with a published kinship matrix (ticket 31).

`sciagent check kinship --report <report>.md --published <matrix>` compares the KING-robust
kinships of a finished QC report with a matrix published with the data (for example
Chaille et al. 2024 on Dryad). Read-only like the other reviewer tools: PLINK 2's working
files go to a temporary folder; the provenance record is printed, and written to a new file
only when the person running it asks for one (`--out`).

Two comparisons (DECISIONs, director, 2026-11-29, ticket 31):

- qc: the report's own KING-robust table (`<report>_work/king.kin0`): the retained sites
  after variant QC, with the T1 depth mask.
- full_set: KING-robust recomputed with PLINK 2 on every biallelic SNP of the report's
  input VCF, without filters or depth mask: closer to what the authors used, so it separates
  the effect of our filters from that of the estimator.

The published file: N lines of sample IDs, then an N x N tab-separated matrix in that
order. -1 on the diagonal; -1 elsewhere is the missing-data code (Dryad README of
Chaille et al. 2024). ASSUMPTION (ticket 31): IDs match exactly, or else after removing
leading zeros (published `24` = report `024`); an ID that matches no sample, or more than one,
stops the comparison.
"""

import json
import math
import tempfile
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np

from sciagent.errors import QcInputError
from sciagent.pairchecks import BINS, degree_of
from sciagent.plink import find_plink2, plink2_version, plink_number, read_plink_table, run_plink2
from sciagent.provenance import _package_versions, git_state, now, sha256
from sciagent.reviewtools import _filtered, open_report
from sciagent.variantqc import _is_biallelic_snp
from sciagent.vcf import MISSING, read_vcf, write_gt_vcf

# STANDARD (Dryad README of Chaille et al. 2024): -1 is the missing-data code, also on the
# diagonal of the published matrix.
MISSING_CODE = -1.0
# ASSUMPTION (ticket 31): values within this of each other are equal. The published file
# has 9 decimals, so rounding differences are far smaller than any real kinship difference.
TOLERANCE = 1e-6

# Our kinships: (sample, sample) -> (KING-robust kinship, shared sites).
Kinships = dict[tuple[str, str], tuple[float, int]]
TOP_PAIRS = 10  # pairs listed with the largest |difference| (DECISION, director, 2026-11-29)


@dataclass
class PairDifference:
    """One pair: our kinship, the published one and their difference (ours - published)."""

    sample_a: str
    sample_b: str
    ours: float
    published: float
    difference: float


@dataclass
class Comparison:
    """Agreement statistics of one set of our kinships with the published matrix.

    pairs: pairs compared (both values finite, the published one not missing).
    missing_published: pairs whose published value is the missing-data code.
    absent_ours: published pairs missing from our KING table (for example a sample PLINK 2
        left out).
    not_finite_ours: compared pairs where our kinship is not a number (PLINK 2 NaN or -inf).
    below_t17: pairs with fewer than T17 shared sites: compared, but given no degree, as in
        the report (so left out of same_bin_share).
    pearson, spearman: correlations (None with fewer than two pairs or no spread).
    median_difference, difference_q25, difference_q75: ours - published.
    max_abs_difference: the largest |ours - published|.
    same_bin_share: share of the pairs with at least T17 shared sites that fall in the same
        T9 degree bin (the report's T9 bounds); None when there are none.
    largest: the TOP_PAIRS pairs with the largest |difference|.
    sites: the sites our kinships rest on.
    """

    pairs: int
    missing_published: int
    absent_ours: int
    not_finite_ours: int
    below_t17: int
    pearson: float | None
    spearman: float | None
    median_difference: float
    difference_q25: float
    difference_q75: float
    max_abs_difference: float
    same_bin_share: float | None
    largest: list[PairDifference]
    sites: int


@dataclass
class KinshipAgreement:
    """Both comparisons, the ID matching and the provenance record."""

    qc: Comparison
    full_set: Comparison
    ids_matched_without_zeros: int
    provenance: dict = field(default_factory=dict)


# --- The published file --------------------------------------------------------------------


def read_published(path: Path) -> tuple[list[str], np.ndarray]:
    """The published IDs and matrix: the authors' KING-robust kinship estimates for every
    pair of their samples. Checked for its shape, numbers, diagonal and symmetry."""
    path = Path(path)
    try:
        lines = path.read_text(encoding="utf-8-sig").splitlines()
    except FileNotFoundError:
        raise QcInputError(f"published kinship file not found: {path}") from None
    rows = [[cell.strip() for cell in line.split("\t")] for line in lines]
    rows = [[cell for cell in row if cell] for row in rows]
    while rows and not rows[-1]:
        rows.pop()  # trailing empty lines
    ids = []
    while len(ids) < len(rows) and len(rows[len(ids)]) == 1 and len(rows) - len(ids) > len(ids):
        ids.append(rows[len(ids)][0])
    n = len(ids)
    matrix_rows = rows[n:]
    if n < 2 or len(matrix_rows) != n or any(len(row) != n for row in matrix_rows):
        raise QcInputError(
            f"{path.name}: expected N lines of IDs followed by an N x N matrix; found {n} ID "
            f"lines and {len(matrix_rows)} matrix lines"
        )
    if len(set(ids)) != n:
        raise QcInputError(f"{path.name}: an ID appears more than once")
    try:
        matrix = np.array([[float(cell) for cell in row] for row in matrix_rows])
    except ValueError as error:
        raise QcInputError(
            f"{path.name}: the matrix holds a value that is not a number: {error}"
        ) from None
    if not np.isfinite(matrix).all():
        bad = np.argwhere(~np.isfinite(matrix))[0]
        raise QcInputError(
            f"{path.name}: the matrix holds a value that is not a number at "
            f"{ids[bad[0]]}, {ids[bad[1]]}"
        )
    if not np.allclose(np.diag(matrix), MISSING_CODE, atol=TOLERANCE, rtol=0):
        raise QcInputError(
            f"{path.name}: the diagonal must be the missing-data code {MISSING_CODE:g}; is this "
            "a kinship matrix in the published layout?"
        )
    if not np.allclose(matrix, matrix.T, atol=TOLERANCE, rtol=0):
        bad = np.argwhere(~np.isclose(matrix, matrix.T, atol=TOLERANCE, rtol=0))[0]
        raise QcInputError(
            f"{path.name}: the matrix is not symmetric (first at {ids[bad[0]]}, {ids[bad[1]]})"
        )
    return ids, matrix


def match_ids(published: list[str], samples: list[str]) -> tuple[dict[str, str], int]:
    """Published ID -> report sample, and how many matched only after removing leading zeros
    (ASSUMPTION, ticket 31). Every published ID and every report sample must match once."""
    matched: dict[str, str] = {}
    without_zeros = 0
    for name in published:
        candidates = [s for s in samples if s.lstrip("0") == name.lstrip("0")]
        if name in samples and len(candidates) == 1:
            matched[name] = name
            continue
        if len(candidates) != 1:
            found = "no sample" if not candidates else f"{len(candidates)} samples"
            raise QcInputError(
                f"published ID {name!r} matches {found} of the report (exactly, or after "
                "removing leading zeros)"
            )
        matched[name] = candidates[0]
        without_zeros += 1
    used = list(matched.values())
    unmatched = sorted(set(samples) - set(used))
    if unmatched:
        raise QcInputError(f"report samples not in the published file: {', '.join(unmatched)}")
    if len(set(used)) != len(used):
        raise QcInputError("two published IDs match the same report sample")
    return matched, without_zeros


# --- Statistics ----------------------------------------------------------------------------


def _ranks(values: np.ndarray) -> np.ndarray:
    """Ranks from 0, ties given their average rank (for Spearman's correlation)."""
    order = np.argsort(values, kind="mergesort")
    ordered = values[order]
    starts = np.flatnonzero(np.r_[True, ordered[1:] != ordered[:-1]])
    sizes = np.diff(np.r_[starts, len(values)])
    average = starts + (sizes - 1) / 2
    ranks = np.empty(len(values))
    ranks[order] = np.repeat(average, sizes)
    return ranks


def _correlation(x: np.ndarray, y: np.ndarray) -> float | None:
    """Pearson's r, or None when it is undefined (fewer than two values, or no spread)."""
    if len(x) < 2 or np.std(x) == 0 or np.std(y) == 0:
        return None
    return float(np.corrcoef(x, y)[0, 1])


def _compare(
    ours: Kinships,
    published: dict[tuple[str, str], float],
    thresholds: dict,
    sites: int,
) -> Comparison:
    """Agreement of our kinships with the published ones; both keyed by sorted report pairs.
    ours: pair -> (KING-robust kinship, shared sites)."""
    present = [pair for pair in sorted(published) if not _is_missing(published[pair])]
    absent = [pair for pair in present if pair not in ours]
    candidates = [pair for pair in present if pair in ours]
    not_finite = sum(1 for pair in candidates if not math.isfinite(ours[pair][0]))
    kept = [
        (pair, ours[pair][0], published[pair])
        for pair in candidates
        if math.isfinite(ours[pair][0])
    ]
    # DECISION (director, 2026-11-29, ticket 31): as in the report, a pair with fewer than T17
    # shared sites gets no degree, so it is left out of the same-bin share (and counted).
    t17 = thresholds["min_shared_sites"]
    assessed = {pair for pair, _, _ in kept if ours[pair][1] >= t17}
    if not kept:
        raise QcInputError("no pair has both a finite kinship and a published value")
    x = np.array([our_value for _, our_value, _ in kept])
    y = np.array([their_value for _, _, their_value in kept])
    difference = x - y
    same_bin = [
        degree_of(our_value, thresholds) == degree_of(their_value, thresholds)
        for pair, our_value, their_value in kept
        if pair in assessed
    ]
    largest = sorted(range(len(kept)), key=lambda k: -abs(difference[k]))[:TOP_PAIRS]
    return Comparison(
        pairs=len(kept),
        missing_published=len(published) - len(present),
        absent_ours=len(absent),
        not_finite_ours=not_finite,
        below_t17=len(kept) - len(assessed),
        pearson=_correlation(x, y),
        spearman=_correlation(_ranks(x), _ranks(y)),
        median_difference=float(np.median(difference)),
        difference_q25=float(np.percentile(difference, 25)),
        difference_q75=float(np.percentile(difference, 75)),
        max_abs_difference=float(np.abs(difference).max()),
        same_bin_share=float(np.mean(same_bin)) if same_bin else None,
        largest=[
            PairDifference(kept[k][0][0], kept[k][0][1], kept[k][1], kept[k][2], difference[k])
            for k in largest
        ],
        sites=sites,
    )


def _is_missing(value: float) -> bool:
    return abs(value - MISSING_CODE) <= TOLERANCE


# --- Our kinships --------------------------------------------------------------------------


def _pair(a: str, b: str) -> tuple[str, str]:
    return (a, b) if a <= b else (b, a)


def _read_kin0(path: Path) -> Kinships:
    """PLINK 2's KING table: pair -> (KING-robust kinship, shared sites NSNP)."""
    return {
        _pair(row["IID1"], row["IID2"]): (plink_number(row["KINSHIP"]), int(row["NSNP"]))
        for row in read_plink_table(path)
    }


def _full_set_kinships(vcf: Path) -> tuple[Kinships, int]:
    """Full-set kinship (glossary): KING-robust with PLINK 2 on every biallelic SNP of the
    input VCF (the QC's rule, STANDARD: variantqc._is_biallelic_snp), with no filters and no
    depth mask."""
    data = read_vcf(vcf)
    snp = np.array([_is_biallelic_snp(r, a) for r, a in zip(data.ref, data.alt, strict=True)])
    if not snp.any():
        raise QcInputError(f"the input VCF {vcf} has no biallelic SNPs")
    data = data.subset(snp)
    counts = np.where(
        data.genotypes[:, :, 0] == MISSING, MISSING, data.genotypes.sum(axis=2)
    )  # ALT counts, -1 = missing
    with tempfile.TemporaryDirectory() as scratch:
        working = Path(scratch) / "full_set.vcf"
        write_gt_vcf(working, data, counts, [f"v{i}" for i in range(len(data.pos))])
        prefix = Path(scratch) / "king_full"
        run_plink2(["--vcf", str(working), "--allow-extra-chr", "--make-king-table"], prefix)
        return _read_kin0(prefix.with_suffix(".kin0")), len(data.pos)


def compare_published_kinship(report: Path, published: Path) -> KinshipAgreement:
    """Compare a QC report's KING-robust kinships with a published kinship matrix
    (glossary: published kinship).

    Every sample of the report must match one published ID (exactly, or after removing
    leading zeros). Two comparisons: qc, the report's own kinships on the retained sites with
    the T1 depth mask; full_set, recomputed on every biallelic SNP of the report's input VCF
    (glossary: full-set kinship). Agreement means the two sets of estimates rank and bin the
    pairs alike; a systematic offset shows the effect of the site set, not an error.
    """
    started = now()
    folder = open_report(report)
    kin0 = folder.work / "king.kin0"
    if not kin0.is_file():
        raise QcInputError(f"the report's KING table is missing ({kin0})")
    if "vcf" not in folder.inputs:
        raise QcInputError("the report's provenance record lacks the input VCF")
    ids, matrix = read_published(published)
    ours_qc = _read_kin0(kin0)
    filtered = _filtered(folder)
    matched, without_zeros = match_ids(ids, list(filtered.samples))
    published_pairs = {
        _pair(matched[ids[i]], matched[ids[j]]): float(matrix[i, j])
        for i in range(len(ids))
        for j in range(i + 1, len(ids))
    }
    qc_sites = len(filtered.pos)  # the retained sites
    vcf = folder.inputs["vcf"]
    recorded = {i["role"]: i.get("sha256") for i in folder.record["inputs"]}
    if not vcf.is_file():
        raise QcInputError(
            f"the report's input VCF is not at {vcf} (run from the repository root?)"
        )
    if sha256(vcf) != recorded.get("vcf"):
        raise QcInputError(
            f"the input VCF {vcf} has changed since the QC run (its SHA-256 differs from the "
            "provenance record); the full-set comparison would use other data than the report"
        )
    ours_full, full_sites = _full_set_kinships(vcf)
    thresholds = folder.thresholds
    files = {
        "report": Path(report),
        "published": Path(published),
        "vcf": vcf,
        "king_table": kin0,
        "filtered_vcf": folder.outputs["filtered_vcf"],
    }
    return KinshipAgreement(
        qc=_compare(ours_qc, published_pairs, thresholds, qc_sites),
        full_set=_compare(ours_full, published_pairs, thresholds, full_sites),
        ids_matched_without_zeros=without_zeros,
        provenance={
            "tool": "sciagent check kinship (ticket 31)",
            "started": started,
            "inputs": [
                {"role": role, "path": str(path), "sha256": sha256(path)}
                for role, path in files.items()
            ],
            "parameters": {key: thresholds[key] for _, key in BINS}
            | {"min_shared_sites": thresholds["min_shared_sites"], "top_pairs": TOP_PAIRS},
            "software": {**_package_versions(), "plink2": plink2_version(find_plink2())},
            "git": git_state(),
        },
    )


def check_out_file(out: Path) -> Path:
    """Refuse an --out file that exists, or whose folder does not, before any work."""
    out = Path(out)
    if out.exists():
        raise QcInputError(f"{out} exists already; choose a new file name")
    if not out.parent.is_dir():
        raise QcInputError(f"the folder for {out} does not exist; create it first")
    return out


def write_agreement(agreement: KinshipAgreement, out: Path) -> Path:
    """Write the agreement and its provenance as JSON to a new file (never overwrites)."""
    out = check_out_file(out)
    try:
        with open(out, "x", encoding="utf-8") as handle:  # "x": fails if the file exists
            handle.write(json.dumps(asdict(agreement), indent=2) + "\n")
    except FileExistsError:
        raise QcInputError(f"{out} exists already; choose a new file name") from None
    return out


def _number(value: float | None) -> str:
    return "not defined" if value is None else f"{value:.3f}"


def _comparison_text(title: str, c: Comparison) -> list[str]:
    lines = [
        f"{title}: {c.sites} sites, {c.pairs} pairs compared"
        f" ({c.missing_published} missing in the published file, {c.absent_ours} absent from"
        f" our table, {c.not_finite_ours} without a finite kinship of ours)",
        f"  Pearson r {_number(c.pearson)}; Spearman {_number(c.spearman)}",
        f"  ours - published: median {c.median_difference:+.4f}"
        f" (quartiles {c.difference_q25:+.4f} to {c.difference_q75:+.4f});"
        f" largest |difference| {c.max_abs_difference:.4f}",
        "  same T9 degree bin: "
        + (
            "not assessed (every pair below T17)"
            if c.same_bin_share is None
            else f"{c.same_bin_share:.1%} of the pairs with at least T17 shared sites"
        )
        + (f"; {c.below_t17} pairs below T17" if c.below_t17 else ""),
        "  pairs that differ most (ours, published, difference):",
    ]
    lines += [
        f"    {d.sample_a} - {d.sample_b}: {d.ours:.3f}, {d.published:.3f}, {d.difference:+.3f}"
        for d in c.largest
    ]
    return lines


def agreement_text(a: KinshipAgreement) -> str:
    """The agreement as plain text for the command line."""
    lines = [
        "Agreement of KING-robust kinships with the published matrix (ticket 31).",
        f"IDs matched after removing leading zeros (ASSUMPTION): {a.ids_matched_without_zeros}",
        "",
        *_comparison_text("QC run (retained sites, T1 depth mask)", a.qc),
        "",
        *_comparison_text(
            "Recomputed on the full input VCF (no filters, no depth mask)", a.full_set
        ),
        "",
        "Provenance: "
        + "; ".join(
            f"{i['role']} {i['path']} sha256 {i['sha256'][:12]}" for i in a.provenance["inputs"]
        ),
        "  software: " + ", ".join(f"{k} {v}" for k, v in a.provenance["software"].items()),
        f"  commit {a.provenance['git']['commit']}"
        f" (uncommitted changes: {a.provenance['git']['uncommitted_changes']})",
    ]
    return "\n".join(lines)
