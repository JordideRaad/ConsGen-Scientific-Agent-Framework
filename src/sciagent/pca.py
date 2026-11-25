"""PCA: a first look at the genetic structure of the dataset (ticket 17; spec: Slice 1
extension, PCA; glossary: PCA, LD pruning).

DECISION (director, 2026-11-23): descriptive only (no flags). PLINK 2 `--pca` (standard
computation) on the retained sites after LD pruning with T14 (`--indep-pairwise`), and on
the samples of the site statistics: one per individual, the replicate with the lowest
missingness. Relatives are kept. Allele frequencies come from those samples (`--freq`, then
`--read-freq`): with 50 or more individuals these are the frequencies PLINK 2 would compute
itself. PLINK 2 refuses LD pruning and the PCA with fewer than 50 samples, so below 50 the
pruning runs with `--bad-ld` and the report warns (DECISION, director, 2026-11-23, Q19;
that the PCs are then less certain is an ASSUMPTION). Below T15 individuals,
or below T13 sites after pruning, the PCA is not assessed.

Ticket 23 (DECISION, director, 2026-11-24, grilling Q6, Q7, Q12 to Q15): a second PCA on
unrelated individuals, shown next to the first. The unrelated set has no pair with KING-robust
at or above the T9 second-degree bound; from each related cluster the sample with the lowest
missingness is kept (ties: first in the VCF). The other samples (the relatives) are projected
onto its axes with PLINK 2 `--score` (glossary: Projected sample). Samples nearer another
group's centre than their own on PC1-PC2 are listed (ASSUMPTION; descriptive, not a flag).
"""

import math
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from sciagent.guards import too_few_sites
from sciagent.pairchecks import NOT_ASSESSED, PairRow
from sciagent.plink import PlinkError, read_plink_table, run_plink2, write_keep_file

MAX_PCS = 10  # PLINK 2's default number of PCs (DECISION, director, 2026-11-23)
PLINK_MIN_LD_SAMPLES = 50  # below this PLINK 2 refuses LD estimates without --bad-ld (tested)


@dataclass
class BetweenGroups:
    """A sample nearer the centre of another sampling group's unrelated samples than its own
    group's, on PC1-PC2 of the unrelated PCA (distances on PC scores scaled by
    sqrt(eigenvalue)). Descriptive only: a swap, a migrant or admixture can all explain it."""

    sample: str
    own_group: str
    nearer_group: str
    distance_own: float
    distance_nearer: float


@dataclass
class PcaResult:
    """What the PCA found.

    status: "assessed", or why the PCA was not assessed.
    warning: the small-sample warning (fewer than 50 individuals), or None.
    n_individuals: individuals in the PCA (one sample each).
    n_sites_before, n_sites_pruned: retained sites before and after LD pruning.
    samples: the PCA samples, in the order of the coordinates' rows.
    left_out: sample -> why it is not in the PCA (a replicate, or above T6).
    eigenvalues: per PC, the eigenvalue of the variance-standardized relationship matrix.
    variance_share: per PC, the eigenvalue divided by that matrix's trace (its total variance).
    coordinates: samples x PCs, the PC scores (PLINK 2's eigenvectors).
    commands: the PLINK 2 arguments of each step, for the provenance.
    figures: PC1 vs PC2 and PC1 vs PC3 (filled in by the QC run).
    groups: sample -> sampling group, for the report (filled in by the QC run).
    unrelated: the PCA on unrelated individuals (ticket 23), or None when not run.
    For the unrelated PCA itself:
    projected: the relatives projected onto its axes; their rows follow the n_individuals
        PCA samples in `samples` and `coordinates`.
    projected_why: projected sample -> the sample kept for its related cluster.
    between_groups: samples nearer another group's centre (see BetweenGroups).
    """

    status: str
    warning: str | None = None
    n_individuals: int = 0
    n_sites_before: int = 0
    n_sites_pruned: int = 0
    samples: list[str] = field(default_factory=list)
    left_out: dict[str, str] = field(default_factory=dict)
    eigenvalues: list[float] = field(default_factory=list)
    variance_share: list[float] = field(default_factory=list)
    coordinates: np.ndarray = field(default_factory=lambda: np.zeros((0, 0)))
    commands: list[list[str]] = field(default_factory=list)
    figures: list[Path] = field(default_factory=list)
    groups: dict[str, str] = field(default_factory=dict)
    unrelated: "PcaResult | None" = None
    projected: list[str] = field(default_factory=list)
    projected_why: dict[str, str] = field(default_factory=dict)
    between_groups: list[BetweenGroups] = field(default_factory=list)

    def record(self) -> dict:
        """The PCA's settings and outcome for the provenance record (not the coordinates)."""
        record = {
            "status": self.status,
            "warning": self.warning,
            "n_individuals": self.n_individuals,
            "n_sites_before": self.n_sites_before,
            "n_sites_pruned": self.n_sites_pruned,
            "eigenvalues": self.eigenvalues,
            "variance_share": self.variance_share,
            "commands": self.commands,
        }
        if self.unrelated is not None:
            record["unrelated"] = {
                **self.unrelated.record(),
                "projected": self.unrelated.projected,
                "projected_why": self.unrelated.projected_why,  # relative -> sample kept
            }
        return record


def run_pca(
    plink_vcf: Path,
    samples: list[str],
    left_out: dict[str, str],
    n_retained: int,
    thresholds: dict,
    work_dir: Path,
) -> PcaResult:
    """Run the PCA on the retained sites (`plink_vcf`, from variant QC) for `samples` (the
    site-statistic samples: one per individual). `left_out` says why the other samples are
    not in it. Returns a PcaResult; nothing is flagged. If PLINK 2 cannot compute the PCA
    (for example a sample missing at every PCA site), the PCA is "not assessed" with PLINK
    2's reason, and the rest of the QC run goes on: a descriptive step never stops the checks."""
    result = PcaResult(
        status="assessed",
        n_individuals=len(samples),
        n_sites_before=n_retained,
        samples=list(samples),
        left_out=dict(left_out),
    )
    minimum = thresholds["pca_min_individuals"]
    if len(samples) < minimum:
        return not_assessed(result, f"{len(samples)} individuals, minimum {minimum} (T15)")
    too_few = too_few_sites(n_retained, thresholds)
    if too_few:
        return not_assessed(result, too_few)
    # DECISION (director, 2026-11-23, after the ticket 17 review): when PLINK 2 cannot
    # compute the PCA, it is "not assessed" with PLINK 2's reason and the QC run goes on.
    try:
        _compute(plink_vcf, samples, thresholds, work_dir, result)
    except (PlinkError, OSError, ValueError, IndexError) as error:
        reason = _plink_reason(error) if isinstance(error, PlinkError) else repr(error)
        return not_assessed(result, f"PLINK 2 could not compute the PCA ({reason})")
    return result


def not_assessed(result: PcaResult, reason: str) -> PcaResult:
    """Mark the PCA as not assessed, keeping only what explains why (counts, commands).
    Also used by the QC run when drawing the PCA figures fails."""
    result.status = f"not assessed: {reason}"
    result.warning = None
    result.samples, result.eigenvalues, result.variance_share = [], [], []
    result.coordinates = np.zeros((0, 0))
    # No projection ran, so no sample is presented as projected (ticket 23 review); and a
    # PCA that is not assessed carries no unrelated PCA of its own (ticket 23 bug review).
    result.projected, result.projected_why, result.between_groups = [], {}, []
    result.unrelated = None
    return result


def _plink_reason(error: PlinkError) -> str:
    """The 'Error: ...' sentence of PLINK 2's log, on one line."""
    text = str(error)
    if "Error:" not in text:
        return text.splitlines()[0]
    reason = text[text.index("Error:") + len("Error:") :].split("\n\n")[0]
    return " ".join(reason.split())


def _small_sample_warning(n: int) -> str:
    return (
        f"the PCA uses {n} individuals, fewer than {PLINK_MIN_LD_SAMPLES}: allele frequencies "
        "and LD (r²) are poorly estimated from so few individuals, so LD pruning ran with "
        "PLINK 2's --bad-ld (DECISION, director, 2026-11-23) and the PCs are less certain "
        "(ASSUMPTION)"
    )


def _compute(
    plink_vcf: Path,
    samples: list[str],
    thresholds: dict,
    work_dir: Path,
    result: PcaResult,
    for_projection: bool = False,
) -> dict[str, Path]:
    """The PLINK 2 steps of the PCA (frequencies, LD pruning, PCA, relationship matrix),
    filling in `result`. Raises PlinkError when PLINK 2 fails.

    for_projection (the unrelated PCA, ticket 23): also write the PCs' allele weights, and
    leave out sites without a minor allele in these samples (a retained site can be
    monomorphic once relatives are left out; it has no variance, so it cannot be
    variance-standardized and PLINK 2 refuses it). Returns the files the projection needs
    (frequencies, pruned sites, allele weights); empty when the PCA was not assessed."""
    work_dir.mkdir(parents=True, exist_ok=True)
    keep = write_keep_file(work_dir / "pca_samples.txt", samples)
    common = ["--vcf", str(plink_vcf), "--allow-extra-chr", "--keep", str(keep)]

    def plink(step: str, args: list[str]) -> Path:
        """Run one PLINK 2 step, record its arguments, return its output prefix."""
        result.commands.append(args)
        run_plink2(args, work_dir / step)
        return work_dir / step

    # 1. Allele frequencies from the PCA samples themselves.
    freq = plink("pca_freq", [*common, "--freq"]).with_suffix(".afreq")
    with_freq = [*common, "--read-freq", str(freq)]

    # 2. LD pruning (T14). Below 50 individuals PLINK 2 needs --bad-ld (Q19).
    small = len(samples) < PLINK_MIN_LD_SAMPLES
    if small:
        result.warning = _small_sample_warning(len(samples))
    ld = [str(thresholds[k]) for k in ("pca_ld_window", "pca_ld_step", "pca_ld_max_r2")]
    # ASSUMPTION (ticket 23, for the director to confirm): sites without a minor allele in
    # the unrelated set are left out; they carry no variance, and PLINK 2 refuses them.
    polymorphic = ["--mac", "1"] if for_projection else []
    prune_args = [*with_freq, *polymorphic, "--indep-pairwise", *ld] + (
        ["--bad-ld"] if small else []
    )
    pruned = plink("pca_prune", prune_args).with_suffix(".prune.in")
    n_kept = len(pruned.read_text(encoding="utf-8").split())
    result.n_sites_pruned = n_kept
    minimum = thresholds["min_retained_sites"]
    if n_kept < minimum:
        not_assessed(
            result,
            f"too few sites to assess after LD pruning ({n_kept} kept, minimum {minimum}, T13)",
        )
        return {}

    # 3. The PCA, and the relationship matrix for its trace (the total variance). There are
    # at most as many PCs as individuals minus 1, and as sites kept minus 1.
    n_pcs = min(MAX_PCS, len(samples) - 1, n_kept - 1)
    if n_pcs < 2:
        not_assessed(result, f"too few sites after LD pruning for two PCs ({n_kept} kept)")
        return {}
    extract = ["--extract", str(pruned)]
    pca_args = ["--pca", str(n_pcs)] + (["allele-wts"] if for_projection else [])
    pca_out = plink("pca", [*with_freq, *extract, *pca_args])
    rel_out = plink("pca_rel", [*with_freq, *extract, "--make-rel", "square"])

    result.samples, result.coordinates = _read_eigenvec(pca_out.with_suffix(".eigenvec"))
    eigenval = pca_out.with_suffix(".eigenval").read_text(encoding="utf-8")
    result.eigenvalues = [float(x) for x in eigenval.split()]
    trace = float(np.trace(np.loadtxt(rel_out.with_suffix(".rel"))))
    result.variance_share = [value / trace for value in result.eigenvalues]
    return {
        "freq": freq,
        "pruned": pruned,
        "weights": pca_out.with_suffix(".eigenvec.allele"),
    }


def _read_eigenvec(path: Path) -> tuple[list[str], np.ndarray]:
    """PLINK 2's .eigenvec file: the sample names and their PC scores (samples x PCs)."""
    lines = path.read_text(encoding="utf-8").splitlines()
    header = lines[0].lstrip("#").split()
    first_pc = header.index("PC1")
    iid = header.index("IID")
    rows = [line.split() for line in lines[1:] if line.strip()]
    samples = [row[iid] for row in rows]
    return samples, np.array([[float(v) for v in row[first_pc:]] for row in rows])


# --- Ticket 23: the PCA on unrelated individuals -----------------------------------------


def unrelated_set(
    samples: list[str],
    pairs: list[PairRow],
    missingness: dict[str, float],
    thresholds: dict,
) -> tuple[list[str], dict[str, str]]:
    """Split the PCA samples into an unrelated set and the relatives to project (ticket 23).

    samples: the PCA samples (one per individual), in VCF order.
    pairs: the pair checks' pairs (KING-robust kinship and its degree).
    missingness: sample -> its share of missing genotypes (variant QC); every sample must
        have one (a KeyError otherwise, rather than a silent default).
    Two samples are related when their KING-robust kinship is at or above the T9
    second-degree bound (first degree and closer included; DECISION, director, 2026-11-24,
    Q14). A "not assessed" pair (fewer than T17 shared sites, or no finite kinship) does not
    link them (ASSUMPTION; DECISION, director, 2026-11-24). Related samples form clusters
    (linked directly or through others); each cluster keeps its sample with the lowest
    missingness, ties broken by VCF order.
    Returns (kept samples in VCF order, projected sample -> the sample kept for its cluster).
    """
    position = {s: i for i, s in enumerate(samples)}
    bound = thresholds["king_second_degree_min"]
    # Union-find: each sample points towards the representative of its cluster.
    parent = {s: s for s in samples}

    def root(s: str) -> str:
        while parent[s] != s:
            s = parent[s]
        return s

    for p in pairs:
        if p.sample_a not in position or p.sample_b not in position:
            continue  # a sample outside the PCA (a left-out replicate or a failed sample)
        if p.degree == NOT_ASSESSED or not math.isfinite(p.kinship) or p.kinship < bound:
            continue
        parent[root(p.sample_a)] = root(p.sample_b)

    clusters: dict[str, list[str]] = {}
    for s in samples:
        clusters.setdefault(root(s), []).append(s)  # each cluster stays in VCF order
    kept, projected = [], {}
    for members in clusters.values():
        best = min(members, key=lambda s: (missingness[s], position[s]))
        kept.append(best)
        projected.update({s: best for s in members if s != best})
    kept.sort(key=position.get)
    return kept, dict(sorted(projected.items(), key=lambda item: position[item[0]]))


def run_unrelated_pca(
    plink_vcf: Path,
    samples: list[str],
    pairs: list[PairRow],
    missingness: dict[str, float],
    groups: dict[str, str],
    n_retained: int,
    thresholds: dict,
    work_dir: Path,
    reference: PcaResult,
) -> PcaResult:
    """The PCA on the unrelated set, with the relatives projected (ticket 23).

    samples: the PCA samples of `reference` (one per individual), in VCF order.
    groups: sample -> sampling group, for the between-groups list.
    reference: the PCA with relatives kept; the unrelated PCs' signs are aligned with it.
    Same steps and rules as run_pca (frequencies from the PCA samples, LD pruning T14,
    --bad-ld below 50, T15 and T13), plus allele weights for the projection. If the
    unrelated set has fewer than T15 individuals, or PLINK 2 cannot compute it, only this
    PCA is not assessed.
    """
    kept, why = unrelated_set(samples, pairs, missingness, thresholds)
    result = PcaResult(
        status="assessed",
        n_individuals=len(kept),
        n_sites_before=n_retained,
        samples=list(kept),
        projected=list(why),
        projected_why=why,
    )
    minimum = thresholds["pca_min_individuals"]
    if len(kept) < minimum:
        return not_assessed(result, f"{len(kept)} unrelated individuals, minimum {minimum} (T15)")
    too_few = too_few_sites(n_retained, thresholds)
    if too_few:
        return not_assessed(result, too_few)
    try:
        files = _compute(plink_vcf, kept, thresholds, work_dir, result, for_projection=True)
        if result.status != "assessed":
            return result
        if why:
            _project(plink_vcf, list(why), files, work_dir, result)
    except PlinkError as error:
        return not_assessed(result, f"PLINK 2 could not compute the PCA ({_plink_reason(error)})")
    except (OSError, ValueError, IndexError, KeyError) as error:
        return not_assessed(result, f"the projection failed ({error!r})")
    _align_signs(result, reference)
    result.between_groups = between_groups(result, groups, samples)
    return result


def _project(
    plink_vcf: Path, relatives: list[str], files: dict[str, Path], work_dir: Path, result: PcaResult
) -> None:
    """Project `relatives` onto the unrelated PCA's axes with PLINK 2 `--score` and its allele
    weights (glossary: Projected sample), and add their rows to `result`.

    Genotypes are variance-standardized with the unrelated set's allele frequencies, as in the
    PCA; a missing call is mean-imputed (PLINK 2's default for --score).
    ASSUMPTION (ticket 23; tested): the score sums are proportional to the PCA's eigenvectors,
    exactly so without missing calls (measured: correlation 1 to 12 decimals) and within about
    1-2 % with 5 % missing calls (PLINK 2's PCA treats missing calls differently from --score).
    So each PC is calibrated by the least-squares slope between the PCA samples' own score
    sums and their eigenvector values, and the relatives' score sums are divided by it. The
    known-answer test: a projected duplicate lands on its twin. Raises ValueError if a slope
    is zero or the weights file lacks the expected columns.
    """
    n_pcs = result.coordinates.shape[1]
    allele_column, first_pc = _weight_columns(files["weights"])
    keep = write_keep_file(work_dir / "pca_score_samples.txt", [*result.samples, *relatives])
    args = [
        "--vcf", str(plink_vcf), "--allow-extra-chr", "--keep", str(keep),
        "--read-freq", str(files["freq"]), "--extract", str(files["pruned"]),
        "--score", str(files["weights"]), "2", str(allele_column), "header-read",
        "variance-standardize", "cols=+scoresums",
        "--score-col-nums", f"{first_pc}-{first_pc + n_pcs - 1}",
    ]  # fmt: skip
    result.commands.append(args)
    run_plink2(args, work_dir / "pca_score")
    rows = {r["IID"]: r for r in read_plink_table((work_dir / "pca_score").with_suffix(".sscore"))}
    columns = [f"PC{k}_SUM" for k in range(1, n_pcs + 1)]
    scores = np.array([[float(rows[s][c]) for c in columns] for s in result.samples])
    slopes = (scores * result.coordinates).sum(axis=0) / (result.coordinates**2).sum(axis=0)
    if np.any(slopes == 0):
        raise ValueError("a projection slope is zero")
    projected = np.array([[float(rows[s][c]) for c in columns] for s in relatives]) / slopes
    result.samples = [*result.samples, *relatives]
    result.coordinates = np.vstack([result.coordinates, projected])


def _weight_columns(path: Path) -> tuple[int, int]:
    """The 1-based columns of the allele (A1) and of PC1 in PLINK 2's .eigenvec.allele file,
    read from its header (the variant ID is column 2), so that an extra column in another
    PLINK 2 build cannot shift them."""
    with path.open(encoding="utf-8") as handle:
        header = handle.readline().lstrip("#").split()
    if "A1" not in header or "PC1" not in header or header[1] != "ID":
        raise ValueError(f"unexpected allele weights header: {header}")
    return header.index("A1") + 1, header.index("PC1") + 1


def _align_signs(result: PcaResult, reference: PcaResult) -> None:
    """DISPLAY CHOICE (DECISION, director, 2026-11-24): a PC's sign is arbitrary, so each
    unrelated PC is flipped when its scores correlate negatively with the same PC of the
    reference PCA over the samples in both PCAs. A mirror flip only."""
    if reference.status != "assessed":
        return
    common = [s for s in result.samples[: result.n_individuals] if s in reference.samples]
    if len(common) < 2:
        return
    mine = result.coordinates[[result.samples.index(s) for s in common]]
    theirs = reference.coordinates[[reference.samples.index(s) for s in common]]
    for k in range(min(mine.shape[1], theirs.shape[1])):
        if float(np.dot(mine[:, k], theirs[:, k])) < 0:
            result.coordinates[:, k] *= -1


def between_groups_compared(result: PcaResult, groups: dict[str, str]) -> list[str]:
    """The samples the between-groups list compares (ticket 26 bug review): every sample of
    the PCA, also a projected one, whose own sampling group has an unrelated sample (so a
    centre). A sample without a group, or whose group has only projected relatives, is not
    compared. In the order of `result.samples`; empty when the PCA was not assessed."""
    if result.status != "assessed" or result.coordinates.shape[1] < 2:
        return []
    with_centre = {groups[s] for s in result.samples[: result.n_individuals] if groups.get(s)}
    return [s for s in result.samples if groups.get(s, "") in with_centre]


def between_groups(
    result: PcaResult, groups: dict[str, str], order: list[str]
) -> list[BetweenGroups]:
    """Samples nearer the centre of another sampling group than their own, on PC1-PC2 of the
    unrelated PCA (ASSUMPTION; descriptive, not a flag; ticket 23, Q6, Q15).

    A group's centre is the mean of its unrelated samples (the PCA samples, not the projected
    relatives). Distances use the PC scores scaled by sqrt(eigenvalue), so each PC weighs by
    the variance it explains (DECISION, director, 2026-11-24). Every sample of the PCA, also a
    projected one, is compared; a sample without a group, or whose group has no unrelated
    sample, is not. Returned in `order` (VCF order).
    """
    compared = set(between_groups_compared(result, groups))
    if not compared:
        return []
    scaled = result.coordinates[:, :2] * np.sqrt(np.array(result.eigenvalues[:2]))
    points: dict[str, list[np.ndarray]] = {}
    for k, s in enumerate(result.samples[: result.n_individuals]):
        if groups.get(s):
            points.setdefault(groups[s], []).append(scaled[k])
    centres = {g: np.mean(rows, axis=0) for g, rows in points.items()}
    listed = []
    for k, s in enumerate(result.samples):
        if s not in compared:
            continue
        own = groups[s]
        distance = {g: float(np.linalg.norm(scaled[k] - c)) for g, c in centres.items()}
        nearest = min(distance, key=distance.get)
        if nearest != own and distance[nearest] < distance[own]:
            listed.append(BetweenGroups(s, own, nearest, distance[own], distance[nearest]))
    position = {s: i for i, s in enumerate(order)}
    return sorted(listed, key=lambda x: position.get(x.sample, len(position)))


def related_clusters(projected_why: dict[str, str]) -> dict[str, list[str]]:
    """The related clusters of the unrelated set (glossary: Related cluster), from its
    projected relatives: sample kept -> [sample kept, its relatives in VCF order]. A sample
    without relatives in the PCA is not a cluster."""
    clusters: dict[str, list[str]] = {}
    for relative, kept in projected_why.items():
        clusters.setdefault(kept, [kept]).append(relative)
    return clusters


@dataclass
class ClusterShare:
    """For one PC: the related cluster carrying the largest share of the PC's sum of squared
    scores. even_share is what the cluster would carry if every sample counted the same
    (its size divided by the number of PCA samples): a share far above it means the
    cluster (a family) drives that PC."""

    pc: int
    cluster: str  # the sample kept for the cluster
    size: int
    share: float
    even_share: float


def largest_cluster_share(
    pca: PcaResult, clusters: dict[str, list[str]], n_pcs: int = 4
) -> list[ClusterShare]:
    """Per PC (PC1 to n_pcs), the related cluster with the largest share of the sum of
    squared scores over the PCA samples (descriptive; ticket 23, after the scientific
    review, DECISION, director, 2026-11-24: shown without a threshold). Empty without
    clusters."""
    in_pca = pca.samples[: pca.n_individuals]
    rows = []
    for k in range(min(n_pcs, pca.coordinates.shape[1])):
        squares = pca.coordinates[: pca.n_individuals, k] ** 2
        total = float(squares.sum())
        best = None
        for kept, members in clusters.items():
            present = [in_pca.index(s) for s in members if s in in_pca]
            if len(present) < 2 or total == 0:
                continue
            share = float(squares[present].sum()) / total
            if best is None or share > best.share:
                best = ClusterShare(k + 1, kept, len(present), share, len(present) / len(in_pca))
        if best is not None:
            rows.append(best)
    return rows
