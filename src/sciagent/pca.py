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
"""

from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from sciagent.guards import too_few_sites
from sciagent.plink import PlinkError, run_plink2, write_keep_file

MAX_PCS = 10  # PLINK 2's default number of PCs (DECISION, director, 2026-11-23)
PLINK_MIN_LD_SAMPLES = 50  # below this PLINK 2 refuses LD estimates without --bad-ld (tested)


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

    def record(self) -> dict:
        """The PCA's settings and outcome for the provenance record (not the coordinates)."""
        return {
            "status": self.status,
            "warning": self.warning,
            "n_individuals": self.n_individuals,
            "n_sites_before": self.n_sites_before,
            "n_sites_pruned": self.n_sites_pruned,
            "eigenvalues": self.eigenvalues,
            "variance_share": self.variance_share,
            "commands": self.commands,
        }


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
    plink_vcf: Path, samples: list[str], thresholds: dict, work_dir: Path, result: PcaResult
) -> None:
    """The PLINK 2 steps of the PCA (frequencies, LD pruning, PCA, relationship matrix),
    filling in `result`. Raises PlinkError when PLINK 2 fails."""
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
    prune_args = [*with_freq, "--indep-pairwise", *ld] + (["--bad-ld"] if small else [])
    pruned = plink("pca_prune", prune_args).with_suffix(".prune.in")
    n_kept = len(pruned.read_text(encoding="utf-8").split())
    result.n_sites_pruned = n_kept
    minimum = thresholds["min_retained_sites"]
    if n_kept < minimum:
        not_assessed(
            result,
            f"too few sites to assess after LD pruning ({n_kept} kept, minimum {minimum}, T13)",
        )
        return

    # 3. The PCA, and the relationship matrix for its trace (the total variance). There are
    # at most as many PCs as individuals minus 1, and as sites kept minus 1.
    n_pcs = min(MAX_PCS, len(samples) - 1, n_kept - 1)
    if n_pcs < 2:
        not_assessed(result, f"too few sites after LD pruning for two PCs ({n_kept} kept)")
        return
    extract = ["--extract", str(pruned)]
    pca_out = plink("pca", [*with_freq, *extract, "--pca", str(n_pcs)])
    rel_out = plink("pca_rel", [*with_freq, *extract, "--make-rel", "square"])

    result.samples, result.coordinates = _read_eigenvec(pca_out.with_suffix(".eigenvec"))
    eigenval = pca_out.with_suffix(".eigenval").read_text(encoding="utf-8")
    result.eigenvalues = [float(x) for x in eigenval.split()]
    trace = float(np.trace(np.loadtxt(rel_out.with_suffix(".rel"))))
    result.variance_share = [value / trace for value in result.eigenvalues]


def _read_eigenvec(path: Path) -> tuple[list[str], np.ndarray]:
    """PLINK 2's .eigenvec file: the sample names and their PC scores (samples x PCs)."""
    lines = path.read_text(encoding="utf-8").splitlines()
    header = lines[0].lstrip("#").split()
    first_pc = header.index("PC1")
    iid = header.index("IID")
    rows = [line.split() for line in lines[1:] if line.strip()]
    samples = [row[iid] for row in rows]
    return samples, np.array([[float(v) for v in row[first_pc:]] for row in rows])
