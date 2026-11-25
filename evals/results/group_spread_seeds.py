"""How reliably does the group spread show substructure (ticket 26)? Measurement only.

The design of the planted-error test in tests/test_group_spread.py, over seeds 20 to 29: group s
is two subpopulations under one label (s1-s10 from A, s11-s20 from B; allele frequencies drift
sd 0.15 from a common base), group u is 20 samples of the base population. Per seed, the QC run
(test config: T13 = T17 = 1, default T18 = 3) gives each group's centre, scaled MAD and number
below T11, as in section 7 of the report. Prints a Markdown table.

Usage (from the repository root):
    .venv/Scripts/python evals/results/group_spread_seeds.py > evals/results/group_spread_seeds.md
"""

import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "tests"))
from conftest import QC_TEST_CONFIG, write_dataset  # noqa: E402 (the tests' dataset writer)

from sciagent.qc import run_qc  # noqa: E402

N_SITES = 2000
SEEDS = range(20, 30)


def dataset(folder: Path, seed: int):
    """Groups s (two subpopulations), u (one population) and t (4 samples, below T12)."""
    rng = np.random.default_rng(seed)
    p = rng.uniform(0.2, 0.8, N_SITES)
    pa = np.clip(p + rng.normal(0, 0.15, N_SITES), 0.02, 0.98)
    pb = np.clip(p + rng.normal(0, 0.15, N_SITES), 0.02, 0.98)
    genotypes = np.column_stack(
        [
            rng.binomial(2, pa[:, None], (N_SITES, 10)),
            rng.binomial(2, pb[:, None], (N_SITES, 10)),
            rng.binomial(2, p[:, None], (N_SITES, 20)),
            rng.binomial(2, p[:, None], (N_SITES, 4)),
        ]
    )
    chroms = [f"c{i}" for i in range(N_SITES)]
    return write_dataset(folder, [("s", 20), ("u", 20), ("t", 4)], genotypes, chroms=chroms)


def main() -> None:
    commit = subprocess.run(
        ["git", "rev-parse", "--short", "HEAD"], capture_output=True, text=True, cwd=REPO
    ).stdout.strip()
    print(f"Group spread over seeds {SEEDS.start} to {SEEDS.stop - 1} (git commit {commit}).")
    print()
    print("| Seed | s centre | s scaled MAD | s below T11 | u centre | u scaled MAD | u below T11 "
          "| MAD ratio s/u |")  # fmt: skip
    print("|---|---|---|---|---|---|---|---|")
    for seed in SEEDS:
        folder = Path(tempfile.mkdtemp())
        vcf, sheet = dataset(folder, seed)
        result = run_qc(vcf, sheet, QC_TEST_CONFIG, folder / "out", pca=False, pdf=False)
        s, u = result.pair_checks.group_spread["s"], result.pair_checks.group_spread["u"]
        print(
            f"| {seed} | {s.centre:.3f} | {s.scaled_mad:.4f} | {s.n_below_t11} of {s.n_samples} | "
            f"{u.centre:.3f} | {u.scaled_mad:.4f} | {u.n_below_t11} of {u.n_samples} | "
            f"{s.scaled_mad / u.scaled_mad:.2f} |"
        )


if __name__ == "__main__":
    main()
