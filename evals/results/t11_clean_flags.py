"""Count the false-positive flags on clean data per check and per rule, and the clean samples
with an extreme kinship pattern flag per sampling group, from a T11 rule comparison result
(ticket 24). Reads the result JSON; prints a Markdown table. Measurement only.

Usage: .venv/Scripts/python evals/results/t11_clean_flags.py evals/results/t11_rule_<time>.json
"""

import json
import sys
from collections import Counter
from pathlib import Path

PATTERN = "extreme kinship pattern"


def group_of(sample: str) -> str:
    """The sampling group in a simulated sample name (group1_05_L1 -> group1)."""
    return sample.split("_")[0]


def main(path: Path) -> None:
    result = json.loads(path.read_text(encoding="utf-8"))

    # Until ticket 26 the baseline was the absolute rule; since then it is k = 3 and the
    # absolute rule is the variant T18 = 0. The result file does not record the baseline's
    # rule, so the baseline is named as such (see the run's eval config and commit).
    def rule(k: float) -> str:
        return "absolute (T11)" if k == 0 else f"relative, k = {k:g}"

    runs = [("baseline (the eval's QC config at run time)", result["baseline"])]
    runs += [(rule(v["value"]), v) for v in result["variants"]]
    print(f"Source: `{path.as_posix()}` (git commit {result['provenance']['git']['commit'][:7]})")
    print()
    print(
        "| Rule | Clean samples | Extreme kinship pattern flags | Samples per group | Other flags |"
    )
    print("|---|---|---|---|---|")
    for name, run in runs:
        flags = run["clean"]["flags"]
        pattern = [f for f in flags if f["check"] == PATTERN]
        samples = {(f["seed"], s) for f in pattern for s in f["samples"]}
        per_group = Counter(group_of(s) for _, s in samples)
        groups = ", ".join(f"{g} {n}" for g, n in sorted(per_group.items())) or "-"
        print(
            f"| {name} | {run['clean']['samples']} | {len(pattern)} | {groups} | "
            f"{len(flags) - len(pattern)} |"
        )


if __name__ == "__main__":
    main(Path(sys.argv[1]))
