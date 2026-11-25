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
    runs = [("absolute (T11 = -0.05)", result["baseline"])]
    runs += [(f"relative, k = {v['value']:g}", v) for v in result["variants"]]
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
