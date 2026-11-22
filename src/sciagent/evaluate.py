"""The eval runner (spec: Eval scoring; seam 3; tickets 11 and 12).

For every case (a set of planted errors) and every seed: simulate a dataset with those
errors, run the QC on it, and score each planted error against the truth file. The same
seeds without planted errors give the clean datasets, on which every flag is a false
positive. Writes a summary (Markdown and JSON) with provenance.

Scoring (DECISION G-Q15): a planted error is
- caught when the check expected for that error type flags the planted sample(s);
- caught for another reason when only other checks flag them;
- missed otherwise.
Each dataset is run independently, so datasets can run in parallel (workers > 1).
"""

import json
import os
import platform
import tomllib
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, dataclass, field
from importlib import metadata
from pathlib import Path

from sciagent.errors import QcInputError
from sciagent.plantederrors import PLANTED_TYPES
from sciagent.plink import find_plink2, plink2_version
from sciagent.provenance import git_state, now, sha256
from sciagent.qc import run_qc
from sciagent.simulate import simulate

EVAL_KEYS = {"sim_config", "qc_config", "seeds", "work_dir", "results_dir", "workers"}


@dataclass
class CaseResult:
    """How often one case's planted errors were caught, over all its datasets (seeds)."""

    name: str
    datasets: int = 0
    caught: int = 0
    other_reason: int = 0
    missed: int = 0
    details: list[dict] = field(default_factory=list)  # one entry per planted error

    @property
    def catch_rate(self) -> float:
        scored = self.caught + self.other_reason + self.missed
        return self.caught / scored if scored else float("nan")


@dataclass
class CleanResult:
    """Flags raised on clean datasets (no planted errors): all are false positives.

    findings: sample-sheet findings, sample flags and pair findings.
    needs_review: pair flags of kind "needs review".
    flags: every flag, with its seed, so each can be inspected.
    """

    datasets: int = 0
    findings: int = 0
    needs_review: int = 0
    flags: list[dict] = field(default_factory=list)


@dataclass
class EvalResult:
    cases: list[CaseResult]
    clean: CleanResult
    summary_md: Path
    summary_json: Path


def load_eval_config(path: Path) -> dict:
    """Read and check the eval config: an [eval] section and one [[case]] per case."""
    try:
        with Path(path).open("rb") as handle:
            raw = tomllib.load(handle)
    except (OSError, tomllib.TOMLDecodeError) as error:
        raise QcInputError(f"eval config {path} cannot be read: {error}") from None
    settings = raw.get("eval", {})
    missing, unknown = sorted(EVAL_KEYS - set(settings)), sorted(set(settings) - EVAL_KEYS)
    if missing or unknown:
        raise QcInputError(
            f"eval config {path}: missing {missing or 'none'}, unknown {unknown or 'none'}"
        )
    seeds = settings["seeds"]
    if not seeds or not all(isinstance(s, int) and not isinstance(s, bool) for s in seeds):
        raise QcInputError(f"eval config {path}: seeds must be a non-empty list of whole numbers")
    cases = raw.get("case", [])
    for case in cases:
        if set(case) != {"name", "planted"} or not isinstance(case["planted"], dict):
            raise QcInputError(
                f"eval config {path}: each [[case]] needs a name and a planted table"
            )
        unknown_errors = sorted(set(case["planted"]) - set(PLANTED_TYPES))
        if unknown_errors:
            raise QcInputError(
                f"eval config {path}: case '{case['name']}' plants unknown errors "
                f"{unknown_errors}; "
                f"known: {sorted(PLANTED_TYPES)}"
            )
    return {**settings, "cases": cases, "path": Path(path)}


def _toml_value(value) -> str:
    """A Python value as TOML text (booleans, numbers, strings and lists of those)."""
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, str):
        return json.dumps(value)  # a JSON string is also a valid TOML string
    if isinstance(value, list):
        return "[" + ", ".join(_toml_value(v) for v in value) + "]"
    return repr(value)


def _write_sim_config(base: Path, planted: dict, path: Path) -> Path:
    """The base simulation config with its [planted_errors] replaced by `planted`."""
    with base.open("rb") as handle:
        simulation = tomllib.load(handle)["simulation"]
    lines = ["[simulation]"] + [f"{k} = {_toml_value(v)}" for k, v in simulation.items()]
    lines += ["", "[planted_errors]"] + [f"{k} = {_toml_value(v)}" for k, v in planted.items()]
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def _run_dataset(task: dict) -> dict:
    """Simulate one dataset and run the QC on it. Returns the planted errors (from the truth
    file) and every flag the QC raised, in a compact form for scoring."""
    folder = Path(task["folder"])
    sim_config = _write_sim_config(Path(task["sim_config"]), task["planted"], folder / "sim.toml")
    sim = simulate(sim_config, task["seed"], folder / "data")
    qc = run_qc(sim.vcf, sim.sample_sheet, Path(task["qc_config"]), folder / "qc")
    truth = json.loads(sim.truth.read_text(encoding="utf-8"))
    flags = [
        {
            "source": "sample sheet",
            "kind": "finding",
            "check": f.problem,
            "samples": [],
            "detail": f.detail,
        }
        for f in qc.sample_sheet.findings
    ]
    flags += [
        {
            "source": "sample",
            "kind": "finding",
            "check": f.check,
            "samples": [f.sample],
            "detail": "",
        }
        for f in qc.sample_checks.flags
    ]
    flags += [
        {
            "source": "pair",
            "kind": f.kind,
            "check": f.check,
            "samples": [s for s in (f.sample_a, f.sample_b) if s],
            "detail": "",
        }
        for f in qc.pair_checks.flags
    ]
    return {
        "case": task["case"],
        "seed": task["seed"],
        "planted": truth["planted_errors"],
        "flags": flags,
    }


def _involves(flag: dict, samples: set[str]) -> bool:
    """Does this flag concern any of the given samples?"""
    return bool(set(flag["samples"]) & samples) or any(s in flag["detail"] for s in samples)


def _score_duplicate(error: dict, flags: list[dict]) -> str:
    """Undeclared duplicate: the expected check is the 'duplicate' pair finding naming
    exactly the planted pair (spec scoring table)."""
    pair = set(error["samples"])
    if any(f["check"] == "duplicate" and set(f["samples"]) == pair for f in flags):
        return "caught"
    return "other reason" if any(_involves(f, pair) for f in flags) else "missed"


# The expected check per planted error type (spec: Eval scoring). Ticket 12 adds the rest.
SCORERS = {"undeclared duplicate": _score_duplicate}


def _score(outcomes: list[dict], cases: list[dict]) -> tuple[list[CaseResult], CleanResult]:
    results = {c["name"]: CaseResult(c["name"]) for c in cases}
    clean = CleanResult()
    for outcome in sorted(outcomes, key=lambda o: (o["case"] or "", o["seed"])):
        if outcome["case"] is None:  # a clean dataset: every flag is a false positive
            clean.datasets += 1
            for flag in outcome["flags"]:
                if flag["kind"] == "needs review":
                    clean.needs_review += 1
                else:
                    clean.findings += 1
                clean.flags.append({"seed": outcome["seed"], **flag})
            continue
        case = results[outcome["case"]]
        case.datasets += 1
        for error in outcome["planted"]:
            scorer = SCORERS.get(error["type"])
            if scorer is None:
                raise QcInputError(f"no scoring rule for planted error type '{error['type']}' yet")
            verdict = scorer(error, outcome["flags"])
            if verdict == "caught":
                case.caught += 1
            elif verdict == "other reason":
                case.other_reason += 1
            else:
                case.missed += 1
            case.details.append(
                {
                    "seed": outcome["seed"],
                    "type": error["type"],
                    "samples": error["samples"],
                    "verdict": verdict,
                }
            )
    return list(results.values()), clean


def _summary_md(cases: list[CaseResult], clean: CleanResult, provenance: dict) -> str:
    lines = [
        "# Eval summary",
        "",
        f"Seeds: {provenance['seeds']}. Each case: one simulated dataset per seed with the planted "
        "error(s), then the QC run. Scoring (DECISION G-Q15): caught = the expected check flags "
        "the planted sample(s); other reason = only other checks flag them; missed = neither.",
        "",
        "| Case | Datasets | Caught | Other reason | Missed | Catch rate |",
        "|---|---|---|---|---|---|",
    ]
    for c in cases:
        lines.append(
            f"| {c.name} | {c.datasets} | {c.caught} | {c.other_reason} | {c.missed} | "
            f"{c.catch_rate:.2f} |"
        )
    per = clean.datasets or 1
    lines += [
        "",
        "## False positives (clean datasets, no planted errors)",
        "",
        "| Clean datasets | Findings | Needs review | Findings per dataset "
        "| Needs review per dataset |",
        "|---|---|---|---|---|",
        f"| {clean.datasets} | {clean.findings} | {clean.needs_review} | "
        f"{clean.findings / per:.2f} | {clean.needs_review / per:.2f} |",
        "",
        "Provenance (configs with checksums, software versions, git commit) is in the JSON file "
        "with the same name.",
    ]
    return "\n".join(lines) + "\n"


def run_eval(eval_config: Path) -> EvalResult:
    """Run every case over every seed, plus clean datasets, and write the summary."""
    started = now()
    config = load_eval_config(Path(eval_config))
    work, results_dir = Path(config["work_dir"]), Path(config["results_dir"])
    plink2 = find_plink2()  # fail early if PLINK 2 is missing
    tasks = []
    for seed in config["seeds"]:
        tasks.append(
            {
                "case": None,
                "seed": seed,
                "planted": {},
                "folder": str(work / "clean" / f"seed{seed}"),
            }
        )
        for case in config["cases"]:
            folder = work / case["name"].replace(" ", "_") / f"seed{seed}"
            tasks.append(
                {
                    "case": case["name"],
                    "seed": seed,
                    "planted": case["planted"],
                    "folder": str(folder),
                }
            )
    for task in tasks:
        task |= {"sim_config": str(config["sim_config"]), "qc_config": str(config["qc_config"])}

    if config["workers"] > 1:
        # Many PLINK 2 runs at once: cap each one's memory (it reserves half the RAM by default).
        os.environ.setdefault("SCIAGENT_PLINK_MEMORY_MB", "700")
        with ProcessPoolExecutor(max_workers=config["workers"]) as pool:
            outcomes = list(pool.map(_run_dataset, tasks))
    else:
        outcomes = [_run_dataset(task) for task in tasks]

    cases, clean = _score(outcomes, config["cases"])
    provenance = {
        "seeds": config["seeds"],
        "configs": {
            role: {"path": str(Path(p).resolve()), "sha256": sha256(Path(p))}
            for role, p in (
                ("eval", config["path"]),
                ("simulation", config["sim_config"]),
                ("qc", config["qc_config"]),
            )
        },
        "software": {
            "python": platform.python_version(),
            "packages": {n: metadata.version(n) for n in ("sciagent", "numpy", "msprime", "tskit")},
            "plink2": plink2_version(plink2),
        },
        "git": git_state(),
        "started": started,
        "finished": now(),
    }
    results_dir.mkdir(parents=True, exist_ok=True)
    stem = f"{config['path'].stem}_{started[:10]}"
    summary_md, summary_json = results_dir / f"{stem}.md", results_dir / f"{stem}.json"
    summary_md.write_text(_summary_md(cases, clean, provenance), encoding="utf-8")
    record = {
        "cases": [{**asdict(c), "catch_rate": c.catch_rate} for c in cases],
        "clean": asdict(clean),
        "provenance": provenance,
    }
    summary_json.write_text(json.dumps(record, indent=2), encoding="utf-8")
    return EvalResult(cases, clean, summary_md, summary_json)
