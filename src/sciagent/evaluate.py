"""The eval runner (spec: Eval scoring; seam 3; tickets 11 and 12).

For every case (a set of planted errors) and every seed: simulate a dataset with those
errors, run the QC on it, and score each planted error against the truth file. The same
seeds without planted errors give the clean datasets, whose flags are false positives
unless the truth explains them. Writes a summary (Markdown and JSON) with provenance.

Scoring (DECISION G-Q15): a planted error is
- caught when the check expected for that error type flags the planted sample(s);
- caught for another reason when only other checks flag them;
- missed otherwise.
Each dataset is run independently, so datasets can run in parallel (workers > 1).
"""

import json
import os
import platform
import re
import shutil
import tomllib
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, dataclass, field
from importlib import metadata
from pathlib import Path

from sciagent.config import load_config
from sciagent.errors import QcInputError
from sciagent.guards import too_few_sites
from sciagent.pca import between_groups_compared
from sciagent.plantederrors import PLANTED_TYPES
from sciagent.plink import find_plink2, plink2_version
from sciagent.provenance import git_state, now, sha256
from sciagent.qc import run_qc
from sciagent.simulate import SimResult, simulate
from sciagent.textfiles import write_text_lf

EVAL_KEYS = {"sim_config", "qc_config", "seeds", "work_dir", "results_dir", "workers"}
PATH_KEYS = ("sim_config", "qc_config", "work_dir", "results_dir")
# Each PLINK 2 run reserves half the RAM by default; with several datasets at once, each
# worker caps it (an engineering setting, not an analytical one; PLINK 2's minimum is 640).
WORKER_PLINK_MEMORY_MB = "700"


@dataclass
class CaseResult:
    """How often one case's planted errors were caught, over all its datasets (seeds)."""

    name: str
    datasets: int = 0
    caught: int = 0
    other_reason: int = 0
    missed: int = 0
    # The checks could not run (too few retained sites, T13): counted in the denominator,
    # so a run that could assess nothing cannot look perfect (DECISION, director, 2026-11-22).
    not_assessed: int = 0
    details: list[dict] = field(default_factory=list)  # one entry per planted error

    @property
    def catch_rate(self) -> float | None:
        """Share of planted errors caught by the expected check; None if none was scored."""
        scored = self.caught + self.other_reason + self.missed + self.not_assessed
        return self.caught / scored if scored else None


@dataclass
class CleanResult:
    """Flags raised on clean datasets (no planted errors).

    findings / needs_review: false-positive flags by kind (sample-sheet findings, sample
        flags and pair findings / pair flags of kind "needs review").
    samples / flagged_samples: samples in all clean datasets, and how many of them have at
        least one false-positive flag (a sample with two flags counts once).
    not_assessed_samples: samples in clean datasets where the sample and pair checks could
        not run (too few retained sites, T13), so a share of 0 cannot hide them.
    explained: flags the truth explains (not false positives), listed for inspection.
    flags: every false-positive flag with its seed.
    """

    datasets: int = 0
    findings: int = 0
    needs_review: int = 0
    samples: int = 0
    flagged_samples: int = 0
    not_assessed_samples: int = 0  # in datasets where the checks could not run (T13)
    explained: list[dict] = field(default_factory=list)
    flags: list[dict] = field(default_factory=list)


@dataclass
class PcaListingRow:
    """How many samples of one row the PCA lists between groups (ticket 26; descriptive,
    not a swap check: DECISION, director, 2026-11-25).

    samples: the swapped samples of this row (or every sample of the clean datasets).
    listed / not_listed: compared by the PCA on unrelated individuals, and in its
        "samples between groups" list or not.
    not_in_pca: not compared (left out of the PCA, for example a replicate or a sample
        above T6, or the PCA was not assessed).
    missed_by_swap_checks: swapped samples no swap check caught (None for the clean row);
    missed_and_listed: of those, the ones the PCA lists between groups.
    swap_checks_not_assessed: swapped samples in datasets where the sample and pair checks
        could not run (T13), as 'not assessed' in the catch-rate rows: not counted as missed.
    """

    name: str
    samples: int = 0
    listed: int = 0
    not_listed: int = 0
    not_in_pca: int = 0
    missed_by_swap_checks: int | None = 0
    missed_and_listed: int | None = 0
    swap_checks_not_assessed: int | None = 0


@dataclass
class EvalResult:
    """The scored cases, the clean-data false positives and the summary files, and the
    PCA listing (empty when no case runs the PCA; ticket 26)."""

    cases: list[CaseResult]
    clean: CleanResult
    summary_md: Path
    summary_json: Path
    pca_listing: list[PcaListingRow] = field(default_factory=list)


def _folder_name(name: str) -> str:
    """A case name as a safe folder name: letters, digits and underscores only."""
    return re.sub(r"[^A-Za-z0-9]+", "_", name).strip("_") or "case"


CLEAN_FOLDER = "clean"  # the clean datasets' folder in work_dir; no case may use it


def _in_raw_data(path: Path) -> bool:
    """Is this path inside a `data/raw/` folder (ignoring case, as Windows does)?"""
    parts = [p.lower() for p in Path(path).resolve().parts]
    return any(a == "data" and b == "raw" for a, b in zip(parts, parts[1:], strict=False))


def check_work_dir(work_dir: Path, cases: list[dict], config_path: Path) -> None:
    """Refuse a work folder that is, or whose dataset folders are, inside `data/raw/`: each
    run clears its own dataset folders (DECISION, director, 2026-11-23), and raw data is
    read-only (CLAUDE.md rule 7)."""
    folders = [CLEAN_FOLDER] + [_folder_name(case["name"]) for case in cases]
    for path in [Path(work_dir)] + [Path(work_dir) / name for name in folders]:
        if _in_raw_data(path):
            raise QcInputError(
                f"config {config_path}: work_dir {work_dir} puts dataset folders in "
                f"data/raw/ ({path}), which is read-only; use a folder in data/intermediate/"
            )


def clear_dataset_folders(tasks: list[dict]) -> None:
    """Remove the dataset folders of this run (`<work_dir>/<case>/seed<N>`), with the QC
    runs of the last run in them, before any dataset is made. `run_qc` never overwrites a
    report, so without this the work folder grows with every run (DECISION, director,
    2026-11-23). Clearing all of them first means an interrupted run never leaves old and
    new datasets mixed. Only these folders are removed, never `work_dir` itself or anything
    else in it (`check_work_dir` has already refused `data/raw/`)."""
    for task in tasks:
        folder = Path(task["folder"])
        if folder.exists():
            shutil.rmtree(folder)


def load_eval_config(path: Path) -> dict:
    """Read and check the eval config before any work starts: an [eval] section and one
    [[case]] per case, with existing simulation and QC configs."""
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
    for key in PATH_KEYS:
        if not isinstance(settings[key], str) or not settings[key]:
            raise QcInputError(f"eval config {path}: {key} must be a path (text)")
    workers = settings["workers"]
    if isinstance(workers, bool) or not isinstance(workers, int) or workers < 1:
        raise QcInputError(f"eval config {path}: workers must be a whole number of 1 or more")
    seeds = settings["seeds"]
    if not seeds or not all(isinstance(s, int) and not isinstance(s, bool) for s in seeds):
        raise QcInputError(f"eval config {path}: seeds must be a non-empty list of whole numbers")
    if len(set(seeds)) != len(seeds):
        raise QcInputError(f"eval config {path}: a seed is listed more than once")

    cases = raw.get("case", [])
    names = []
    for case in cases:
        # Ticket 26: a case may run the PCA (pca = true), for the descriptive listing.
        if "pca" in case and not isinstance(case["pca"], bool):
            raise QcInputError(
                f"eval config {path}: case '{case.get('name')}': pca must be true or false"
            )
        keys = set(case) - {"pca"}
        if keys != {"name", "planted"} or not isinstance(case["planted"], dict):
            raise QcInputError(
                f"eval config {path}: each [[case]] needs a name and a planted table"
            )
        if not isinstance(case["name"], str) or not case["name"]:
            raise QcInputError(f"eval config {path}: a case name must be text")
        unknown_errors = sorted(set(case["planted"]) - set(PLANTED_TYPES))
        if unknown_errors:
            raise QcInputError(
                f"eval config {path}: case '{case['name']}' plants unknown errors "
                f"{unknown_errors}; known: {sorted(PLANTED_TYPES)}"
            )
        # Lower case: on Windows, folder names that differ only in case are the same folder.
        names.append(_folder_name(case["name"]).lower())
    if CLEAN_FOLDER in names:
        raise QcInputError(
            f"eval config {path}: a case name may not be '{CLEAN_FOLDER}' (as a folder): "
            "that folder holds the clean datasets"
        )
    if len(set(names)) != len(names):
        raise QcInputError(
            f"eval config {path}: a case name (or its folder) is used more than once"
        )

    # The simulation and QC configs must exist and be readable before any dataset is made.
    sim_config, qc_config = Path(settings["sim_config"]), Path(settings["qc_config"])
    try:
        with sim_config.open("rb") as handle:
            has_simulation = "simulation" in tomllib.load(handle)
    except (OSError, tomllib.TOMLDecodeError) as error:
        raise QcInputError(f"simulation config {sim_config} cannot be read: {error}") from None
    if not has_simulation:
        raise QcInputError(f"simulation config {sim_config} has no [simulation] section")
    load_config(qc_config)  # raises QcInputError with the problem
    check_work_dir(Path(settings["work_dir"]), cases, Path(path))
    return {**settings, "cases": cases, "path": Path(path)}


def toml_value(value: bool | int | float | str | list) -> str:
    """A Python value as TOML text (booleans, numbers, strings and lists of those)."""
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, str):
        return json.dumps(value)  # a JSON string is also a valid TOML string
    if isinstance(value, list):
        return "[" + ", ".join(toml_value(v) for v in value) + "]"
    if isinstance(value, int | float):
        return repr(value)
    raise QcInputError(f"cannot write {value!r} to a simulation config")


def _write_sim_config(base: Path, planted: dict, path: Path) -> Path:
    """The base simulation config with its [planted_errors] replaced by `planted`."""
    with base.open("rb") as handle:
        simulation = tomllib.load(handle)["simulation"]
    lines = ["[simulation]"] + [f"{k} = {toml_value(v)}" for k, v in simulation.items()]
    lines += ["", "[planted_errors]"] + [f"{k} = {toml_value(v)}" for k, v in planted.items()]
    path.parent.mkdir(parents=True, exist_ok=True)
    write_text_lf(path, "\n".join(lines) + "\n")
    return path


def _explained_by_truth(flag: dict, truth: dict) -> bool:
    """Does the truth explain this flag, so that it is not a false positive (spec: Eval
    scoring)? A duplicate finding for two samples of one true individual, or a
    cross-group relatives flag for a pair that is truly related."""
    individual = {s["sample_id"]: s["individual_id"] for s in truth["samples"]}
    people = [individual.get(s) for s in flag["samples"]]
    if flag["check"] == "duplicate" and len(people) == 2:
        return people[0] is not None and people[0] == people[1]
    if flag["check"] == "relatives across sampling groups" and len(people) == 2:
        related = {frozenset((r["a"], r["b"])) for r in truth["relationships"]}
        return frozenset(people) in related
    return False


def simulate_dataset(task: dict) -> SimResult:
    """Simulate one dataset with the task's planted errors into the task's folder (cleared
    beforehand by `clear_dataset_folders`)."""
    folder = Path(task["folder"])
    sim_config = _write_sim_config(Path(task["sim_config"]), task["planted"], folder / "sim.toml")
    return simulate(sim_config, task["seed"], folder / "data")


def check_dataset(sim: SimResult, qc_config: Path, out_dir: Path, pca: bool = False) -> dict:
    """Run the QC on a simulated dataset. Returns the planted errors (read fresh from the
    truth file), the number of samples and every flag the QC raised, in a compact form,
    and with pca=True the PCA's between-groups list (see _pca_outcome)."""
    # The PCA and the PDF report are not scored: off in the eval (DECISION, director,
    # 2026-11-23), unless a case asks for the PCA's listing (DECISION, director,
    # 2026-11-25, ticket 26: descriptive, never a catch rate).
    qc = run_qc(sim.vcf, sim.sample_sheet, qc_config, out_dir, pca=pca, pdf=False)
    checks_assessed = too_few_sites(qc.variant_qc.n_retained, load_config(qc_config)) is None
    truth = json.loads(sim.truth.read_text(encoding="utf-8"))
    flags = [
        {"source": "sample sheet", "kind": "finding", "check": f.problem, "samples": f.samples}
        for f in qc.sample_sheet.findings
    ]
    flags += [
        {"source": "sample", "kind": "finding", "check": f.check, "samples": [f.sample]}
        for f in qc.sample_checks.flags
    ]
    flags += [
        {
            "source": "pair",
            "kind": f.kind,
            "check": f.check,
            "samples": [s for s in (f.sample_a, f.sample_b) if s],
        }
        for f in qc.pair_checks.flags
    ]
    for flag in flags:
        flag["explained"] = _explained_by_truth(flag, truth)
    planted = truth["planted_errors"]
    for error in planted:  # paralog sites: which filter removed each planted site
        if "site_rows" in error:
            error["removed_by"] = [qc.variant_qc.removed_by[row] for row in error["site_rows"]]
    return {
        "planted": planted,
        "samples": len(qc.sample_missingness),
        "flags": flags,
        "checks_assessed": checks_assessed,
        "pca": _pca_outcome(qc.pca) if pca else None,
    }


def _pca_outcome(result) -> dict:
    """The PCA on unrelated individuals in compact form: its status, the samples it
    compared (its own samples and projected relatives whose group has a centre) and those
    it lists between groups. A PCA that was not assessed compares nothing."""
    unrelated = result.unrelated if result is not None else None
    if result is None or result.status != "assessed" or unrelated is None:
        status = result.status if result is not None else "not run"
        return {"status": status, "compared": [], "listed": []}
    if unrelated.status != "assessed":
        return {"status": unrelated.status, "compared": [], "listed": []}
    return {
        "status": "assessed",
        "compared": between_groups_compared(unrelated, result.groups),
        "listed": [b.sample for b in unrelated.between_groups],
    }


def _run_dataset(task: dict) -> dict:
    """Simulate one dataset and run the QC on it (one eval task)."""
    sim = simulate_dataset(task)
    outcome = check_dataset(
        sim, Path(task["qc_config"]), Path(task["folder"]) / "qc", pca=task.get("pca", False)
    )
    return {"case": task["case"], "seed": task["seed"], **outcome}


def _involves(flag: dict, samples: set[str]) -> bool:
    """Does this flag concern any of the given samples (by sample ID, as data)?"""
    return bool(set(flag["samples"]) & samples)


def _verdict(sample_flags: list[dict], expected: set[str]) -> str:
    """caught if a flag of an expected check is among them, other reason if any other
    flag is, missed if none."""
    if any(f["check"] in expected for f in sample_flags):
        return "caught"
    return "other reason" if sample_flags else "missed"


def _flags_on(flags: list[dict], samples: set[str]) -> list[dict]:
    return [f for f in flags if _involves(f, samples)]


# Each scorer returns one (row suffix, verdict) per scored item. The suffix splits a case
# into rows, for example " (linked)" or ": vcf_only"; "" keeps the case name as the row.


def _score_duplicate(error: dict, flags: list[dict]) -> list[tuple[str, str]]:
    """Undeclared duplicate: the 'duplicate' pair finding naming exactly the planted pair."""
    pair = set(error["samples"])
    if any(f["check"] == "duplicate" and set(f["samples"]) == pair for f in flags):
        return [("", "caught")]
    return [("", "other reason" if _flags_on(flags, pair) else "missed")]


# The checks that signal a sample swap (DECISION, director, 2026-11-22, extending the spec's
# scoring table): a replicate discordance or a duplicate finding (through a replicate of the
# swapped DNA), relatives across sampling groups, and the extreme kinship pattern (DNA from
# another population has negative kinship to its labelled group).
SWAP_CHECKS = {
    "replicate discordance",
    "duplicate",
    "relatives across sampling groups",
    "extreme kinship pattern",
}


def _link(error: dict, sample: str) -> str:
    """'linked' if the DNA now in this sample's column can be linked to its true group."""
    return "linked" if error["linked_to_true_group"][sample] else "unlinked"


def _score_swap_between(error: dict, flags: list[dict]) -> list[tuple[str, str]]:
    """Swap between groups, per swapped sample: a swap check (SWAP_CHECKS) on that sample.
    Split by whether its DNA can be linked back to its true group (DECISION, director,
    2026-11-20)."""
    return [
        (f" ({_link(error, s)})", _verdict(_flags_on(flags, {s}), SWAP_CHECKS), [s])
        for s in error["samples"]
    ]


# The sub-row of the within-group swap, the control (expected catch rate about 0).
CONTROL_SUFFIX = " (control, "


def _score_swap_within(error: dict, flags: list[dict]) -> list[tuple[str, str]]:
    """Swap within a group: the control. Scored with the same swap checks and split by link
    (DECISION, director, 2026-11-22): without a replicate or relative it should not be
    detectable (expected about 0); through a replicate it can be."""
    return [
        (f"{CONTROL_SUFFIX}{_link(error, s)})", _verdict(_flags_on(flags, {s}), SWAP_CHECKS), [s])
        for s in error["samples"]
    ]


def _score_sample_check(check: str):
    """A scorer for errors caught by a sample flag: contamination -> heterozygosity,
    low depth -> missingness (spec scoring table)."""

    def score(error: dict, flags: list[dict]) -> list[tuple[str, str]]:
        sample = error["samples"][0]
        return [("", _verdict(_flags_on(flags, {sample}), {check}))]

    return score


SHEET_FINDING_FOR = {
    "vcf_only": "in VCF, not in sample sheet",
    "sheet_only": "in sample sheet, not in VCF",
    "empty_id": "empty sample_id",
    "duplicated_id": "duplicated sample_id",
    "unknown_group": "unknown sampling group",
}


def _score_sheet_error(error: dict, flags: list[dict]) -> list[tuple[str, str]]:
    """Sample-sheet error: its matching sheet finding. ASSUMPTION: an empty sample_id names
    no sample, so for that error any 'empty sample_id' finding counts (only one is planted
    per dataset, and clean datasets never show one)."""
    kind = error["type"].split(": ", 1)[1]
    problem, sample = SHEET_FINDING_FOR[kind], error["samples"][0]
    for f in flags:
        if f["check"] == problem and (kind == "empty_id" or sample in f["samples"]):
            return [(f": {kind}", "caught")]
    return [(f": {kind}", "other reason" if _flags_on(flags, {sample}) else "missed")]


def _score_paralogs(error: dict, flags: list[dict]) -> list[tuple[str, str]]:
    """Paralog sites, per planted site: caught if removed by heterozygote excess (T5) or
    maximum mean depth (T2) (spec: the share of planted paralog sites removed by T2 or T5).
    ASSUMPTION: a site removed by another filter (call rate, MAF) counts as 'other reason',
    and a kept site as 'missed'."""
    expected = {"heterozygote excess", "maximum mean depth"}
    return [
        ("", "caught" if reason in expected else ("other reason" if reason else "missed"))
        for reason in error["removed_by"]
    ]


# The scorer per planted error type (spec: Eval scoring).
SCORERS = {
    "undeclared duplicate": _score_duplicate,
    "swap between groups": _score_swap_between,
    "swap within group": _score_swap_within,
    "contamination": _score_sample_check("heterozygosity"),
    "low depth": _score_sample_check("missingness"),
    "paralog sites": _score_paralogs,
}


# Planted errors scored from the sample-sheet or variant QC, which run however few sites
# remain; every other type needs the sample or pair checks (ticket 14).
def _needs_sample_or_pair_checks(error_type: str) -> bool:
    """Is this planted error type caught only by the sample or pair checks (so it cannot be
    scored when they could not run, T13)?"""
    return not error_type.startswith("sheet error: ") and error_type != "paralog sites"


def _scorer_for(error_type: str):
    if error_type.startswith("sheet error: "):
        return _score_sheet_error
    scorer = SCORERS.get(error_type)
    if scorer is None:
        raise QcInputError(f"no scoring rule for planted error type '{error_type}'")
    return scorer


def score_outcomes(outcomes: list[dict], cases: list[dict]) -> tuple[list[CaseResult], CleanResult]:
    """Score every planted error of every case, and count the clean-data false positives."""
    # One row per (case, sub-row suffix); suffix "" is the case's own row.
    results: dict[tuple[str, str], CaseResult] = {
        (c["name"], ""): CaseResult(c["name"]) for c in cases
    }
    clean = CleanResult()
    for outcome in sorted(outcomes, key=lambda o: (o["case"] or "", o["seed"])):
        if outcome["case"] is None:  # a clean dataset: no planted errors
            clean.datasets += 1
            clean.samples += outcome["samples"]
            if not outcome["checks_assessed"]:
                clean.not_assessed_samples += outcome["samples"]
            flagged = set()
            for flag in outcome["flags"]:
                entry = {"seed": outcome["seed"], **flag}
                if flag["explained"]:
                    clean.explained.append(entry)
                    continue
                clean.flags.append(entry)
                if flag["kind"] == "needs review":
                    clean.needs_review += 1
                else:
                    clean.findings += 1
                flagged.update(flag["samples"])
            clean.flagged_samples += len(flagged)
            continue
        rows_in_dataset = set()
        for error in outcome["planted"]:
            # Count the verdicts per row (the case, or case and sub-row such as "(linked)").
            per_row: dict[str, dict[str, int]] = {}
            scored_samples: dict[str, list[str]] = {}
            unassessable = not outcome["checks_assessed"] and (
                _needs_sample_or_pair_checks(error["type"])
            )
            for item in _scorer_for(error["type"])(error, outcome["flags"]):
                # Only a miss becomes "not assessed": an "other reason" from a check that
                # did run (a sample-sheet finding) is kept.
                suffix, verdict = item[0], item[1]
                if unassessable and verdict == "missed":
                    verdict = "not assessed"
                counts = per_row.setdefault(
                    suffix, {"caught": 0, "other reason": 0, "missed": 0, "not assessed": 0}
                )
                counts[verdict] += 1
                # A per-sample scorer names the sample it scored; others score all of them.
                scored_samples.setdefault(suffix, []).extend(item[2] if len(item) > 2 else [])
            for suffix, counts in per_row.items():
                key = (outcome["case"], suffix)
                row = results.setdefault(key, CaseResult(outcome["case"] + suffix))
                rows_in_dataset.add(key)
                row.caught += counts["caught"]
                row.other_reason += counts["other reason"]
                row.missed += counts["missed"]
                row.not_assessed += counts["not assessed"]
                detail = {
                    "seed": outcome["seed"],
                    "type": error["type"],
                    "samples": scored_samples[suffix] or error["samples"],
                }
                if "site_rows" in error:  # paralog sites: one entry with counts, not per site
                    detail["sites"] = len(error["site_rows"])
                detail["caught"] = counts["caught"]
                detail["other_reason"] = counts["other reason"]
                detail["missed"] = counts["missed"]
                detail["not_assessed"] = counts["not assessed"]
                row.details.append(detail)
        for key in rows_in_dataset or {(outcome["case"], "")}:
            results[key].datasets += 1
    # A case split into sub-rows is shown by its sub-rows only; its own row stays when it has
    # scored items or when the case has no sub-rows. Rows are keyed by (case, sub-row), so a
    # case name that starts another case's name cannot be mistaken for it.
    split_cases = {case for case, suffix in results if suffix}
    shown = {
        key: row
        for key, row in results.items()
        if key[1]
        or key[0] not in split_cases
        or row.caught + row.other_reason + row.missed + row.not_assessed
    }
    # Rows in config order; within a case, sub-rows in alphabetical order (a fixed order).
    case_order = {c["name"]: i for i, c in enumerate(cases)}
    rows = [shown[key] for key in sorted(shown, key=lambda k: (case_order[k[0]], k[1]))]
    return rows, clean


SWAP_TYPES = ("swap between groups", "swap within group")
CLEAN_ROW = "clean datasets"


def pca_listing(outcomes: list[dict], cases: list[dict]) -> list[PcaListingRow]:
    """Per swapped sample, whether the PCA on unrelated individuals lists it between
    groups, and beside it whether a swap check caught it; and for the clean datasets the
    share of all samples listed (the background rate). Rows as the catch-rate rows (the same
    swap scorers, keyed by case and sub-row, in config order), with the clean row last; only
    datasets that ran the PCA count (ticket 26; DECISION, director, 2026-11-25: descriptive,
    not a swap check)."""
    clean_key = (None, "")  # apart from every case, whatever its name
    rows: dict[tuple[str | None, str], PcaListingRow] = {}
    for outcome in sorted(outcomes, key=lambda o: (o["case"] or "", o["seed"])):
        pca = outcome.get("pca")
        if pca is None:
            continue
        compared, listed = set(pca["compared"]), set(pca["listed"])
        if outcome["case"] is None:
            row = rows.setdefault(
                clean_key,
                PcaListingRow(
                    CLEAN_ROW,
                    missed_by_swap_checks=None,
                    missed_and_listed=None,
                    swap_checks_not_assessed=None,
                ),
            )
            row.samples += outcome["samples"]
            row.listed += len(listed & compared)
            row.not_listed += len(compared - listed)
            row.not_in_pca += outcome["samples"] - len(compared)
            continue
        for error in outcome["planted"]:
            if error["type"] not in SWAP_TYPES:
                continue
            # The swap scorers give one (sub-row, verdict, [sample]) per swapped sample.
            for suffix, verdict, (s,) in SCORERS[error["type"]](error, outcome["flags"]):
                key = (outcome["case"], suffix)
                row = rows.setdefault(key, PcaListingRow(outcome["case"] + suffix))
                row.samples += 1
                if s not in compared:
                    row.not_in_pca += 1
                elif s in listed:
                    row.listed += 1
                else:
                    row.not_listed += 1
                if not outcome["checks_assessed"]:
                    row.swap_checks_not_assessed += 1
                elif verdict != "caught":
                    row.missed_by_swap_checks += 1
                    if s in compared and s in listed:
                        row.missed_and_listed += 1
    order = {c["name"]: i for i, c in enumerate(cases)}

    def position(key: tuple[str | None, str]) -> tuple[bool, int, str]:
        case, suffix = key
        return (case is None, order.get(case, len(order)), suffix)

    return [rows[key] for key in sorted(rows, key=position)]


def _pca_listing_md(rows: list[PcaListingRow]) -> list[str]:
    """The summary's PCA section (ticket 26), or nothing when no case ran the PCA."""
    if not rows:
        return []
    lines = [
        "",
        "## PCA: samples listed between groups (descriptive, not a swap check)",
        "",
        "Per swapped sample: whether the PCA on unrelated individuals lists it as nearer "
        "another sampling group's centre than its own (PC1-PC2), and beside it whether a swap "
        "check caught it. The list is descriptive (DECISION, director, 2026-11-24 and "
        "2026-11-25): it changes no catch rate above. The clean row is the background rate: "
        "every sample of the clean datasets. 'Not in the PCA': left out (a replicate, a "
        "sample above T6) or the PCA was not assessed. 'Swap checks not assessed': the "
        "sample and pair checks could not run (T13), as in the catch-rate rows; not counted "
        "as missed.",
        "",
        "| Row | Samples | Listed between groups | Not listed | Not in the PCA | "
        "Missed by the swap checks | Of those, listed | Swap checks not assessed |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for r in rows:
        missed = "-" if r.missed_by_swap_checks is None else r.missed_by_swap_checks
        both = "-" if r.missed_and_listed is None else r.missed_and_listed
        unassessed = "-" if r.swap_checks_not_assessed is None else r.swap_checks_not_assessed
        lines.append(
            f"| {r.name} | {r.samples} | {r.listed} | {r.not_listed} | {r.not_in_pca} | "
            f"{missed} | {both} | {unassessed} |"
        )
    return lines


def _summary_md(
    cases: list[CaseResult],
    clean: CleanResult,
    provenance: dict,
    listing: list[PcaListingRow] | None = None,
) -> str:
    """The summary report: catch rates, false positives and the director's approval."""
    lines = [
        "# Eval summary",
        "",
        f"Seeds: {provenance['seeds']}. Each case: one simulated dataset per seed with the planted "
        "error(s), then the QC run. Scoring (DECISION G-Q15): caught = the expected check flags "
        "the planted sample(s); other reason = only other checks flag them; missed = neither; "
        "not assessed = the sample and pair checks could not run (too few retained sites, T13), "
        "counted as not caught (DECISION, director, 2026-11-22).",
        "",
        "How to read the rows: a swap between groups is scored per swapped sample, split by "
        "whether its DNA can be linked back to its true group (a replicate or a first- or "
        "second-degree relative there). The swap within a group is the control: it should not "
        "be detectable, so its catch rate should be about 0. Paralog sites are scored per "
        "planted site: caught = removed by heterozygote excess (T5) or maximum depth (T2). "
        "Swap checks (DECISION, director, 2026-11-22): replicate discordance, duplicate, "
        "relatives across sampling groups, extreme kinship pattern. 'Datasets' counts the "
        "datasets that contributed to a row, so the sub-rows of one case can add up to more "
        "than the number of seeds.",
        "",
        "| Case | Datasets | Caught | Other reason | Missed | Not assessed | Catch rate |",
        "|---|---|---|---|---|---|---|",
    ]
    for c in cases:
        rate = "-" if c.catch_rate is None else f"{c.catch_rate:.2f}"
        lines.append(
            f"| {c.name} | {c.datasets} | {c.caught} | {c.other_reason} | {c.missed} | "
            f"{c.not_assessed} | {rate} |"
        )
    per_dataset = clean.datasets or 1
    share = clean.flagged_samples / clean.samples if clean.samples else 0.0
    lines += [
        "",
        "## False positives (clean datasets, no planted errors)",
        "",
        f"**Headline: {share:.1%} of clean samples have at least one false-positive flag** "
        "(DECISION, director, 2026-11-22).",
        "",
        "Flags on clean data that the truth does not explain. A sample with more than one flag "
        "counts once in the per-sample share.",
        "",
        "| Clean datasets | Findings | Needs review | Per dataset (findings / needs review) "
        "| Samples flagged |",
        "|---|---|---|---|---|",
        f"| {clean.datasets} | {clean.findings} | {clean.needs_review} | "
        f"{clean.findings / per_dataset:.2f} / {clean.needs_review / per_dataset:.2f} | "
        f"{clean.flagged_samples} of {clean.samples} ({share:.1%}) |",
        "",
        f"Flags explained by the truth (not counted): {len(clean.explained)}.",
        "",
        f"{clean.not_assessed_samples} of {clean.samples} clean samples could not be assessed "
        "(too few retained sites, T13): they get no sample or pair flags, but they stay in "
        "the share's denominator.",
        "",
        "Provenance (configs with checksums, software versions, git commit) is in the JSON file "
        "with the same name.",
        *_pca_listing_md(listing or []),
        "",
        "## Needs director approval",
        "",
        "These results are measurements, not decisions. Before they are published or used to "
        "change a threshold, the director reviews them.",
        "",
        "- [ ] Catch rates reviewed",
        "- [ ] False positives reviewed",
        "",
        "Approved by: ____________________",
        "",
        "Date: ____________________",
    ]
    return "\n".join(lines) + "\n"


def repo_relative(path: Path) -> str:
    """A path relative to the current folder (the repository) when possible, else absolute."""
    resolved = Path(path).resolve()
    try:
        return resolved.relative_to(Path.cwd().resolve()).as_posix()
    except ValueError:
        return resolved.as_posix()


def file_record(path: Path) -> dict:
    """A file's path (relative to the repository when possible) and SHA-256, for provenance."""
    return {"path": repo_relative(path), "sha256": sha256(path)}


def new_summary_stem(results_dir: Path, config_name: str, started: str) -> str:
    """<config>_<date>T<time>, with _2, _3, ... if that name exists: never overwrite."""
    base = f"{config_name}_{started[:19].replace(':', '').replace('-', '')}"
    stem, run = base, 2
    while (results_dir / f"{stem}.md").exists() or (results_dir / f"{stem}.json").exists():
        stem, run = f"{base}_{run}", run + 1
    return stem


def start_worker() -> None:
    """Runs once in each worker process: cap PLINK 2's memory there (not in the caller)."""
    os.environ.setdefault("SCIAGENT_PLINK_MEMORY_MB", WORKER_PLINK_MEMORY_MB)


def dataset_tasks(config: dict, work: Path) -> list[dict]:
    """One task per dataset: a clean dataset and one per case, for every seed."""
    tasks = []
    # DECISION (director, 2026-11-25, ticket 26): the clean datasets run the PCA when any
    # case does, for the background rate of samples listed between groups.
    clean_pca = any(case.get("pca", False) for case in config["cases"])
    for seed in config["seeds"]:
        clean_folder = work / CLEAN_FOLDER / f"seed{seed}"
        tasks.append(
            {
                "case": None,
                "seed": seed,
                "planted": {},
                "folder": str(clean_folder),
                "pca": clean_pca,
            }
        )
        for case in config["cases"]:
            folder = work / _folder_name(case["name"]) / f"seed{seed}"
            tasks.append(
                {
                    "case": case["name"],
                    "seed": seed,
                    "planted": case["planted"],
                    "folder": str(folder),
                    "pca": case.get("pca", False),
                }
            )
    for task in tasks:
        task |= {"sim_config": str(config["sim_config"]), "qc_config": str(config["qc_config"])}
    return tasks


def software_versions(plink2: Path) -> dict:
    """Python, package and PLINK 2 versions, for provenance."""
    return {
        "python": platform.python_version(),
        "packages": {n: metadata.version(n) for n in ("sciagent", "numpy", "msprime", "tskit")},
        "plink2": plink2_version(plink2),
    }


def run_eval(eval_config: Path) -> EvalResult:
    """Run every case over every seed, plus clean datasets, and write the summary."""
    started = now()
    config = load_eval_config(Path(eval_config))
    work, results_dir = Path(config["work_dir"]), Path(config["results_dir"])
    plink2 = find_plink2()  # fail early if PLINK 2 is missing
    tasks = dataset_tasks(config, work)
    clear_dataset_folders(tasks)

    if config["workers"] > 1:
        with ProcessPoolExecutor(max_workers=config["workers"], initializer=start_worker) as pool:
            outcomes = list(pool.map(_run_dataset, tasks))
    else:
        outcomes = [_run_dataset(task) for task in tasks]

    cases, clean = score_outcomes(outcomes, config["cases"])
    listing = pca_listing(outcomes, config["cases"])
    provenance = {
        "seeds": config["seeds"],
        "configs": {
            role: file_record(Path(p))
            for role, p in (
                ("eval", config["path"]),
                ("simulation", config["sim_config"]),
                ("qc", config["qc_config"]),
            )
        },
        "software": software_versions(plink2),
        "git": git_state(),
        "started": started,
        "finished": now(),
    }
    results_dir.mkdir(parents=True, exist_ok=True)
    stem = new_summary_stem(results_dir, config["path"].stem, started)
    summary_md, summary_json = results_dir / f"{stem}.md", results_dir / f"{stem}.json"
    write_text_lf(summary_md, _summary_md(cases, clean, provenance, listing))
    record = {
        "cases": [{**asdict(c), "catch_rate": c.catch_rate} for c in cases],
        "clean": asdict(clean),
        "pca_listing": [asdict(r) for r in listing],
        "provenance": provenance,
    }
    write_text_lf(summary_json, json.dumps(record, indent=2, allow_nan=False))
    return EvalResult(cases, clean, summary_md, summary_json, listing)
