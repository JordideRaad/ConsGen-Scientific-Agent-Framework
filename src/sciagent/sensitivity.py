"""One-at-a-time sensitivity analysis of the QC thresholds (spec: Sensitivity analysis;
ticket 13; DECISION G-Q13, G-Q17).

The eval's datasets are simulated once. The QC then runs on every dataset at the baseline
thresholds (the eval's QC config) and once per variant, where a variant changes exactly one
threshold. Every run is scored as in the eval, so a change in a catch rate or in the
false-positive share comes from that one threshold alone. Writes a summary (Markdown and
JSON) with provenance. It measures; choosing a threshold stays with the director.
"""

import json
import tempfile
import tomllib
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, dataclass
from pathlib import Path

from sciagent.config import THRESHOLD_LABELS, THRESHOLD_TYPES, load_config
from sciagent.errors import QcInputError
from sciagent.evaluate import (
    CONTROL_SUFFIX,
    CaseResult,
    CleanResult,
    check_dataset,
    check_work_dir,
    clear_dataset_folders,
    dataset_tasks,
    file_record,
    load_eval_config,
    new_summary_stem,
    score_outcomes,
    simulate_dataset,
    software_versions,
    start_worker,
    toml_value,
)
from sciagent.plink import find_plink2
from sciagent.provenance import git_state, now

SENSITIVITY_KEYS = {"eval_config", "work_dir", "results_dir"}
VARIANT_KEYS = {"threshold", "value", "note"}
FALSE_POSITIVE_ROW = "False-positive share"
TOP_ROWS = 3  # rows listed per threshold in the ranking (DECISION, director, 2026-11-22)


@dataclass
class Scores:
    """The eval scores of one QC run over all datasets: catch rates and false positives."""

    cases: list[CaseResult]
    clean: CleanResult

    @property
    def false_positive_share(self) -> float:
        """Share of clean samples with at least one false-positive flag (the eval's headline,
        DECISION, director, 2026-11-22). Every seed has a clean dataset, so samples > 0 in a
        real run; 0.0 only guards the division."""
        return self.clean.flagged_samples / self.clean.samples if self.clean.samples else 0.0


@dataclass(kw_only=True)
class VariantResult(Scores):
    """The scores with one threshold changed to `value`; note says what the value means."""

    threshold: str
    value: float | int
    note: str


@dataclass
class RowChange:
    """A row's largest change against the baseline, at the variant value where it happened."""

    row: str
    value: float | int
    change: float


@dataclass
class RankEntry:
    """A threshold's largest change against the baseline (row, value, change) and the rows
    that changed most (top_rows, largest first, at most TOP_ROWS)."""

    threshold: str
    label: str  # the T-number, for example "T8" or "T8 floor"
    value: float | int
    row: str
    change: float
    top_rows: list[RowChange]


@dataclass
class SensitivityResult:
    """The baseline scores, the scores per variant, the ranking and the summary files."""

    baseline: Scores
    variants: list[VariantResult]
    ranking: list[RankEntry]  # largest absolute change first (DECISION, director, 2026-11-22)
    summary_md: Path
    summary_json: Path


def _read_toml(path: Path, what: str) -> dict:
    try:
        with Path(path).open("rb") as handle:
            return tomllib.load(handle)
    except (OSError, tomllib.TOMLDecodeError) as error:
        raise QcInputError(f"{what} {path} cannot be read: {error}") from None


def _qc_config_text(base: dict, threshold: str, value) -> str:
    """The baseline QC config (as read from TOML) with one threshold set to `value`."""
    lines = []
    for section, settings in base.items():
        lines.append(f"[{section}]")
        for key, current in settings.items():
            lines.append(f"{key} = {toml_value(value if key == threshold else current)}")
        if section == "thresholds" and threshold not in settings:  # an optional one left out
            lines.append(f"{threshold} = {toml_value(value)}")
        lines.append("")
    return "\n".join(lines)


def load_sensitivity_config(path: Path) -> dict:
    """Read and check the sensitivity config before any work starts: the eval config and
    one [[variant]] per threshold value, each a possible value that differs from the
    baseline. Every variant's QC config is checked as the QC would check it."""
    raw = _read_toml(path, "sensitivity config")
    settings = raw.get("sensitivity", {})
    missing, unknown = (
        sorted(SENSITIVITY_KEYS - set(settings)),
        sorted(set(settings) - SENSITIVITY_KEYS),
    )
    if missing or unknown:
        raise QcInputError(
            f"sensitivity config {path}: missing {missing or 'none'}, unknown {unknown or 'none'}"
        )
    for key in SENSITIVITY_KEYS:
        if not isinstance(settings[key], str) or not settings[key]:
            raise QcInputError(f"sensitivity config {path}: {key} must be a path (text)")
    variants = raw.get("variant", [])
    if not variants:
        raise QcInputError(f"sensitivity config {path} has no [[variant]]: nothing to vary")
    if not isinstance(variants, list) or not all(isinstance(v, dict) for v in variants):
        raise QcInputError(f"sensitivity config {path}: each variant must be a [[variant]] table")

    eval_config = load_eval_config(Path(settings["eval_config"]))
    check_work_dir(Path(settings["work_dir"]), eval_config["cases"], Path(path))
    if Path(settings["work_dir"]).resolve() == Path(eval_config["work_dir"]).resolve():
        # Both clear their own dataset folders, so one would wipe the other's runs.
        raise QcInputError(
            f"sensitivity config {path}: work_dir must differ from the eval's work_dir "
            f"({eval_config['work_dir']})"
        )
    base = _read_toml(Path(eval_config["qc_config"]), "QC config")
    baseline = load_config(Path(eval_config["qc_config"]))
    seen = set()
    with tempfile.TemporaryDirectory() as scratch:
        for k, variant in enumerate(variants, start=1):
            if set(variant) != VARIANT_KEYS:
                raise QcInputError(
                    f"sensitivity config {path}: each [[variant]] needs exactly "
                    f"{sorted(VARIANT_KEYS)}"
                )
            name, value = variant["threshold"], variant["value"]
            if not isinstance(name, str) or name not in THRESHOLD_TYPES:
                raise QcInputError(
                    f"sensitivity config {path}: unknown threshold '{name}' (check the "
                    "spelling; see config/qc_default.toml)"
                )
            if isinstance(value, bool) or not isinstance(value, int | float):
                raise QcInputError(
                    f"sensitivity config {path}: {name}: value must be one number, got {value!r}"
                )
            if not isinstance(variant["note"], str):
                raise QcInputError(f"sensitivity config {path}: {name}: note must be text")
            if (name, value) in seen:
                raise QcInputError(
                    f"sensitivity config {path}: {name} = {value} is listed more than once"
                )
            seen.add((name, value))
            if baseline[name] == value:
                raise QcInputError(
                    f"sensitivity config {path}: {name} = {value} is the same as the baseline"
                )
            variant_path = Path(scratch) / f"variant{k}.toml"
            variant_path.write_text(
                _qc_config_text(base, name, value), encoding="utf-8", newline="\n"
            )
            load_config(variant_path)  # an impossible value is refused here, with the QC's message
    return {
        **settings,
        "path": Path(path),
        "eval": eval_config,
        "base_qc": base,
        "baseline": baseline,
        "variants": variants,
    }


def _run_dataset_all_variants(task: dict) -> dict:
    """Simulate one dataset once, then run the QC on it at every QC config of the task.
    The filtered VCF of each run is removed afterwards (it is not scored; about 3 MB per
    run); the report and provenance of each run stay in the work folder."""
    sim = simulate_dataset(task)
    outcomes = {}
    for label, qc_config in task["qc_configs"]:
        out_dir = Path(task["folder"]) / f"qc_{label}"
        outcomes[label] = check_dataset(sim, Path(qc_config), out_dir)
        for filtered in out_dir.glob("*.filtered.vcf"):
            filtered.unlink()
    return {"case": task["case"], "seed": task["seed"], "outcomes": outcomes}


def _rates(scores: Scores) -> dict[str, float]:
    """Every catch rate by row name, plus the false-positive share."""
    rates = {c.name: c.catch_rate for c in scores.cases if c.catch_rate is not None}
    rates[FALSE_POSITIVE_ROW] = scores.false_positive_share
    return rates


def rank_thresholds(baseline: Scores, variants: list[VariantResult]) -> list[RankEntry]:
    """Per threshold, the largest absolute change against the baseline over its variants and
    over all rows (DECISION, director, 2026-11-22); largest first, with the TOP_ROWS rows
    that changed most.

    Left out of the ranking (they stay in the tables): the within-group swap control rows,
    whose change says nothing about a threshold's cost (DECISION, director, 2026-11-22), and
    rows without a baseline catch rate (nothing scored), and the false-positive share of a
    variant that left clean samples unassessed (T13), whose drop only means they could not be
    flagged (DECISION, director, 2026-11-22; its lower catch rates stay in). Ties keep the
    config order (a display choice, not an analytical one).
    """
    base = {row: r for row, r in _rates(baseline).items() if CONTROL_SUFFIX not in row}
    per_threshold: dict[str, dict[str, RowChange]] = {}
    for variant in variants:
        rows = per_threshold.setdefault(variant.threshold, {})
        for row, rate in _rates(variant).items():
            if row not in base:
                continue
            if row == FALSE_POSITIVE_ROW and variant.clean.not_assessed_samples:
                continue  # unassessed samples cannot be flagged: the drop is an artefact
            change = rate - base[row]
            if row not in rows or abs(change) > abs(rows[row].change):
                rows[row] = RowChange(row, variant.value, change)
    ranking = []
    for threshold, rows in per_threshold.items():
        top = sorted(rows.values(), key=lambda r: -abs(r.change))[:TOP_ROWS]
        if top:
            label = THRESHOLD_LABELS[threshold]
            ranking.append(
                RankEntry(threshold, label, top[0].value, top[0].row, top[0].change, top)
            )
    return sorted(ranking, key=lambda entry: -abs(entry.change))


def _cell(value: float | None, base: float | None = None) -> str:
    if value is None:
        return "-"
    if base is None:
        return f"{value:.2f}"
    return f"{value:.2f} ({value - base:+.2f})"


def _summary_md(
    baseline: Scores, variants: list[VariantResult], ranking: list[RankEntry], provenance: dict
) -> str:
    lines = [
        "# Sensitivity analysis",
        "",
        f"Seeds: {provenance['seeds']}. One threshold at a time (DECISION G-Q13, G-Q17): each "
        "variant changes exactly one threshold of the baseline QC config "
        f"(`{provenance['configs']['qc']['path']}`); all others keep their baseline values. "
        f"All {provenance['qc_runs']} QC runs use the same {provenance['datasets_simulated']} "
        "simulated datasets, so every change comes from the threshold alone. Rows and scoring "
        "are those of the eval summary; a cell shows the value and, in brackets, its change "
        "against the baseline.",
        "",
        "## Most sensitive thresholds",
        "",
        "Per threshold, the largest absolute change against the baseline in any catch rate or in "
        f"the false-positive share, with the {TOP_ROWS} rows that changed most (DECISION, "
        "director, 2026-11-22). The within-group swap control is left out of the ranking (it "
        "stays in the tables), and so is the false-positive share of a variant that left clean "
        "samples unassessed (T13). These are measurements: choosing a threshold is the director's "
        "decision.",
        "",
        "| Rank | Threshold | Largest change | Rows that changed most (change, at value) |",
        "|---|---|---|---|",
    ]
    for k, entry in enumerate(ranking, start=1):
        rows = "; ".join(f"{r.row} ({r.change:+.2f}, at {r.value})" for r in entry.top_rows)
        lines.append(
            f"| {k} | {entry.label} (`{entry.threshold}`) | {entry.change:+.2f} | {rows} |"
        )
    base_rows = {c.name: c.catch_rate for c in baseline.cases}
    by_threshold: dict[str, list[VariantResult]] = {}
    for variant in variants:
        by_threshold.setdefault(variant.threshold, []).append(variant)
    for threshold, group in by_threshold.items():
        lines += [
            "",
            f"## {THRESHOLD_LABELS[threshold]} (`{threshold}`): baseline "
            f"{provenance['baseline']['thresholds'][threshold]}",
            "",
            "| Row | Baseline | " + " | ".join(str(v.value) for v in group) + " |",
            "|---|---|" + "---|" * len(group),
        ]
        for name, base_rate in base_rows.items():
            base_case = next(c for c in baseline.cases if c.name == name)
            base_cell = _cell(base_rate)
            if base_case.not_assessed:
                base_cell += f", {base_case.not_assessed} not assessed"
            cells = []
            for v in group:
                case = next((c for c in v.cases if c.name == name), None)
                rate = case.catch_rate if case else None
                cell = _cell(rate, base_rate) if base_rate is not None else _cell(rate)
                if case and case.not_assessed:  # the checks could not run (T13)
                    cell += f", {case.not_assessed} not assessed"
                cells.append(cell)
            lines.append(f"| {name} | {base_cell} | " + " | ".join(cells) + " |")
        fp = baseline.false_positive_share
        lines.append(
            f"| {FALSE_POSITIVE_ROW} | {_cell(fp)} | "
            + " | ".join(
                _cell(v.false_positive_share, fp)
                + (
                    f", not ranked: {v.clean.not_assessed_samples} clean samples not assessed"
                    if v.clean.not_assessed_samples
                    else ""
                )
                for v in group
            )
            + " |"
        )
        flagged = baseline.clean.flagged_samples
        lines.append(
            f"| Clean samples flagged | {flagged} of {baseline.clean.samples} | "
            + " | ".join(
                f"{v.clean.flagged_samples} ({v.clean.flagged_samples - flagged:+d})" for v in group
            )
            + " |"
        )
        lines.append(
            f"| Clean samples not assessed | {baseline.clean.not_assessed_samples} | "
            + " | ".join(str(v.clean.not_assessed_samples) for v in group)
            + " |"
        )
        lines.append(
            f"| Clean findings / needs review | {baseline.clean.findings} / "
            f"{baseline.clean.needs_review} | "
            + " | ".join(f"{v.clean.findings} / {v.clean.needs_review}" for v in group)
            + " |"
        )
        lines.append("")
        lines += [f"- {v.value}: {v.note}" for v in group]
    lines += [
        "",
        "Provenance (configs with checksums, every variant's QC config and thresholds, software "
        "versions, git commit) is in the JSON file with the same name.",
        "",
        "## Needs director approval",
        "",
        "These results are measurements, not decisions. Before they are used to change a "
        "threshold, the director reviews them.",
        "",
        "- [ ] Sensitivity results reviewed",
        "- [ ] Threshold changes (if any) decided and recorded",
        "",
        "Approved by: ____________________",
        "",
        "Date: ____________________",
    ]
    return "\n".join(lines) + "\n"


def run_sensitivity(sensitivity_config: Path) -> SensitivityResult:
    """Run the eval's datasets at the baseline and at every variant, and write the summary."""
    started = now()
    config = load_sensitivity_config(Path(sensitivity_config))
    evaluation = config["eval"]
    plink2 = find_plink2()  # fail early if PLINK 2 is missing
    work, results_dir = Path(config["work_dir"]), Path(config["results_dir"])

    # The variant QC configs, written once to the work folder and checksummed.
    configs_dir = work / "qc_configs"
    configs_dir.mkdir(parents=True, exist_ok=True)
    for stale in configs_dir.glob("*.toml"):  # variants of an earlier run
        stale.unlink()
    qc_configs = [("baseline", str(evaluation["qc_config"]))]
    for variant in config["variants"]:
        # Named by threshold and value, not by position: a reordered config cannot mix runs.
        label = f"{variant['threshold']}_{variant['value']}"
        path = configs_dir / f"{label}.toml"
        text = _qc_config_text(config["base_qc"], variant["threshold"], variant["value"])
        path.write_text(text, encoding="utf-8", newline="\n")
        qc_configs.append((label, str(path)))

    tasks = dataset_tasks(evaluation, work)
    clear_dataset_folders(tasks)
    for task in tasks:
        task["qc_configs"] = qc_configs
    if evaluation["workers"] > 1:
        with ProcessPoolExecutor(
            max_workers=evaluation["workers"], initializer=start_worker
        ) as pool:
            results = list(pool.map(_run_dataset_all_variants, tasks))
    else:
        results = [_run_dataset_all_variants(task) for task in tasks]

    def scores_for(label: str) -> tuple[list[CaseResult], CleanResult]:
        outcomes = [{"case": r["case"], "seed": r["seed"], **r["outcomes"][label]} for r in results]
        return score_outcomes(outcomes, evaluation["cases"])

    baseline = Scores(*scores_for("baseline"))
    variants = [
        VariantResult(
            *scores_for(label), threshold=v["threshold"], value=v["value"], note=v["note"]
        )
        for (label, _), v in zip(qc_configs[1:], config["variants"], strict=True)
    ]
    ranking = rank_thresholds(baseline, variants)

    provenance = {
        "seeds": evaluation["seeds"],
        "configs": {
            role: file_record(Path(p))
            for role, p in (
                ("sensitivity", config["path"]),
                ("eval", evaluation["path"]),
                ("simulation", evaluation["sim_config"]),
                ("qc", evaluation["qc_config"]),
            )
        },
        "baseline": {"thresholds": config["baseline"]},
        "variants": [
            {
                "threshold": v["threshold"],
                "value": v["value"],
                "note": v["note"],
                "qc_config": file_record(Path(p)),
                "thresholds": load_config(Path(p)),
            }
            for (_, p), v in zip(qc_configs[1:], config["variants"], strict=True)
        ],
        "datasets_simulated": len(tasks),
        "qc_runs": len(tasks) * len(qc_configs),
        "removed_after_each_run": (
            "the filtered VCF of every QC run (not scored; about 3 MB per run, DECISION, "
            "director, 2026-11-22). Each run's report and provenance stay in its qc_<variant> "
            "folder and still name that filtered VCF."
        ),
        "software": software_versions(plink2),
        "git": git_state(),
        "started": started,
        "finished": now(),
    }
    results_dir.mkdir(parents=True, exist_ok=True)
    stem = new_summary_stem(results_dir, config["path"].stem, started)
    summary_md, summary_json = results_dir / f"{stem}.md", results_dir / f"{stem}.json"
    summary_md.write_text(
        _summary_md(baseline, variants, ranking, provenance), encoding="utf-8", newline="\n"
    )

    def scores_record(s: Scores) -> dict:
        return {
            "cases": [{**asdict(c), "catch_rate": c.catch_rate} for c in s.cases],
            "clean": asdict(s.clean),
            "false_positive_share": s.false_positive_share,
        }

    record = {
        "ranking": [asdict(e) for e in ranking],
        "baseline": scores_record(baseline),
        "variants": [
            {"threshold": v.threshold, "value": v.value, **scores_record(v)} for v in variants
        ],
        "provenance": provenance,
    }
    summary_json.write_text(
        json.dumps(record, indent=2, allow_nan=False), encoding="utf-8", newline="\n"
    )
    return SensitivityResult(baseline, variants, ranking, summary_md, summary_json)
