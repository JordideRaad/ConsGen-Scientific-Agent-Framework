"""Sample-level planted errors for the simulator (ticket 09; spec: Simulation, DECISION G-Q10).

Each error is switched on in the [planted_errors] section of the simulation config and
recorded in the truth file with the samples it affects. The samples are chosen with a
random stream of their own (derived from the seed), so a clean dataset is bit-for-bit the
same whether or not this feature exists, and no sample gets more than one error.

The errors:
- undeclared duplicate: one individual sequenced a second time (independent reads) under a
  new sample ID and a new individual ID;
- swap between groups / within a group: the VCF columns of two samples exchange their DNA
  (reads, calls and true genotypes), as when two tubes are swapped in the lab; the sample
  sheet is unchanged;
- low depth: one sample sequenced at a lower mean depth;
- sample-sheet errors: a row removed, an extra row, an empty ID, a duplicated row, or an
  unknown sampling group.
"""

import numpy as np

PLANTED_TYPES = {
    "undeclared_duplicate": bool,
    "swap_between_groups": bool,
    "swap_within_group": bool,
    "low_depth_mean": float,
    "sheet_errors": list,
}
SHEET_ERRORS = ["vcf_only", "sheet_only", "empty_id", "duplicated_id", "unknown_group"]
UNKNOWN_GROUP = "unlisted_site"  # the sampling group written by the unknown_group error
CLOSE_RELATIONS = ("parent-offspring", "full-sib", "half-sib")  # first and second degree


def no_planted_errors() -> dict:
    """The [planted_errors] settings with every error switched off."""
    return {
        "undeclared_duplicate": False,
        "swap_between_groups": False,
        "swap_within_group": False,
        "low_depth_mean": 0.0,
        "sheet_errors": [],
    }


def check_planted_errors(section: dict, problem) -> dict:
    """Check the [planted_errors] section; `problem` turns a message into an error to raise."""
    settings = no_planted_errors()
    unknown = sorted(set(section) - set(PLANTED_TYPES))
    if unknown:
        raise problem(f"unknown planted errors {unknown}; known: {sorted(PLANTED_TYPES)}")
    for name, value in section.items():
        expected = PLANTED_TYPES[name]
        if expected is float and isinstance(value, int) and not isinstance(value, bool):
            value = float(value)
        if not isinstance(value, expected):
            raise problem(f"planted error {name} must be a {expected.__name__}")
        settings[name] = value
    bad = [e for e in settings["sheet_errors"] if e not in SHEET_ERRORS]
    if bad:
        raise problem(f"sheet_errors has unknown entries {bad}; known: {SHEET_ERRORS}")
    if settings["low_depth_mean"] < 0:
        raise problem("low_depth_mean must be 0 (off) or a positive mean depth")
    return settings


def error_stream(seed: int) -> np.random.Generator:
    """The random stream that chooses which samples get errors (independent of the data)."""
    return np.random.default_rng([seed, 9])


def _pick(rng: np.random.Generator, candidates: list[int]) -> int:
    return candidates[int(rng.integers(len(candidates)))]


def plant_duplicate(
    samples: list[dict],
    columns: list[int],
    individuals: list,
    n_per_population: int,
    touched: set[str],
    rng: np.random.Generator,
) -> dict:
    """Add a second library of one individual under a new sample and individual ID. Its
    reads are simulated independently later, like any other sample."""
    candidates = [i for i, s in enumerate(samples) if s["sample_id"] not in touched]
    source = samples[_pick(rng, candidates)]
    population = source["sampling_group"]
    new_individual = f"{population}_{n_per_population + 1:02d}"
    copy = {
        "sample_id": f"{new_individual}_L1",
        "individual_id": new_individual,
        "sampling_group": population,
    }
    samples.append(copy)
    columns.append(columns[samples.index(source)])
    touched.update({source["sample_id"], copy["sample_id"]})
    return {
        "type": "undeclared duplicate",
        "samples": [source["sample_id"], copy["sample_id"]],
        "true_individual": source["individual_id"],
    }


def plant_low_depth(
    samples: list[dict], mean: float, touched: set[str], rng: np.random.Generator
) -> tuple[int, dict]:
    """Choose the sample that gets the low mean depth. Returns (its column, the record)."""
    candidates = [i for i, s in enumerate(samples) if s["sample_id"] not in touched]
    column = _pick(rng, candidates)
    touched.add(samples[column]["sample_id"])
    return column, {
        "type": "low depth",
        "samples": [samples[column]["sample_id"]],
        "mean_depth": mean,
    }


def _linked(sample: dict, samples: list[dict], relationships: list[dict]) -> bool:
    """Can this sample's DNA be linked to its true group: does its individual have another
    sample (a replicate) or a first- or second-degree relative among the sampled?"""
    individual = sample["individual_id"]
    if sum(s["individual_id"] == individual for s in samples) > 1:
        return True
    return any(
        r["relation"] in CLOSE_RELATIONS and individual in (r["a"], r["b"]) for r in relationships
    )


def plant_swap(
    within_group: bool,
    samples: list[dict],
    arrays: list[np.ndarray],
    relationships: list[dict],
    touched: set[str],
    rng: np.random.Generator,
) -> dict:
    """Exchange the DNA of two samples: swap their columns in every array (sites x samples).

    The truth records, per swapped sample, whether the DNA now in its column can be linked
    to that DNA's true group (DECISION, director, 2026-11-20: scored separately).
    """
    free = [i for i, s in enumerate(samples) if s["sample_id"] not in touched]
    a = _pick(rng, free)
    group_a = samples[a]["sampling_group"]
    partners = [
        i
        for i in free
        if i != a
        and (samples[i]["sampling_group"] == group_a) == within_group
        and samples[i]["individual_id"] != samples[a]["individual_id"]
    ]
    b = _pick(rng, partners)
    for array in arrays:
        array[:, [a, b]] = array[:, [b, a]]
    name_a, name_b = samples[a]["sample_id"], samples[b]["sample_id"]
    touched.update({name_a, name_b})
    # After the swap, column a holds b's DNA and column b holds a's DNA.
    linked = {
        name_a: _linked(samples[b], samples, relationships),
        name_b: _linked(samples[a], samples, relationships),
    }
    kind = "swap within group" if within_group else "swap between groups"
    return {"type": kind, "samples": [name_a, name_b], "linked_to_true_group": linked}


def plant_sheet_errors(
    rows: list[dict],
    kinds: list[str],
    n_per_population: int,
    touched: set[str],
    rng: np.random.Generator,
) -> list[dict]:
    """Change the sample-sheet rows (not the VCF). Returns one record per error."""
    records = []
    for kind in kinds:
        free = [i for i, r in enumerate(rows) if r["sample_id"] and r["sample_id"] not in touched]
        row = rows[_pick(rng, free)]
        sample = row["sample_id"]
        record = {"type": f"sheet error: {kind}", "samples": [sample]}
        if kind == "vcf_only":  # the row is lost: the sample is in the VCF only
            rows.remove(row)
        elif kind == "sheet_only":  # an extra row for a library that was never sequenced
            extra = f"{row['sampling_group']}_{n_per_population + 2:02d}"
            rows.append({**row, "sample_id": f"{extra}_L1", "individual_id": extra})
            record["samples"] = [f"{extra}_L1"]
        elif kind == "empty_id":
            row["sample_id"] = ""
        elif kind == "duplicated_id":
            rows.append(dict(row))
        elif kind == "unknown_group":
            row["sampling_group"] = UNKNOWN_GROUP
            record["group"] = UNKNOWN_GROUP
        touched.update(record["samples"])
        records.append(record)
    return records
