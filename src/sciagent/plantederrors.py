"""Planted errors for the simulator (tickets 09 and 10; spec: Simulation, DECISION G-Q10).

Each error is switched on in the [planted_errors] section of the simulation config and
recorded in the truth file with the samples it affects. The samples are chosen with a
random stream of their own (derived from the seed), so a clean dataset is the same whether
or not this feature exists, and no sample gets more than one error.

The errors:
- undeclared duplicate: one individual sequenced a second time (independent reads) under a
  new sample ID and a new individual ID;
- swap between groups / within a group: the VCF columns of two samples exchange their DNA
  (reads, calls and true genotypes), as when two tubes are swapped in the lab; the sample
  sheet is unchanged;
- low depth: one sample sequenced at a lower mean depth;
- sample-sheet errors: a row removed, an extra row, an empty ID, a duplicated row, or an
  unknown sampling group;
- contamination (read level): a share of one sample's reads comes from another individual;
- paralog sites (read level): chosen sites are two collapsed copies of a locus.
A contaminant is named in its record but is not itself affected; it is kept free of other
errors so that its DNA stays where the record says.
"""

import math
from collections.abc import Callable

import numpy as np

from sciagent.errors import SimConfigError

PLANTED_TYPES = {
    "undeclared_duplicate": bool,
    "swap_between_groups": bool,
    "swap_within_group": bool,
    "low_depth_mean": float,
    "sheet_errors": list,
    "contamination_fraction": float,
    "paralog_sites": int,
}
SHEET_ERRORS = ["vcf_only", "sheet_only", "empty_id", "duplicated_id", "unknown_group"]
UNKNOWN_GROUP = "unlisted_site"  # the sampling group written by the unknown_group error
CLOSE_RELATIONS = ("parent-offspring", "full-sib", "half-sib")  # first and second degree
# A planted low-depth sample must be at least 20% below the normal mean depth, so that it
# is really "low" (PARAMETER; DECISION, director, 2026-11-22).
MAX_LOW_DEPTH_FRACTION = 0.8


def no_planted_errors() -> dict[str, object]:
    """The [planted_errors] settings with every error switched off."""
    return {
        "undeclared_duplicate": False,
        "swap_between_groups": False,
        "swap_within_group": False,
        "low_depth_mean": 0.0,
        "sheet_errors": [],
        "contamination_fraction": 0.0,
        "paralog_sites": 0,
    }


def check_planted_errors(
    section: dict, problem: Callable[[str], Exception], mean_depth: float, n_sites: int
) -> dict[str, object]:
    """Check the [planted_errors] section; `problem` turns a message into an error to raise.

    mean_depth: the normal mean depth; a low-depth sample must be at least 20% below it.
    n_sites: the number of simulated sites, the most that can be paralog sites.
    """
    settings = no_planted_errors()
    unknown = sorted(set(section) - set(PLANTED_TYPES))
    if unknown:
        raise problem(f"unknown planted errors {unknown}; known: {sorted(PLANTED_TYPES)}")
    for name, value in section.items():
        expected = PLANTED_TYPES[name]
        if expected is float and isinstance(value, int) and not isinstance(value, bool):
            value = float(value)
        is_bool_for_a_number = isinstance(value, bool) and expected is not bool
        if not isinstance(value, expected) or is_bool_for_a_number:
            raise problem(f"planted error {name} must be a {expected.__name__}")
        settings[name] = value
    sheet_errors = settings["sheet_errors"]
    bad = [e for e in sheet_errors if e not in SHEET_ERRORS]
    if bad:
        raise problem(f"sheet_errors has unknown entries {bad}; known: {SHEET_ERRORS}")
    repeated = sorted({e for e in sheet_errors if sheet_errors.count(e) > 1})
    if repeated:
        raise problem(f"sheet_errors lists {repeated} more than once; each is planted once")
    # ASSUMPTION: contamination is a minority of the reads (below 0.5); at 0.5 or more the
    # "contaminant" would be the main DNA in the library, a swap rather than contamination.
    fraction = settings["contamination_fraction"]
    if not (math.isfinite(fraction) and 0 <= fraction < 0.5):
        raise problem("contamination_fraction must be 0 (off) or above 0 and below 0.5")
    if not 0 <= settings["paralog_sites"] <= n_sites:
        raise problem(f"paralog_sites must be between 0 and the {n_sites} simulated sites")
    low = settings["low_depth_mean"]
    highest = MAX_LOW_DEPTH_FRACTION * mean_depth
    if low != 0 and not (math.isfinite(low) and 0 < low <= highest):
        raise problem(
            f"low_depth_mean must be 0 (off) or a depth above 0 and at least 20% below "
            f"mean_depth ({mean_depth}), so at most {highest:g}"
        )
    return settings


def error_stream(seed: int) -> np.random.Generator:
    """The random stream that chooses which samples get errors. Seeded with [seed, 9]: the 9
    only makes it a different stream from the data's (which is seeded with seed alone)."""
    return np.random.default_rng([seed, 9])


def _pick(rng: np.random.Generator, candidates: list[int], error: str) -> int:
    """One candidate at random; a clear error if no sample is left for this planted error."""
    if not candidates:
        raise SimConfigError(
            f"no sample left for the planted error '{error}' (each sample gets at most one "
            "error); use more individuals or fewer planted errors"
        )
    return candidates[int(rng.integers(len(candidates)))]


def plant_duplicate(
    samples: list[dict],
    columns: list[int],
    n_per_population: int,
    touched: set[str],
    rng: np.random.Generator,
) -> dict:
    """Add a second library of one individual under a new sample and individual ID. Its
    reads are simulated independently later, like any other sample."""
    candidates = [i for i, s in enumerate(samples) if s["sample_id"] not in touched]
    source = samples[_pick(rng, candidates, "undeclared duplicate")]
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
    column = _pick(rng, candidates, "low depth")
    touched.add(samples[column]["sample_id"])
    record = {"type": "low depth", "samples": [samples[column]["sample_id"]], "mean_depth": mean}
    return column, record


def plant_swap(
    within_group: bool,
    samples: list[dict],
    arrays: list[np.ndarray],
    touched: set[str],
    rng: np.random.Generator,
) -> dict:
    """Exchange the DNA of two samples: swap their columns in every array (sites x samples).

    within_group: both samples from one sampling group (the control) or from two groups.
    Which samples can link the swapped DNA back is decided by finalise_links, once every
    error is planted.
    """
    kind = "swap within group" if within_group else "swap between groups"
    free = [i for i, s in enumerate(samples) if s["sample_id"] not in touched]
    a = _pick(rng, free, kind)
    group_a = samples[a]["sampling_group"]
    partners = [
        i
        for i in free
        if i != a
        and (samples[i]["sampling_group"] == group_a) == within_group
        and samples[i]["individual_id"] != samples[a]["individual_id"]
    ]
    b = _pick(rng, partners, kind)
    for array in arrays:
        array[:, [a, b]] = array[:, [b, a]]
    name_a, name_b = samples[a]["sample_id"], samples[b]["sample_id"]
    touched.update({name_a, name_b})
    # After the swap, column a holds b's DNA and column b holds a's DNA.
    dna_of = {name_a: samples[b]["individual_id"], name_b: samples[a]["individual_id"]}
    return {"type": kind, "samples": [name_a, name_b], "dna_of": dna_of}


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
        row = rows[_pick(rng, free, f"sheet error: {kind}")]
        sample = row["sample_id"]
        record = {"type": f"sheet error: {kind}", "samples": [sample]}
        if kind == "vcf_only":  # the row is lost: the sample is in the VCF only
            rows.remove(row)
        elif kind == "sheet_only":  # an extra row for a library that was never sequenced
            # Number n + 2: n + 1 is taken by the undeclared duplicate, if that is planted.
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


def finalise_links(planted: list[dict], samples: list[dict], relationships: list[dict]) -> None:
    """For each swapped sample, record which samples can link the DNA now in its column to
    that DNA's true group (linked_via) and whether there is any (linked_to_true_group).

    DECISION (spec, Eval scoring; director, 2026-11-20): a link is a replicate or a
    first- or second-degree relative. Two routes count: another sample of the individual
    whose DNA is now in the column, or of that DNA's close relatives (they match the column);
    and another sample of the individual the column is labelled as (its replicate disagrees
    with the column). A link counts only through a sample that no planted error touched: a
    swapped, removed or relabelled sample cannot vouch for anything. Run after all errors.
    """
    touched = {s for error in planted for s in error["samples"]}
    samples_of: dict[str, list[str]] = {}
    label_of: dict[str, str] = {}
    for s in samples:
        samples_of.setdefault(s["individual_id"], []).append(s["sample_id"])
        label_of[s["sample_id"]] = s["individual_id"]
    for error in planted:
        if "dna_of" not in error:
            continue
        error["linked_via"], error["linked_to_true_group"] = {}, {}
        for sample, individual in error["dna_of"].items():
            relatives = [
                r["b"] if r["a"] == individual else r["a"]
                for r in relationships
                if r["relation"] in CLOSE_RELATIONS and individual in (r["a"], r["b"])
            ]
            candidates = list(samples_of.get(individual, []))  # the DNA's replicates
            for relative in relatives:
                candidates += samples_of.get(relative, [])  # the DNA's close relatives
            candidates += samples_of.get(label_of.get(sample, ""), [])  # the label's replicates
            via = sorted({s for s in candidates if s not in touched and s != sample})
            error["linked_via"][sample] = via
            error["linked_to_true_group"][sample] = bool(via)


def plant_contamination(
    samples: list[dict],
    dna_column: list[int],
    fraction: float,
    touched: set[str],
    rng: np.random.Generator,
) -> tuple[int, int, dict]:
    """Choose a contaminated sample and its contaminant. Returns (sample column, contaminant
    column, record); the reads are mixed in the simulator's read step.

    dna_column: per sample, which individual's DNA it holds (a duplicate shares its
        source's), so that the contaminant always carries different DNA.
    ASSUMPTION: the contaminant is another individual of the same sampling group, as when
    samples of one plate or batch get mixed (contamination from another group would add
    even more heterozygosity, so this is the harder case to detect).
    """
    free = [i for i, s in enumerate(samples) if s["sample_id"] not in touched]
    sample = _pick(rng, free, "contamination")
    group = samples[sample]["sampling_group"]
    sources = [
        i
        for i, s in enumerate(samples)
        if s["sampling_group"] == group
        and dna_column[i] != dna_column[sample]
        and s["sample_id"] not in touched
    ]
    if not sources:
        raise SimConfigError(
            f"no other individual in sampling group {group} to contaminate "
            f"{samples[sample]['sample_id']} with; use more individuals per population"
        )
    contaminant = sources[int(rng.integers(len(sources)))]
    # The contaminant is not affected, but it must stay where the record says: no other
    # planted error may swap or relabel it.
    touched.update({samples[sample]["sample_id"], samples[contaminant]["sample_id"]})
    record = {
        "type": "contamination",
        "samples": [samples[sample]["sample_id"]],
        "contaminant": samples[contaminant]["sample_id"],
        "contaminant_individual": samples[contaminant]["individual_id"],
        "fraction": fraction,
    }
    return sample, contaminant, record


def plant_paralogs(
    chroms: list[str], positions: np.ndarray, count: int, rng: np.random.Generator
) -> tuple[np.ndarray, dict]:
    """Choose the sites that are two collapsed copies of a locus. Returns (site rows, record).

    ASSUMPTION: the second copy is fixed for the ALT allele in every individual and is read
    as often as the first, so these sites show about twice the depth and an excess of
    heterozygous calls: the two signals of collapsed paralogs in RAD data (O'Leary et al.
    2018; McKinney et al. 2017).
    """
    rows = np.sort(rng.choice(len(positions), size=count, replace=False))
    record = {
        "type": "paralog sites",
        "samples": [],
        "site_rows": rows.tolist(),
        "sites": [f"{chroms[i]}:{positions[i]}" for i in rows],  # CHROM:POS, as in the VCF
    }
    return rows, record
