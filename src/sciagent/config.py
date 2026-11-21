"""Load and check the QC config file (TOML) that holds the thresholds T1 to T12."""

import math
import tomllib
from pathlib import Path

from sciagent.errors import QcInputError

# The thresholds every QC config must define, and their type. The meaning of each is
# documented in config/qc_default.toml and in the spec's threshold table.
THRESHOLD_TYPES = {
    "min_genotype_depth": int,  # T1
    "max_site_depth_multiplier": float,  # T2
    "min_site_call_rate": float,  # T3
    "min_maf": float,  # T4
    "het_excess_p": float,  # T5
    "lax_sample_missingness": float,  # T6
    "max_sample_missingness": float,  # T7
    "het_outlier_mads": float,  # T8
    "king_duplicate_min": float,  # T9
    "king_first_degree_min": float,  # T9
    "king_second_degree_min": float,  # T9
    "king_third_degree_min": float,  # T9
    "min_replicate_concordance": float,  # T10
    "extreme_kinship_median": float,  # T11
    "min_group_size": int,  # T12
}

# The range of values each threshold can possibly take (not a recommended range): a value
# outside it is a typo or a mistake, for example 90 instead of 0.90. None = no upper limit.
THRESHOLD_RANGES = {
    "min_genotype_depth": (0, None),  # a read depth
    "max_site_depth_multiplier": (0, None),
    "min_site_call_rate": (0, 1),  # a share of samples
    "min_maf": (0, 0.5),  # a minor allele frequency is at most 0.5
    "het_excess_p": (0, 1),  # a p-value
    "lax_sample_missingness": (0, 1),  # a share of sites
    "max_sample_missingness": (0, 1),
    "het_outlier_mads": (0, None),
    "king_duplicate_min": (0, 0.5),  # KING kinship is at most 0.5
    "king_first_degree_min": (0, 0.5),
    "king_second_degree_min": (0, 0.5),
    "king_third_degree_min": (0, 0.5),
    "min_replicate_concordance": (0, 1),  # a share of genotypes
    "extreme_kinship_median": (-1, 0.5),  # KING-robust kinship can be negative
    "min_group_size": (1, None),  # a number of individuals (replicates count once)
}


def load_config(path: Path) -> dict[str, float | int]:
    """Read the config file and return its thresholds, after checking that all are present,
    none are unknown (catches typos) and each has the right type."""
    try:
        with open(path, "rb") as handle:
            raw = tomllib.load(handle)
    except FileNotFoundError:
        raise QcInputError(f"config file not found: {path}") from None
    except OSError as error:
        raise QcInputError(f"config file {path} cannot be read: {error}") from None
    except tomllib.TOMLDecodeError as error:
        raise QcInputError(f"config file {path} is not valid TOML: {error}") from None

    # Anything outside [thresholds] would be ignored, so a misplaced setting is refused.
    unknown_sections = sorted(set(raw) - {"thresholds"})
    if unknown_sections:
        raise QcInputError(
            f"config file {path} has unknown sections or keys outside [thresholds]: "
            f"{', '.join(unknown_sections)}"
        )

    thresholds = raw.get("thresholds")
    if not isinstance(thresholds, dict):
        raise QcInputError(f"config file {path} needs a [thresholds] section")

    # Report missing and unknown names together: a typo usually causes both at once.
    missing = sorted(set(THRESHOLD_TYPES) - set(thresholds))
    unknown = sorted(set(thresholds) - set(THRESHOLD_TYPES))
    problems = []
    if missing:
        problems.append(f"missing thresholds: {', '.join(missing)}")
    if unknown:
        problems.append(f"unknown thresholds (check the spelling): {', '.join(unknown)}")
    if problems:
        raise QcInputError(
            f"config file {path} has {'; '.join(problems)}. "
            "See config/qc_default.toml for the full list."
        )

    for name, expected_type in THRESHOLD_TYPES.items():
        value = thresholds[name]
        # An int is fine where a float is expected (for example 2 instead of 2.0), but a
        # float is not fine where an int is expected, and a bool is never a number here.
        ok = isinstance(value, expected_type) or (expected_type is float and isinstance(value, int))
        if isinstance(value, bool) or not ok:
            raise QcInputError(
                f"config file {path}: threshold {name} must be a {expected_type.__name__}, "
                f"got {value!r}"
            )
        low, high = THRESHOLD_RANGES[name]
        # math.isfinite refuses nan and inf, which would make every comparison meaningless.
        if not math.isfinite(value) or value < low or (high is not None and value > high):
            allowed = f"{low} to {high}" if high is not None else f"at least {low}"
            raise QcInputError(
                f"config file {path}: threshold {name} = {value!r} is not possible; "
                f"allowed: {allowed}"
            )
    return dict(thresholds)
