"""Load and check the QC config file (TOML) that holds the thresholds T1 to T12."""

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


def load_config(path: Path) -> dict[str, float | int]:
    """Read the config file and return its thresholds, after checking that all are present,
    none are unknown (catches typos) and each has the right type."""
    try:
        with open(path, "rb") as handle:
            raw = tomllib.load(handle)
    except FileNotFoundError:
        raise QcInputError(f"config file not found: {path}") from None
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
    return dict(thresholds)
