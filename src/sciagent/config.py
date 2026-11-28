"""Load and check the QC config file (TOML) that holds the thresholds T1 to T18 (T18 and the
floor on the scaled MAD for T8 are optional)."""

import math
import tomllib
from pathlib import Path

from sciagent.chromosomes import load_chromosome_selection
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
    "het_outlier_min_scaled_mad": float,  # T8 floor (optional)
    "king_duplicate_min": float,  # T9
    "king_first_degree_min": float,  # T9
    "king_second_degree_min": float,  # T9
    "king_third_degree_min": float,  # T9
    "min_replicate_concordance": float,  # T10
    "extreme_kinship_median": float,  # T11
    "min_group_size": int,  # T12
    "min_retained_sites": int,  # T13
    "pca_ld_window": int,  # T14 (PCA only)
    "pca_ld_step": int,  # T14
    "pca_ld_max_r2": float,  # T14
    "pca_min_individuals": int,  # T15
    "het_flag_min_depth": int,  # T16
    "min_shared_sites": int,  # T17
    "extreme_kinship_relative_mads": float,  # T18 (optional)
    "duplicate_min_concordance": float,  # T19
}

# The T-number of each threshold in the spec's threshold table, used in reports.
THRESHOLD_LABELS = {
    "min_genotype_depth": "T1",
    "max_site_depth_multiplier": "T2",
    "min_site_call_rate": "T3",
    "min_maf": "T4",
    "het_excess_p": "T5",
    "lax_sample_missingness": "T6",
    "max_sample_missingness": "T7",
    "het_outlier_mads": "T8",
    "het_outlier_min_scaled_mad": "T8 floor",
    "king_duplicate_min": "T9",
    "king_first_degree_min": "T9",
    "king_second_degree_min": "T9",
    "king_third_degree_min": "T9",
    "min_replicate_concordance": "T10",
    "extreme_kinship_median": "T11",
    "min_group_size": "T12",
    "min_retained_sites": "T13",
    "pca_ld_window": "T14 window",
    "pca_ld_step": "T14 step",
    "pca_ld_max_r2": "T14 r²",
    "pca_min_individuals": "T15",
    "het_flag_min_depth": "T16",
    "min_shared_sites": "T17",
    "extreme_kinship_relative_mads": "T18",
    "duplicate_min_concordance": "T19",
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
    # An F_HOM spread is far below 1; above 1 is a typo (DECISION, director, 2026-11-22).
    "het_outlier_min_scaled_mad": (0, 1),
    "king_duplicate_min": (0, 0.5),  # KING kinship is at most 0.5
    "king_first_degree_min": (0, 0.5),
    "king_second_degree_min": (0, 0.5),
    "king_third_degree_min": (0, 0.5),
    "min_replicate_concordance": (0, 1),  # a share of genotypes
    "extreme_kinship_median": (-1, 0.5),  # KING-robust kinship can be negative
    "min_group_size": (1, None),  # a number of individuals (replicates count once)
    "min_retained_sites": (1, None),  # a number of sites
    "pca_ld_window": (2, None),  # SNPs; a window holds at least one pair
    "pca_ld_step": (1, None),  # SNPs
    "pca_ld_max_r2": (0, 1),  # an r² is between 0 and 1
    "pca_min_individuals": (4, None),  # PC1 to PC3 are drawn, so at least 4 individuals
    "het_flag_min_depth": (1, None),  # a read depth
    "min_shared_sites": (1, None),  # a number of sites
    "extreme_kinship_relative_mads": (0, None),  # k scaled MADs; 0 = the absolute rule
    "duplicate_min_concordance": (0, 1),  # a share of genotypes
}


# Optional thresholds and the value used when a config leaves them out.
# PARAMETER (DECISION, director, 2026-11-22): a floor on the scaled MAD of the heterozygosity
# outlier rule (T8); 0 = no floor, so a config without it behaves as before ticket 13.
# PARAMETER (DECISION, director, 2026-11-24; ticket 24): T18, k of the relative rule for the
# extreme kinship pattern; 0 = the absolute rule (T11), so a config without it is unchanged
# (DECISION, director, 2026-11-25, ticket 26: also now that the default config sets T18 = 3).
OPTIONAL_THRESHOLDS = {"het_outlier_min_scaled_mad": 0.0, "extreme_kinship_relative_mads": 0.0}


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

    # Anything outside [thresholds], [sample_sheet] and [chromosomes] would be ignored, so a
    # misplaced setting is refused.
    unknown_sections = sorted(set(raw) - {"thresholds", "sample_sheet", "chromosomes"})
    if unknown_sections:
        raise QcInputError(
            f"config file {path} has unknown sections or keys outside [thresholds], "
            f"[sample_sheet] and [chromosomes]: {', '.join(unknown_sections)}"
        )
    load_chromosome_selection(path)  # checks the optional [chromosomes] table (ticket 16)

    if not isinstance(raw.get("sample_sheet", {}), dict):
        raise QcInputError(f"config file {path}: sample_sheet must be a [sample_sheet] section")

    thresholds = raw.get("thresholds")
    if not isinstance(thresholds, dict):
        raise QcInputError(f"config file {path} needs a [thresholds] section")

    # A config written before ticket 30 has no T19: it takes T10's value, so the config
    # behaves as before (and an older report's config can still be checked).
    if "duplicate_min_concordance" not in thresholds and "min_replicate_concordance" in thresholds:
        thresholds = {
            **thresholds,
            "duplicate_min_concordance": thresholds["min_replicate_concordance"],
        }

    # Report missing and unknown names together: a typo usually causes both at once.
    missing = sorted(set(THRESHOLD_TYPES) - set(thresholds) - set(OPTIONAL_THRESHOLDS))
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

    thresholds = {**OPTIONAL_THRESHOLDS, **thresholds}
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


def load_expected_groups(path: Path) -> list[str] | None:
    """The optional [sample_sheet] expected_sampling_groups list of the QC config.

    DECISION (director, 2026-11-21): a sampling group in the sheet that is not on this list
    is a finding ("unknown sampling group"). None when the config has no list: the check
    does not run, and the report says so. (The rest of the file is checked by load_config.)
    """
    with Path(path).open("rb") as handle:
        section = tomllib.load(handle).get("sample_sheet", {})
    unknown = sorted(set(section) - {"expected_sampling_groups"})
    if unknown:
        raise QcInputError(f"config file {path}: unknown keys in [sample_sheet]: {unknown}")
    groups = section.get("expected_sampling_groups")
    if groups is None:
        return None
    if not isinstance(groups, list) or not all(isinstance(g, str) and g for g in groups):
        raise QcInputError(
            f"config file {path}: expected_sampling_groups must be a list of group names"
        )
    return groups
