"""Guards that decide whether a check has enough data to run (ticket 14)."""

NO_SITES = "no retained sites"
TOO_FEW_SITES = "too few sites to assess"  # the start of the status below T13


def too_few_sites(n_retained: int, thresholds: dict) -> str | None:
    """Why the sample and pair checks cannot run on n_retained sites, or None if they can.

    PARAMETER (DECISION, director, 2026-11-22): one minimum for all sample and pair checks,
    T13 min_retained_sites (starting value 1,000), counted over the whole dataset
    (ASSUMPTION: not per sampling group). Below it, kinship, concordance, F_HOM and
    missingness from so few sites are noise, so the checks report this instead of flags.
    """
    if n_retained == 0:
        return NO_SITES
    minimum = thresholds["min_retained_sites"]
    if n_retained < minimum:
        return f"{TOO_FEW_SITES} ({n_retained} retained, minimum {minimum})"
    return None
