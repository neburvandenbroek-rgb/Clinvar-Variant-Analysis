"""
Pure functions for VUS cohort definition.

Kept separate from the I/O script (05_cohort_definition.py) so that
unit tests can import without triggering file reads or writes.
"""

from typing import Optional


def assign_era(release_month: str,
               era2_start: str = "2020-10",
               era3_start: str = "2023-11") -> str:
    """Return 'Era1', 'Era2', or 'Era3' for a YYYY-MM string.

    Era1: before gnomAD v3.1 (< era2_start)
    Era2: gnomAD v3.1 to v4.0 (era2_start <= month < era3_start)
    Era3: gnomAD v4.0 onward (>= era3_start)
    """
    if release_month < era2_start:
        return "Era1"
    if release_month < era3_start:
        return "Era2"
    return "Era3"


def compute_variant_cohort_entry(
    history: list,
    min_followup_months: int = 1,
    era2_start: str = "2020-10",
    era3_start: str = "2023-11",
) -> Optional[dict]:
    """Compute cohort entry data for one variant from its full monthly history.

    Args:
        history: list of dicts sorted ascending by release_month, each with:
                 release_month (str YYYY-MM), macro_state (str B/V/P/Unknown),
                 review_stars (int), n_submitters (int)
        min_followup_months: skip variants with fewer at-risk months

    Returns:
        dict with keys:
            first_vus_month, event_type ('downgrade'|'upgrade'|'censored'),
            time_to_event_months, review_stars_entry, n_submitters_entry,
            era_at_entry
        or None if the variant was never in state V or has too little follow-up.

    The first chronological state change away from V wins.
    """
    # Find the first month in state V
    first_vus_idx = None
    for i, row in enumerate(history):
        if row["macro_state"] == "V":
            first_vus_idx = i
            break

    if first_vus_idx is None:
        return None

    first_vus_month = history[first_vus_idx]["release_month"]
    stars_at_entry = history[first_vus_idx].get("review_stars", 0)
    n_sub_at_entry = history[first_vus_idx].get("n_submitters", 1)

    # Walk forward from first VUS appearance
    at_risk_months = history[first_vus_idx:]
    if len(at_risk_months) < min_followup_months:
        return None

    event_type = "censored"
    time_to_event = len(at_risk_months) - 1  # index of last observation

    for t, row in enumerate(at_risk_months):
        if t == 0:
            continue  # skip entry month itself
        state = row["macro_state"]
        if state == "B":
            event_type = "downgrade"
            time_to_event = t
            break
        if state == "P":
            event_type = "upgrade"
            time_to_event = t
            break

    return {
        "first_vus_month": first_vus_month,
        "event_type": event_type,
        "time_to_event_months": time_to_event,
        "review_stars_entry": stars_at_entry,
        "n_submitters_entry": n_sub_at_entry,
        "era_at_entry": assign_era(first_vus_month, era2_start, era3_start),
    }
