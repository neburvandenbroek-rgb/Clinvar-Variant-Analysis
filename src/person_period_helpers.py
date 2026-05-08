"""
Pure functions for person-period dataset construction.

Kept separate from 06_person_period.py so unit tests can import without I/O.
"""

import pandas as pd


def expand_to_person_period(
    row: pd.Series,
    release_months: list,
    era_lookup: dict,
) -> pd.DataFrame:
    """Expand one cohort row into a person-period (interval) dataset.

    Each row in the output represents one at-risk interval (one calendar month).
    The final row carries the event flag; all preceding rows have flags = 0.

    Args:
        row: one row from vus_cohort.parquet with at minimum:
             variant_key, first_vus_month, event_type, time_to_event_months,
             mc_group, vcep_covered, gnomad_af_log, review_stars_entry,
             n_submitters_entry, pli_score, loeuf_score, chrom
        release_months: sorted list of all YYYY-MM strings in the study window
        era_lookup: dict mapping YYYY-MM → 'Era1'|'Era2'|'Era3'

    Returns:
        DataFrame with one row per at-risk interval (0..time_to_event_months inclusive).
    """
    first_month = row["first_vus_month"]
    n_intervals = int(row["time_to_event_months"]) + 1  # inclusive of event month
    event_type = row["event_type"]

    # Find the index of the first VUS month in the global release list
    try:
        start_idx = release_months.index(first_month)
    except ValueError:
        # first_vus_month not in release list — use closest available
        start_idx = next(
            (i for i, m in enumerate(release_months) if m >= first_month),
            len(release_months) - 1,
        )

    records = []
    for t in range(n_intervals):
        month_idx = start_idx + t
        if month_idx >= len(release_months):
            break
        cal_month = release_months[month_idx]
        is_last = (t == n_intervals - 1)

        records.append({
            "variant_key": row["variant_key"],
            "month_idx": t,
            "release_month": cal_month,
            "era": era_lookup.get(cal_month, "Era1"),
            "event_downgrade": int(is_last and event_type == "downgrade"),
            "event_upgrade": int(is_last and event_type == "upgrade"),
            "censored": int(is_last and event_type == "censored"),
            "mc_group": row.get("mc_group", "other"),
            "vcep_covered": int(bool(row.get("vcep_covered", False))),
            "gnomad_af_log": row.get("gnomad_af_log", float("nan")),
            "review_stars_entry": row.get("review_stars_entry", 0),
            "n_submitters_entry": row.get("n_submitters_entry", 1),
            "pli_score": row.get("pli_score", float("nan")),
            "loeuf_score": row.get("loeuf_score", float("nan")),
            "chrom": row.get("chrom", ""),
        })

    return pd.DataFrame(records)
