import pandas as pd
import pytest
from src.person_period_helpers import expand_to_person_period


# Build a minimal release_months list and era_lookup spanning 2019–2026
def _build_release_months():
    months = []
    for year in range(2019, 2027):
        for month in range(1, 13):
            months.append(f"{year}-{month:02d}")
    return months


RELEASE_MONTHS = _build_release_months()

ERA_LOOKUP = {
    m: ("Era1" if m < "2020-10" else ("Era2" if m < "2023-11" else "Era3"))
    for m in RELEASE_MONTHS
}


def _base_row(**kwargs):
    defaults = {
        "variant_key": "1:100:A:G",
        "first_vus_month": "2019-01",
        "event_type": "censored",
        "time_to_event_months": 3,
        "mc_group": "missense",
        "vcep_covered": False,
        "gnomad_af_log": -3.0,
        "review_stars_entry": 1,
        "n_submitters_entry": 2,
        "pli_score": 0.9,
        "loeuf_score": 0.3,
        "chrom": "1",
    }
    defaults.update(kwargs)
    return pd.Series(defaults)


def test_downgrade_event_row_count():
    """4 months to downgrade → 5 rows (indices 0–4)."""
    row = _base_row(event_type="downgrade", time_to_event_months=4)
    df = expand_to_person_period(row, RELEASE_MONTHS, ERA_LOOKUP)
    assert len(df) == 5
    assert df.iloc[-1]["event_downgrade"] == 1
    assert df.iloc[0]["event_downgrade"] == 0
    assert df.iloc[-1]["event_upgrade"] == 0


def test_upgrade_event_last_row():
    row = _base_row(event_type="upgrade", time_to_event_months=2)
    df = expand_to_person_period(row, RELEASE_MONTHS, ERA_LOOKUP)
    assert len(df) == 3
    assert df.iloc[-1]["event_upgrade"] == 1
    assert df.iloc[-1]["event_downgrade"] == 0
    assert df.iloc[-1]["censored"] == 0


def test_censored_last_row():
    row = _base_row(event_type="censored", time_to_event_months=5)
    df = expand_to_person_period(row, RELEASE_MONTHS, ERA_LOOKUP)
    assert df.iloc[-1]["censored"] == 1
    assert df["event_downgrade"].sum() == 0
    assert df["event_upgrade"].sum() == 0


def test_only_one_event_flag_set_per_row():
    row = _base_row(event_type="downgrade", time_to_event_months=3)
    df = expand_to_person_period(row, RELEASE_MONTHS, ERA_LOOKUP)
    # Each row should have at most one flag set to 1
    flag_sums = df[["event_downgrade", "event_upgrade", "censored"]].sum(axis=1)
    assert (flag_sums <= 1).all()


def test_era_assignment_spans_boundary():
    """Variant entering Era1 (Aug 2020) survives to Oct 2020 should show Era2."""
    row = _base_row(first_vus_month="2020-08", event_type="censored",
                    time_to_event_months=5)
    df = expand_to_person_period(row, RELEASE_MONTHS, ERA_LOOKUP)
    # Month 0 = Aug 2020 → Era1; Month 2 = Oct 2020 → Era2
    assert df.iloc[0]["era"] == "Era1"
    assert df.iloc[2]["era"] == "Era2"


def test_month_idx_starts_at_zero():
    row = _base_row(time_to_event_months=3)
    df = expand_to_person_period(row, RELEASE_MONTHS, ERA_LOOKUP)
    assert list(df["month_idx"]) == [0, 1, 2, 3]


def test_columns_present():
    row = _base_row()
    df = expand_to_person_period(row, RELEASE_MONTHS, ERA_LOOKUP)
    required = {"variant_key", "month_idx", "release_month", "era",
                "event_downgrade", "event_upgrade", "censored",
                "mc_group", "vcep_covered", "gnomad_af_log",
                "review_stars_entry", "n_submitters_entry", "chrom"}
    assert required.issubset(set(df.columns))
