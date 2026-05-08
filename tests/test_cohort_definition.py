import pytest
from src.cohort_definition_helpers import assign_era, compute_variant_cohort_entry


def make_history(states: list, start_month: str = "2019-01") -> list:
    """Build a minimal history list from a list of macro-state strings."""
    year, month = int(start_month[:4]), int(start_month[5:7])
    history = []
    for state in states:
        history.append({
            "release_month": f"{year}-{month:02d}",
            "macro_state": state,
            "review_stars": 1,
            "n_submitters": 2,
        })
        month += 1
        if month > 12:
            month = 1
            year += 1
    return history


# ---- assign_era ----

def test_era1_before_v31():
    assert assign_era("2020-09") == "Era1"


def test_era2_at_v31():
    assert assign_era("2020-10") == "Era2"


def test_era2_before_v40():
    assert assign_era("2023-10") == "Era2"


def test_era3_at_v40():
    assert assign_era("2023-11") == "Era3"


def test_era3_after_v40():
    assert assign_era("2025-06") == "Era3"


# ---- compute_variant_cohort_entry ----

def test_never_vus_returns_none():
    history = make_history(["B", "B", "P"])
    assert compute_variant_cohort_entry(history) is None


def test_always_vus_is_censored():
    history = make_history(["V", "V", "V"])
    result = compute_variant_cohort_entry(history)
    assert result is not None
    assert result["event_type"] == "censored"


def test_vus_to_benign_is_downgrade():
    history = make_history(["V", "V", "B"])
    result = compute_variant_cohort_entry(history)
    assert result["event_type"] == "downgrade"
    assert result["time_to_event_months"] == 2


def test_vus_to_pathogenic_is_upgrade():
    history = make_history(["V", "P"])
    result = compute_variant_cohort_entry(history)
    assert result["event_type"] == "upgrade"
    assert result["time_to_event_months"] == 1


def test_min_followup_filter():
    """Variant with only 1 month of follow-up filtered when min is 2."""
    history = make_history(["V", "B"])
    assert compute_variant_cohort_entry(history, min_followup_months=3) is None


def test_competing_event_takes_first():
    """When both events could follow VUS, first chronologically wins."""
    history = make_history(["V", "V", "B", "P"])
    result = compute_variant_cohort_entry(history)
    assert result["event_type"] == "downgrade"
    assert result["time_to_event_months"] == 2


def test_entry_before_vus_is_ignored():
    """Benign before VUS should not count as downgrade."""
    history = make_history(["B", "V", "B"])
    result = compute_variant_cohort_entry(history)
    assert result["event_type"] == "downgrade"
    assert result["first_vus_month"] == history[1]["release_month"]


def test_era_at_entry_assigned():
    history = make_history(["V", "V"], start_month="2021-01")
    result = compute_variant_cohort_entry(history)
    assert result["era_at_entry"] == "Era2"
