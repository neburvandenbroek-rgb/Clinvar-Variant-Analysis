import pytest
from src.utils.clinvar_schema import (
    parse_clnsig,
    parse_review_stars,
    parse_molecular_consequence,
    collapse_mc_to_group,
)


# ---- parse_clnsig ----

def test_vus_maps_to_V():
    assert parse_clnsig("Uncertain_significance") == "V"


def test_uncertain_significance_spaces():
    assert parse_clnsig("Uncertain significance") == "V"


def test_benign_maps_to_B():
    assert parse_clnsig("Benign") == "B"


def test_likely_benign_maps_to_B():
    assert parse_clnsig("Likely_benign") == "B"


def test_pathogenic_maps_to_P():
    assert parse_clnsig("Pathogenic") == "P"


def test_likely_pathogenic_maps_to_P():
    assert parse_clnsig("Likely_pathogenic") == "P"


def test_compound_pathogenic_likely_pathogenic():
    """Compound value should not false-match to plain Pathogenic."""
    result = parse_clnsig("Pathogenic/Likely_pathogenic")
    assert result == "P"


def test_conflicting_maps_to_V():
    assert parse_clnsig("Conflicting_interpretations_of_pathogenicity") == "V"


def test_conflicting_lowercase():
    assert parse_clnsig("conflicting interpretations of pathogenicity") == "V"


def test_empty_returns_unknown():
    assert parse_clnsig("") == "Unknown"


def test_unknown_string_returns_unknown():
    assert parse_clnsig("not_a_real_classification") == "Unknown"


def test_post_2024_uncertain_significance():
    assert parse_clnsig("Uncertain significance", release_month="2024-03") == "V"


# ---- parse_review_stars ----

def test_review_stars_no_assertion_is_0():
    assert parse_review_stars("no_assertion_criteria_provided") == 0


def test_review_stars_single_submitter_is_1():
    assert parse_review_stars("criteria_provided,_single_submitter") == 1


def test_review_stars_multiple_no_conflicts_is_2():
    assert parse_review_stars("criteria_provided,_multiple_submitters,_no_conflicts") == 2


def test_review_stars_expert_panel_is_3():
    assert parse_review_stars("reviewed_by_expert_panel") == 3


def test_review_stars_practice_guideline_is_4():
    assert parse_review_stars("practice_guideline") == 4


def test_review_stars_unknown_returns_0():
    assert parse_review_stars("some_new_category") == 0


# ---- parse_molecular_consequence ----

def test_mc_missense():
    assert parse_molecular_consequence("SO:0001583|missense_variant") == "missense_variant"


def test_mc_frameshift():
    assert parse_molecular_consequence("SO:0001589|frameshift_variant") == "frameshift_variant"


def test_mc_multiple_takes_first():
    mc = "SO:0001583|missense_variant,SO:0001589|frameshift_variant"
    assert parse_molecular_consequence(mc) == "missense_variant"


def test_mc_empty_returns_empty():
    assert parse_molecular_consequence("") == ""


# ---- collapse_mc_to_group ----

def test_mc_missense_group():
    assert collapse_mc_to_group("missense_variant") == "missense"


def test_mc_frameshift_is_lof():
    assert collapse_mc_to_group("frameshift_variant") == "lof"


def test_mc_stop_gained_is_lof():
    assert collapse_mc_to_group("stop_gained") == "lof"


def test_mc_synonymous():
    assert collapse_mc_to_group("synonymous_variant") == "synonymous"


def test_mc_splice_region():
    assert collapse_mc_to_group("splice_region_variant") == "splice"


def test_mc_unknown_is_other():
    assert collapse_mc_to_group("intergenic_variant") == "other"
