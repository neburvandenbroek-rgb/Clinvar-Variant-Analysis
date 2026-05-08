"""
ClinVar field parsing and classification schema utilities.

CLNSIG parsing order follows reference parser clnsig.h: more-specific substrings
are checked first to avoid false matches (e.g. 'Pathogenic' ⊂ 'Likely_pathogenic').
"""

from typing import Optional


# ---------------------------------------------------------------------------
# CLNSIG → macro-state
# ---------------------------------------------------------------------------

def parse_clnsig(raw_value: str, release_month: str = "",
                 schema_change_month: str = "2024-01") -> str:
    """Return macro-state 'B', 'V', 'P', or 'Unknown' from a CLNSIG raw string.

    Uses substring search (not exact match) so compound values such as
    'Pathogenic/Likely_pathogenic' are handled correctly.  Order matters:
    check the more-specific term before the shorter one it contains.
    """
    if not raw_value:
        return "Unknown"

    # Conflicting must be checked before any single-label to avoid
    # treating a conflict record as simply Pathogenic or Benign.
    if ("Conflicting" in raw_value or
            "conflicting" in raw_value):
        return "V"

    # Pathogenic arm — specific before generic
    if "Likely_pathogenic" in raw_value or "Likely pathogenic" in raw_value:
        return "P"
    if "Pathogenic" in raw_value or "pathogenic" in raw_value:
        return "P"

    # Benign arm — specific before generic
    if "Likely_benign" in raw_value or "Likely benign" in raw_value:
        return "B"
    if "Benign" in raw_value or "benign" in raw_value:
        return "B"

    # VUS
    if ("Uncertain_significance" in raw_value or
            "Uncertain significance" in raw_value or
            "uncertain" in raw_value.lower()):
        return "V"

    return "Unknown"


# ---------------------------------------------------------------------------
# CLNREVSTAT → review stars
# ---------------------------------------------------------------------------

DEFAULT_STAR_MAP = {
    "no_assertion_criteria_provided": 0,
    "no_assertion_provided": 0,
    "no_classifications_from_unflagged_records": 0,
    "criteria_provided,_single_submitter": 1,
    "criteria_provided,_conflicting_classifications": 1,
    "criteria_provided,_multiple_submitters,_no_conflicts": 2,
    "reviewed_by_expert_panel": 3,
    "practice_guideline": 4,
}


def parse_review_stars(clnrevstat: str,
                       star_map: Optional[dict] = None) -> int:
    """Map a CLNREVSTAT string to an integer 0–4.

    Normalises the raw string (lowercase, strip whitespace) before lookup.
    Returns 0 for unrecognised values.
    """
    if star_map is None:
        star_map = DEFAULT_STAR_MAP
    key = clnrevstat.strip().lower()
    return star_map.get(key, 0)


# ---------------------------------------------------------------------------
# MC field → molecular consequence
# ---------------------------------------------------------------------------

LOF_TERMS = {
    "frameshift_variant",
    "stop_gained",
    "stop_lost",
    "start_lost",
    "splice_donor_variant",
    "splice_acceptor_variant",
    "transcript_ablation",
}

MISSENSE_TERMS = {"missense_variant"}
SYNONYMOUS_TERMS = {"synonymous_variant"}
SPLICE_TERMS = {"splice_region_variant"}


def parse_molecular_consequence(mc_field: str) -> str:
    """Extract the SO term label from an MC INFO value.

    MC format: 'SO:0001583|missense_variant' or pipe-separated multiples.
    Returns the label of the first entry, or '' if the field is absent.
    """
    if not mc_field:
        return ""
    # Take the first entry when multiple consequences are listed
    first = mc_field.split(",")[0]
    parts = first.split("|")
    return parts[1].strip() if len(parts) >= 2 else parts[0].strip()


def collapse_mc_to_group(so_term: str) -> str:
    """Collapse a fine-grained SO term to one of: lof, missense, synonymous, splice, other."""
    if so_term in LOF_TERMS:
        return "lof"
    if so_term in MISSENSE_TERMS:
        return "missense"
    if so_term in SYNONYMOUS_TERMS:
        return "synonymous"
    if so_term in SPLICE_TERMS:
        return "splice"
    return "other"
