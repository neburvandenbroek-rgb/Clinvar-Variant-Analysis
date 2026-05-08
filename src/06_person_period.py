"""
06_person_period.py
Expand VUS cohort to a person-period (interval) dataset for discrete-time
competing-risks modelling.

Output: data/processed/person_period.parquet
"""

import sys
from pathlib import Path

import pandas as pd
import yaml

from src.person_period_helpers import expand_to_person_period
from src.utils.logging_utils import get_logger
from src.utils.storage import write_parquet

log = get_logger("06_person_period")

PP_DTYPES = {
    "variant_key": "str",
    "month_idx": "int16",
    "release_month": "str",
    "era": "str",
    "event_downgrade": "int8",
    "event_upgrade": "int8",
    "censored": "int8",
    "mc_group": "str",
    "vcep_covered": "int8",
    "gnomad_af_log": "float32",
    "review_stars_entry": "int8",
    "n_submitters_entry": "int16",
    "pli_score": "float32",
    "loeuf_score": "float32",
    "chrom": "str",
}


def build_era_lookup(release_months: list, era2_start: str, era3_start: str) -> dict:
    lookup = {}
    for m in release_months:
        if m < era2_start:
            lookup[m] = "Era1"
        elif m < era3_start:
            lookup[m] = "Era2"
        else:
            lookup[m] = "Era3"
    return lookup


def main():
    import argparse
    parser = argparse.ArgumentParser(description="Build person-period dataset")
    parser.add_argument("--config", default="config.yaml")
    args = parser.parse_args()

    with open(args.config) as f:
        cfg = yaml.safe_load(f)

    processed_dir = Path(cfg["paths"]["processed_dir"])
    cohort_path = processed_dir / "vus_cohort.parquet"
    panel_path = processed_dir / "variant_panel.parquet"
    out_path = processed_dir / "person_period.parquet"

    for p, name in [(cohort_path, "vus_cohort"), (panel_path, "variant_panel")]:
        if not p.exists():
            log.error(f"{name}.parquet not found. Run prerequisite scripts first.")
            sys.exit(1)

    # Build sorted release_months list from panel
    log.info("Building release months list from variant panel...")
    release_months = sorted(
        pd.read_parquet(panel_path, columns=["release_month"])["release_month"].unique()
    )
    log.info(f"  {len(release_months)} monthly releases: {release_months[0]} – {release_months[-1]}")

    era_lookup = build_era_lookup(
        release_months,
        cfg["eras"]["era2_start"],
        cfg["eras"]["era3_start"],
    )

    cohort = pd.read_parquet(cohort_path)
    log.info(f"Expanding {len(cohort):,} cohort members to person-period format...")

    # Add chrom from variant_key
    cohort["chrom"] = cohort["variant_key"].str.split(":").str[0]

    chunks = []
    for _, row in cohort.iterrows():
        chunks.append(expand_to_person_period(row, release_months, era_lookup))

    person_period = pd.concat(chunks, ignore_index=True)
    log.info(f"  Person-period rows: {len(person_period):,}")

    expected_rows = int((cohort["time_to_event_months"] + 1).sum())
    actual_rows = len(person_period)
    if abs(actual_rows - expected_rows) > 100:
        log.warning(f"Row count mismatch: expected ~{expected_rows}, got {actual_rows}")

    write_parquet(person_period, str(out_path), schema_dtypes=PP_DTYPES)
    log.info(f"Wrote person-period dataset: {out_path}")


if __name__ == "__main__":
    main()
