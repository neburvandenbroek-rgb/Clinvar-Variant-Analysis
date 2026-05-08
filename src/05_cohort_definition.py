"""
05_cohort_definition.py
Define the VUS study cohort from the longitudinal variant panel.

Memory-efficient: uses pyarrow filter pushdown to work only with VUS rows,
then fetches full trajectories for variants ever seen as VUS.

Output: data/processed/vus_cohort.parquet
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import yaml

from src.cohort_definition_helpers import compute_variant_cohort_entry
from src.utils.logging_utils import get_logger
from src.utils.storage import write_parquet

log = get_logger("05_cohort_definition")

COHORT_DTYPES = {
    "variant_key": "str",
    "first_vus_month": "str",
    "event_type": "str",
    "time_to_event_months": "int16",
    "era_at_entry": "str",
    "mc_group": "str",
    "review_stars_entry": "int8",
    "n_submitters_entry": "int16",
    "gnomad_af_log": "float32",
    "pli_score": "float32",
    "loeuf_score": "float32",
    "vcep_covered": "bool",
    "suspicious_jan2024": "bool",
}


def main():
    import argparse
    parser = argparse.ArgumentParser(description="Define VUS cohort")
    parser.add_argument("--config", default="config.yaml")
    args = parser.parse_args()

    with open(args.config) as f:
        cfg = yaml.safe_load(f)

    processed_dir = Path(cfg["paths"]["processed_dir"])
    panel_path = processed_dir / "variant_panel.parquet"
    out_path = processed_dir / "vus_cohort.parquet"

    if not panel_path.exists():
        log.error(f"variant_panel.parquet not found. Run 04_build_longitudinal.py first.")
        sys.exit(1)

    era2_start = cfg["eras"]["era2_start"]
    era3_start = cfg["eras"]["era3_start"]
    min_followup = cfg["cohort"]["min_followup_months"]

    # --- Load suspect keys from Jan-2024 schema QC ---
    interim_dir = Path(cfg["paths"]["interim_dir"])
    artifacts_path = interim_dir / "jan2024_schema_artifacts.parquet"
    suspect_keys: set = set()
    if artifacts_path.exists():
        suspect_df = pd.read_parquet(artifacts_path)
        suspect_keys = set(suspect_df["variant_key"])
        log.info(f"Loaded {len(suspect_keys):,} suspect Jan-2024 variant keys")

    # --- Filter pushdown: get variant_keys ever in state V ---
    log.info("Finding variants ever in state V (pyarrow filter pushdown)...")
    vus_rows = pd.read_parquet(
        panel_path,
        filters=[("macro_state", "==", "V")],
        columns=["variant_key"],
    )
    vus_keys = set(vus_rows["variant_key"].unique())
    log.info(f"  Variants ever VUS: {len(vus_keys):,}")

    # --- Load full trajectories for those variants ---
    log.info("Loading full trajectories for VUS variants...")
    panel = pd.read_parquet(
        panel_path,
        filters=[("variant_key", "in", list(vus_keys))],
        columns=["variant_key", "release_month", "macro_state",
                 "review_stars", "n_submitters", "mc_group",
                 "gnomad_af_log", "pli_score", "loeuf_score", "vcep_covered"],
    )
    panel = panel.sort_values(["variant_key", "release_month"])

    # --- Compute cohort entry per variant ---
    log.info("Computing cohort entries...")
    cohort_rows = []
    for vk, grp in panel.groupby("variant_key", sort=False):
        history = grp.rename(columns={
            "review_stars": "review_stars",
            "n_submitters": "n_submitters",
        }).to_dict("records")

        entry = compute_variant_cohort_entry(
            history, min_followup, era2_start, era3_start
        )
        if entry is None:
            continue

        # Carry forward annotations from first VUS row
        first_vus = grp[grp["macro_state"] == "V"].iloc[0]

        cohort_rows.append({
            **entry,
            "variant_key": vk,
            "mc_group": first_vus.get("mc_group", "other"),
            "gnomad_af_log": float(first_vus.get("gnomad_af_log", np.nan)),
            "pli_score": float(first_vus.get("pli_score", np.nan)),
            "loeuf_score": float(first_vus.get("loeuf_score", np.nan)),
            "vcep_covered": bool(first_vus.get("vcep_covered", False)),
            "suspicious_jan2024": vk in suspect_keys,
        })

    cohort = pd.DataFrame(cohort_rows)
    log.info(f"Cohort size: {len(cohort):,}")
    log.info(f"  Event distribution:\n{cohort['event_type'].value_counts().to_string()}")
    log.info(f"  Era distribution:\n{cohort['era_at_entry'].value_counts().to_string()}")

    write_parquet(cohort, str(out_path), schema_dtypes=COHORT_DTYPES)
    log.info(f"Wrote VUS cohort: {out_path}")


if __name__ == "__main__":
    main()
