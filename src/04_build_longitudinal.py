"""
04_build_longitudinal.py
Concatenate all per-release parquets into a single longitudinal variant panel,
then join external annotations.

Output: data/processed/variant_panel.parquet
Sorted by variant_key then release_month.
"""

import sys
from pathlib import Path

import pandas as pd
import yaml

from src.utils.logging_utils import get_logger
from src.utils.storage import read_parquet, write_parquet

log = get_logger("04_build_longitudinal")

PANEL_DTYPES = {
    "variant_key": "str",
    "chrom": "str",
    "pos": "int32",
    "ref": "str",
    "alt": "str",
    "macro_state": "str",
    "clnsig_raw": "str",
    "mc_group": "str",
    "clnvc": "str",
    "review_stars": "int8",
    "n_submitters": "int16",
    "geneinfo": "str",
    "release_month": "str",
    "gnomad_af": "float32",
    "gnomad_af_log": "float32",
    "pli_score": "float32",
    "loeuf_score": "float32",
    "vcep_covered": "bool",
}


def main():
    import argparse
    parser = argparse.ArgumentParser(description="Build longitudinal variant panel")
    parser.add_argument("--config", default="config.yaml")
    args = parser.parse_args()

    with open(args.config) as f:
        cfg = yaml.safe_load(f)

    interim_dir = Path(cfg["paths"]["interim_dir"])
    processed_dir = Path(cfg["paths"]["processed_dir"])
    processed_dir.mkdir(parents=True, exist_ok=True)

    interim_files = sorted(interim_dir.glob("clinvar_*.parquet"))
    if not interim_files:
        log.error(f"No interim parquets found in {interim_dir}. Run 02_parse_vcf.py first.")
        sys.exit(1)

    log.info(f"Concatenating {len(interim_files)} release files...")
    frames = []
    for p in interim_files:
        frames.append(pd.read_parquet(p))
    panel = pd.concat(frames, ignore_index=True)
    log.info(f"  Panel shape before annotation join: {panel.shape}")

    # Join annotations
    annotations_path = processed_dir / "annotations.parquet"
    if annotations_path.exists():
        log.info("Joining external annotations...")
        ann = read_parquet(str(annotations_path))
        panel = panel.merge(ann, on="variant_key", how="left")
    else:
        log.warning(
            f"Annotations file not found: {annotations_path}. "
            "Run 03_annotate_external.py for full feature set."
        )
        for col in ["gnomad_af", "gnomad_af_log", "pli_score", "loeuf_score"]:
            panel[col] = float("nan")
        panel["vcep_covered"] = False

    # Sort
    panel = panel.sort_values(["variant_key", "release_month"]).reset_index(drop=True)

    # QC: check ~40% VUS prevalence
    vus_frac = (panel["macro_state"] == "V").mean()
    log.info(f"  VUS fraction: {vus_frac:.1%} (expected ~40%)")
    if not (0.30 <= vus_frac <= 0.55):
        log.warning(f"VUS fraction {vus_frac:.1%} is outside expected range [30%, 55%]")

    state_dist = panel["macro_state"].value_counts().to_dict()
    log.info(f"  State distribution: {state_dist}")
    log.info(f"  Unique variants: {panel['variant_key'].nunique():,}")
    log.info(f"  Release months: {panel['release_month'].nunique()}")

    out_path = processed_dir / "variant_panel.parquet"
    write_parquet(panel, str(out_path), schema_dtypes=PANEL_DTYPES)
    log.info(f"Wrote variant panel: {out_path} ({panel.shape[0]:,} rows)")


if __name__ == "__main__":
    main()
