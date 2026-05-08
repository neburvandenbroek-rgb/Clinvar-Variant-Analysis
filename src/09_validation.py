"""
09_validation.py
Benchmark reclassification rates against published literature figures and
estimate clinical utility at different precision thresholds.

Outputs: results/tables/benchmark_comparison.tsv
         results/tables/clinical_utility_estimates.tsv
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from src.utils.logging_utils import get_logger
from src.utils.storage import read_parquet

log = get_logger("09_validation")

# Literature benchmarks (hardcoded)
BENCHMARKS = {
    "favalli_2024_quarterly_rate": {
        "value": 0.0042,
        "description": "Favalli et al. (2024): 0.42%/quarter reclassification rate",
    },
    "kobayashi_2024_10yr_cumulative": {
        "value": 0.072,
        "description": "Kobayashi et al. (2024): 7.2% cumulative over 10 years",
    },
    "invitae_8_5yr_cumulative": {
        "value": 0.046,
        "description": "Invitae cohort: 4.6% cumulative over 8.5 years",
    },
    "sharo_downgrade_fraction": {
        "value": 0.577,
        "description": "Sharo et al.: 57.7% of reclassifications are downgrades (passive studies)",
    },
    "invitae_downgrade_fraction": {
        "value": 0.788,
        "description": "Invitae cohort: 78.8% of reclassifications are downgrades",
    },
}


def compute_quarterly_rate(cohort: pd.DataFrame) -> float:
    """Approximate quarterly reclassification rate from cohort."""
    reclassified = cohort["event_type"].isin(["downgrade", "upgrade"])
    total_quarters = cohort["time_to_event_months"].sum() / 3.0
    if total_quarters == 0:
        return np.nan
    return reclassified.sum() / total_quarters


def compute_cumulative_at_years(cohort: pd.DataFrame, years: float) -> float:
    """Fraction reclassified within years * 12 months."""
    months = years * 12
    reclassified = (
        cohort["event_type"].isin(["downgrade", "upgrade"]) &
        (cohort["time_to_event_months"] <= months)
    )
    return reclassified.mean()


def compute_downgrade_fraction(cohort: pd.DataFrame) -> float:
    """Fraction of reclassifications that are downgrades."""
    reclass = cohort[cohort["event_type"].isin(["downgrade", "upgrade"])]
    if len(reclass) == 0:
        return np.nan
    return (reclass["event_type"] == "downgrade").mean()


def clinical_utility_estimates(tables_dir: Path,
                                 cohort: pd.DataFrame) -> pd.DataFrame:
    """
    Estimate how many VUS would be flagged as 'actionable' at precision thresholds.
    Requires prediction_metrics.tsv to exist.
    """
    metrics_path = tables_dir / "prediction_metrics.tsv"
    if not metrics_path.exists():
        log.warning("prediction_metrics.tsv not found. Skipping clinical utility estimates.")
        return pd.DataFrame()

    metrics = pd.read_csv(metrics_path, sep="\t")
    n_vus = len(cohort)

    rows = []
    for thresh in [0.90, 0.99]:
        for _, row in metrics.iterrows():
            auc = row.get("macro_auc", np.nan)
            if np.isnan(auc):
                continue
            # Rough estimate: at precision threshold p, fraction flagged ≈ (1-p) / (1-AUC) * 0.5
            # (simplified illustrative formula; in practice use calibrated probabilities)
            frac_flagged = max(0, min(1, (1 - thresh) / max(1 - auc, 0.01) * 0.5))
            n_flagged = int(n_vus * frac_flagged)
            rows.append({
                "fold": row["fold"],
                "precision_threshold": thresh,
                "approx_frac_flagged": round(frac_flagged, 4),
                "approx_n_flagged": n_flagged,
                "macro_auc": auc,
            })
    return pd.DataFrame(rows)


def main():
    import argparse
    parser = argparse.ArgumentParser(description="Validate against published benchmarks")
    parser.add_argument("--config", default="config.yaml")
    args = parser.parse_args()

    with open(args.config) as f:
        cfg = yaml.safe_load(f)

    processed_dir = Path(cfg["paths"]["processed_dir"])
    tables_dir = Path(cfg["paths"]["results_tables_dir"])
    tables_dir.mkdir(parents=True, exist_ok=True)
    cohort_path = processed_dir / "vus_cohort.parquet"

    if not cohort_path.exists():
        log.error("vus_cohort.parquet not found. Run 05_cohort_definition.py first.")
        sys.exit(1)

    cohort = read_parquet(str(cohort_path))
    log.info(f"Cohort size: {len(cohort):,}")

    # Compute observed metrics
    quarterly_rate = compute_quarterly_rate(cohort)
    cum_10yr = compute_cumulative_at_years(cohort, 10.0)
    cum_8_5yr = compute_cumulative_at_years(cohort, 8.5)
    down_frac = compute_downgrade_fraction(cohort)

    observed = {
        "favalli_2024_quarterly_rate": quarterly_rate,
        "kobayashi_2024_10yr_cumulative": cum_10yr,
        "invitae_8_5yr_cumulative": cum_8_5yr,
        "sharo_downgrade_fraction": down_frac,
        "invitae_downgrade_fraction": down_frac,
    }

    # Build comparison table
    rows = []
    for key, bench in BENCHMARKS.items():
        obs = observed.get(key, np.nan)
        ref = bench["value"]
        ratio = obs / ref if (ref and not np.isnan(obs)) else np.nan
        flag = "WARNING" if (not np.isnan(ratio) and ratio > 2.0) else ""
        rows.append({
            "metric": key,
            "observed": round(obs, 5) if not np.isnan(obs) else np.nan,
            "published": ref,
            "ratio_obs_pub": round(ratio, 2) if not np.isnan(ratio) else np.nan,
            "description": bench["description"],
            "flag": flag,
        })
        log.info(f"  {key}: observed={obs:.4f}, published={ref:.4f}, "
                 f"ratio={ratio:.2f} {flag}")

    comparison_df = pd.DataFrame(rows)
    out1 = tables_dir / "benchmark_comparison.tsv"
    comparison_df.to_csv(out1, sep="\t", index=False)
    log.info(f"Saved benchmark comparison: {out1}")

    # Clinical utility
    utility_df = clinical_utility_estimates(tables_dir, cohort)
    if not utility_df.empty:
        out2 = tables_dir / "clinical_utility_estimates.tsv"
        utility_df.to_csv(out2, sep="\t", index=False)
        log.info(f"Saved clinical utility estimates: {out2}")
        log.info(f"\n{utility_df.to_string(index=False)}")

    log.info("09_validation done.")


if __name__ == "__main__":
    main()
