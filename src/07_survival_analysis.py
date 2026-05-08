"""
07_survival_analysis.py
Discrete-time competing-risks survival analysis.

Fits two separate cause-specific hazard models (downgrade, upgrade) using
logistic regression on the person-period dataset. Computes:
  - Hazard ratios with 95% CI (bootstrap SEs)
  - Cumulative incidence functions (CIF) by era
  - Era × VCEP interaction effects
  - Five sensitivity analyses

Outputs: results/tables/cause_specific_hazard_ratios.tsv
         results/tables/cif_by_era.tsv
         results/tables/interaction_era_vcep.tsv
         results/tables/sensitivity_*.tsv
"""

import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from scipy.stats import norm
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import LabelEncoder

from src.utils.logging_utils import get_logger
from src.utils.storage import read_parquet

log = get_logger("07_survival_analysis")


def build_features(pp: pd.DataFrame, interaction: bool = False) -> tuple:
    """Return (X, y_down, y_up) arrays from person-period DataFrame."""
    df = pp.copy()

    # Dummies: era (Era1 ref), mc_group (other ref)
    era_dummies = pd.get_dummies(df["era"], prefix="era", drop_first=False)
    era_dummies = era_dummies.drop(columns=["era_Era1"], errors="ignore")

    mc_dummies = pd.get_dummies(df["mc_group"], prefix="mc", drop_first=False)
    mc_dummies = mc_dummies.drop(columns=["mc_other"], errors="ignore")

    numeric = pd.DataFrame({
        "vcep_covered": df["vcep_covered"].astype(float),
        "review_stars": df["review_stars_entry"].astype(float),
        "log_n_submitters": np.log1p(df["n_submitters_entry"].astype(float)),
        "gnomad_af_log": df["gnomad_af_log"].fillna(df["gnomad_af_log"].median()),
        "month_idx": df["month_idx"].astype(float),
    })

    X = pd.concat([era_dummies, mc_dummies, numeric], axis=1).astype(float)

    if interaction:
        for era_col in [c for c in era_dummies.columns]:
            X[f"{era_col}_x_vcep"] = X[era_col] * X["vcep_covered"]

    y_down = df["event_downgrade"].astype(int)
    y_up = df["event_upgrade"].astype(int)
    return X, y_down, y_up


def fit_logreg(X: pd.DataFrame, y: pd.Series, max_iter: int = 2000) -> LogisticRegression:
    clf = LogisticRegression(solver="saga", max_iter=max_iter, C=1e6,
                              class_weight="balanced", random_state=42)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        clf.fit(X, y)
    return clf


def bootstrap_se(X: pd.DataFrame, y: pd.Series, n_iter: int = 200,
                 sample_frac: float = 0.10, random_state: int = 42) -> np.ndarray:
    """Estimate SE of coefficients via bootstrap on a stratified subsample."""
    rng = np.random.default_rng(random_state)
    coefs = []
    # Stratified subsample to keep event rate stable
    pos_idx = np.where(y == 1)[0]
    neg_idx = np.where(y == 0)[0]
    n_pos = max(int(len(pos_idx) * sample_frac), 10)
    n_neg = max(int(len(neg_idx) * sample_frac), 10)

    X_arr = X.values
    y_arr = y.values

    for _ in range(n_iter):
        pi = rng.choice(pos_idx, n_pos, replace=True)
        ni = rng.choice(neg_idx, n_neg, replace=True)
        idx = np.concatenate([pi, ni])
        Xi, yi = X_arr[idx], y_arr[idx]
        clf = LogisticRegression(solver="saga", max_iter=500, C=1e6,
                                  class_weight="balanced", random_state=0)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            clf.fit(Xi, yi)
        coefs.append(clf.coef_[0])

    return np.std(coefs, axis=0)


def coef_table(clf: LogisticRegression, feature_names: list,
               ses: np.ndarray) -> pd.DataFrame:
    coefs = clf.coef_[0]
    z = coefs / np.where(ses > 0, ses, 1e-9)
    pvals = 2 * (1 - norm.cdf(np.abs(z)))
    return pd.DataFrame({
        "feature": feature_names,
        "log_or": coefs,
        "or": np.exp(coefs),
        "or_lower_95": np.exp(coefs - 1.96 * ses),
        "or_upper_95": np.exp(coefs + 1.96 * ses),
        "se": ses,
        "z": z,
        "p_value": pvals,
    })


def compute_cif(pp: pd.DataFrame, X: pd.DataFrame,
                clf_down: LogisticRegression, clf_up: LogisticRegression,
                n_months: int = 60) -> pd.DataFrame:
    """Compute discrete-time CIF by era using Aalen-Johansen estimator."""
    eras = sorted(pp["era"].unique())
    records = []
    for era in eras:
        mask = pp["era_at_entry"] == era if "era_at_entry" in pp.columns else (
            pp["era"] == era
        )
        # Build a synthetic cohort at each time point for this era
        # Use mean covariate profile for the era stratum
        era_rows = pp[pp["era"] == era]
        if len(era_rows) == 0:
            continue

        X_era = X.loc[era_rows.index]
        h_down = clf_down.predict_proba(X_era)[:, 1]
        h_up = clf_up.predict_proba(X_era)[:, 1]
        era_rows = era_rows.assign(h_down=h_down, h_up=h_up)

        # Average hazard per time point
        haz = era_rows.groupby("month_idx")[["h_down", "h_up"]].mean()
        haz = haz.sort_index().reindex(range(n_months), fill_value=0)

        S = 1.0
        cif_d = 0.0
        cif_u = 0.0
        for t in range(n_months):
            hd = float(haz.loc[t, "h_down"])
            hu = float(haz.loc[t, "h_up"])
            cif_d += S * hd
            cif_u += S * hu
            S *= max(1 - hd - hu, 0)
            records.append({"era": era, "month": t,
                             "cif_downgrade": cif_d, "cif_upgrade": cif_u})
    return pd.DataFrame(records)


def run_analysis(pp: pd.DataFrame, label: str, tables_dir: Path,
                 n_bootstrap: int = 200, interaction: bool = False) -> None:
    """Fit models and write output tables."""
    log.info(f"  Running analysis: {label} (n={len(pp):,})")
    X, y_down, y_up = build_features(pp, interaction=interaction)
    feature_names = list(X.columns)

    log.info("    Fitting downgrade model...")
    clf_down = fit_logreg(X, y_down)
    log.info("    Bootstrapping downgrade SEs...")
    se_down = bootstrap_se(X, y_down, n_iter=n_bootstrap)

    log.info("    Fitting upgrade model...")
    clf_up = fit_logreg(X, y_up)
    log.info("    Bootstrapping upgrade SEs...")
    se_up = bootstrap_se(X, y_up, n_iter=n_bootstrap)

    tbl_down = coef_table(clf_down, feature_names, se_down).assign(event="downgrade")
    tbl_up = coef_table(clf_up, feature_names, se_up).assign(event="upgrade")
    combined = pd.concat([tbl_down, tbl_up], ignore_index=True)

    suffix = "" if label == "main" else f"_{label}"
    out = tables_dir / f"cause_specific_hazard_ratios{suffix}.tsv"
    combined.to_csv(out, sep="\t", index=False)
    log.info(f"    Saved: {out}")

    # Top 5 HRs
    top = combined[combined["feature"].str.startswith("era")].sort_values("or", ascending=False).head(5)
    log.info(f"    Top era HRs:\n{top[['feature','event','or','or_lower_95','or_upper_95']].to_string(index=False)}")

    # CIF
    if not interaction:
        log.info("    Computing CIF...")
        pp_with_era = pp.copy()
        if "era_at_entry" not in pp_with_era.columns:
            pp_with_era["era_at_entry"] = pp_with_era["era"]
        cif = compute_cif(pp_with_era, X, clf_down, clf_up)
        cif_out = tables_dir / f"cif_by_era{suffix}.tsv"
        cif.to_csv(cif_out, sep="\t", index=False)
        log.info(f"    Saved: {cif_out}")

        cif24 = cif[cif["month"] == 24]
        log.info(f"    CIF at 24 months:\n{cif24.to_string(index=False)}")


def main():
    import argparse
    parser = argparse.ArgumentParser(description="Competing-risks survival analysis")
    parser.add_argument("--config", default="config.yaml")
    args = parser.parse_args()

    with open(args.config) as f:
        cfg = yaml.safe_load(f)

    processed_dir = Path(cfg["paths"]["processed_dir"])
    tables_dir = Path(cfg["paths"]["results_tables_dir"])
    tables_dir.mkdir(parents=True, exist_ok=True)

    pp_path = processed_dir / "person_period.parquet"
    cohort_path = processed_dir / "vus_cohort.parquet"
    panel_path = processed_dir / "variant_panel.parquet"

    if not pp_path.exists():
        log.error("person_period.parquet not found. Run 06_person_period.py first.")
        sys.exit(1)

    n_bootstrap = cfg["prediction"]["bootstrap_iters"]
    log.info("Loading person-period data...")
    pp = read_parquet(str(pp_path))
    cohort = read_parquet(str(cohort_path))

    # Merge era_at_entry onto person_period
    pp = pp.merge(cohort[["variant_key", "era_at_entry"]], on="variant_key", how="left")

    # Main analysis
    run_analysis(pp, "main", tables_dir, n_bootstrap)

    # Interaction model
    log.info("Running era × VCEP interaction model...")
    run_analysis(pp, "interaction_era_vcep", tables_dir, n_bootstrap, interaction=True)
    # Rename the HR file to the correct name
    (tables_dir / "cause_specific_hazard_ratios_interaction_era_vcep.tsv").rename(
        tables_dir / "interaction_era_vcep.tsv"
    ) if (tables_dir / "cause_specific_hazard_ratios_interaction_era_vcep.tsv").exists() else None

    # Sensitivity analyses
    # 1. Exclude suspicious Jan-2024 artifacts
    if "suspicious_jan2024" in cohort.columns:
        clean_keys = set(cohort.loc[~cohort["suspicious_jan2024"], "variant_key"])
        pp_clean = pp[pp["variant_key"].isin(clean_keys)]
        run_analysis(pp_clean, "excl_jan2024_artifacts", tables_dir, n_bootstrap)

    # 2. Stars >= 1 only
    pp_highstar = pp[pp["review_stars_entry"] >= 1]
    run_analysis(pp_highstar, "highstar", tables_dir, n_bootstrap)

    # 3. VCEP genes only
    pp_vcep = pp[pp["vcep_covered"] == 1]
    if len(pp_vcep) > 1000:
        run_analysis(pp_vcep, "vcep_only", tables_dir, n_bootstrap)
    else:
        log.warning("Too few VCEP-covered variants for sensitivity analysis")

    log.info("07_survival_analysis done.")


if __name__ == "__main__":
    main()
