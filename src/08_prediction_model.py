"""
08_prediction_model.py
Three-class 24-month reclassification prediction model.

Outcomes: 0 = remains VUS, 1 = downgraded, 2 = upgraded (within 24 months)
Sequential forward CV: train Era1 → test Era2; train Era1+2 → test Era3

Models: RandomForestClassifier (primary) + XGBClassifier (comparison)
Evaluation: per-class AUC-ROC, macro-AUC, SHAP feature importance

Outputs: results/tables/prediction_metrics.tsv
         results/tables/shap_importance.tsv
"""

import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from src.utils.logging_utils import get_logger
from src.utils.storage import read_parquet

log = get_logger("08_prediction_model")


def build_prediction_features(cohort: pd.DataFrame,
                               horizon_months: int = 24) -> pd.DataFrame:
    """Build feature matrix and three-class outcome from the cohort."""
    df = cohort.copy()

    # Outcome: 0=VUS, 1=downgrade, 2=upgrade within horizon_months
    df["outcome_24mo"] = 0
    df.loc[(df["event_type"] == "downgrade") &
           (df["time_to_event_months"] <= horizon_months), "outcome_24mo"] = 1
    df.loc[(df["event_type"] == "upgrade") &
           (df["time_to_event_months"] <= horizon_months), "outcome_24mo"] = 2

    # Encode mc_group
    mc_dummies = pd.get_dummies(df["mc_group"], prefix="mc")
    if "mc_other" in mc_dummies.columns:
        mc_dummies = mc_dummies.drop(columns=["mc_other"])

    # Encode era_at_entry
    era_dummies = pd.get_dummies(df["era_at_entry"], prefix="era")
    if "era_Era1" in era_dummies.columns:
        era_dummies = era_dummies.drop(columns=["era_Era1"])

    features = pd.DataFrame({
        "gnomad_af_log": df["gnomad_af_log"].fillna(-9.0),
        "pli_score": df["pli_score"].fillna(df["pli_score"].median()),
        "loeuf_score": df["loeuf_score"].fillna(df["loeuf_score"].median()),
        "vcep_covered": df["vcep_covered"].astype(float),
        "review_stars": df["review_stars_entry"].astype(float),
        "log_n_submitters": np.log1p(df["n_submitters_entry"].astype(float)),
    })
    features = pd.concat([features, mc_dummies, era_dummies], axis=1)
    features["outcome_24mo"] = df["outcome_24mo"].values
    features["era_at_entry"] = df["era_at_entry"].values
    return features


def evaluate_model(clf, X_test: pd.DataFrame, y_test: pd.Series,
                   label: str) -> dict:
    """Compute per-class and macro AUC-ROC."""
    from sklearn.metrics import roc_auc_score
    from sklearn.preprocessing import label_binarize

    classes = sorted(y_test.unique())
    proba = clf.predict_proba(X_test)

    y_bin = label_binarize(y_test, classes=range(3))
    results = {"fold": label}
    macro_aucs = []

    for i, cls_name in enumerate(["remains_vus", "downgrade", "upgrade"]):
        if i >= proba.shape[1]:
            continue
        if y_bin[:, i].sum() == 0:
            continue
        try:
            auc = roc_auc_score(y_bin[:, i], proba[:, i])
            results[f"auc_{cls_name}"] = round(auc, 4)
            macro_aucs.append(auc)
        except Exception:
            pass

    results["macro_auc"] = round(np.mean(macro_aucs), 4) if macro_aucs else np.nan
    log.info(f"  {label}: macro-AUC={results['macro_auc']:.4f}")
    if results["macro_auc"] < 0.7:
        log.warning(f"  macro-AUC {results['macro_auc']:.4f} < 0.7 — possible data issue")
    return results


def run_shap(clf, X_train: pd.DataFrame, tables_dir: Path) -> None:
    """Compute SHAP feature importance and save to TSV."""
    try:
        import shap
        log.info("  Computing SHAP values...")
        explainer = shap.TreeExplainer(clf)
        # Sample for speed
        X_sample = X_train.sample(min(2000, len(X_train)), random_state=42)
        shap_values = explainer.shap_values(X_sample)
        # For multi-class, shap_values is a list; take mean absolute across classes
        if isinstance(shap_values, list):
            mean_abs = np.mean([np.abs(sv).mean(axis=0) for sv in shap_values], axis=0)
        else:
            mean_abs = np.abs(shap_values).mean(axis=0)
        shap_df = pd.DataFrame({
            "feature": X_train.columns,
            "mean_abs_shap": mean_abs,
        }).sort_values("mean_abs_shap", ascending=False)
        out = tables_dir / "shap_importance.tsv"
        shap_df.to_csv(out, sep="\t", index=False)
        log.info(f"  Saved SHAP importance: {out}")
        log.info(f"  Top 5:\n{shap_df.head().to_string(index=False)}")
    except ImportError:
        log.warning("SHAP not installed. Skipping SHAP analysis.")
    except Exception as e:
        log.warning(f"SHAP failed: {e}")


def main():
    import argparse
    parser = argparse.ArgumentParser(description="Train 24-month reclassification predictor")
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

    from sklearn.ensemble import RandomForestClassifier
    try:
        from xgboost import XGBClassifier
        has_xgb = True
    except ImportError:
        log.warning("XGBoost not available. Skipping XGB model.")
        has_xgb = False

    horizon = cfg["prediction"]["horizon_months"]
    rf_n = cfg["prediction"]["rf_n_estimators"]
    xgb_n = cfg["prediction"]["xgb_n_estimators"]

    cohort = read_parquet(str(cohort_path))
    log.info(f"Cohort size: {len(cohort):,}")

    features_df = build_prediction_features(cohort, horizon)
    feature_cols = [c for c in features_df.columns
                    if c not in ("outcome_24mo", "era_at_entry")]

    era1 = features_df["era_at_entry"] == "Era1"
    era2 = features_df["era_at_entry"] == "Era2"
    era3 = features_df["era_at_entry"] == "Era3"

    metrics_rows = []

    for model_name, make_clf in [
        ("RandomForest", lambda: RandomForestClassifier(
            n_estimators=rf_n, class_weight="balanced", random_state=42, n_jobs=-1)),
        *([("XGBoost", lambda: XGBClassifier(
            n_estimators=xgb_n, eval_metric="mlogloss",
            use_label_encoder=False, random_state=42))] if has_xgb else []),
    ]:
        log.info(f"\n=== {model_name} ===")

        # Fold 1: train Era1, test Era2
        if era2.sum() == 0:
            log.warning("No Era2 variants — skipping fold 1.")
        else:
            X_tr1 = features_df.loc[era1, feature_cols]
            y_tr1 = features_df.loc[era1, "outcome_24mo"]
            X_te2 = features_df.loc[era2, feature_cols]
            y_te2 = features_df.loc[era2, "outcome_24mo"]

            log.info(f"  Fold1: train {len(X_tr1):,} Era1 → test {len(X_te2):,} Era2")
            clf1 = make_clf()
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                clf1.fit(X_tr1, y_tr1)
            row = evaluate_model(clf1, X_te2, y_te2, f"{model_name}_fold1_Era1→Era2")
            metrics_rows.append(row)

        # Fold 2: train Era1+2, test Era3
        if era3.sum() == 0:
            log.warning("No Era3 variants — skipping fold 2.")
        else:
            tr2_mask = era1 | era2
            X_tr2 = features_df.loc[tr2_mask, feature_cols]
            y_tr2 = features_df.loc[tr2_mask, "outcome_24mo"]
            X_te3 = features_df.loc[era3, feature_cols]
            y_te3 = features_df.loc[era3, "outcome_24mo"]

            log.info(f"  Fold2: train {len(X_tr2):,} Era1+2 → test {len(X_te3):,} Era3")
            clf2 = make_clf()
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                clf2.fit(X_tr2, y_tr2)
            row = evaluate_model(clf2, X_te3, y_te3, f"{model_name}_fold2_Era1+2→Era3")
            metrics_rows.append(row)

            # SHAP on final RF model trained on Era1+2
            if model_name == "RandomForest":
                run_shap(clf2, X_tr2, tables_dir)

    metrics_df = pd.DataFrame(metrics_rows)
    out = tables_dir / "prediction_metrics.tsv"
    metrics_df.to_csv(out, sep="\t", index=False)
    log.info(f"\nSaved prediction metrics: {out}")
    log.info(f"\n{metrics_df.to_string(index=False)}")
    log.info("08_prediction_model done.")


if __name__ == "__main__":
    main()
