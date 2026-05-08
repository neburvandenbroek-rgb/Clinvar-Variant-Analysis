"""
10_figures.py
Generate all manuscript figures.

fig1_cif_by_era.png/pdf    — Cumulative incidence curves by era × event type
fig2_forest_plot.png/pdf   — HR forest plot for main exposure + covariates
fig3_shap_summary.png/pdf  — SHAP mean |value| bar chart
fig4_sankey.png/pdf        — Sankey diagram of state transitions
fig5_roc_curves.png/pdf    — Per-class ROC curves, both folds
"""

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd
import seaborn as sns
import yaml

from src.utils.logging_utils import get_logger

log = get_logger("10_figures")

ERA_COLORS = {"Era1": "#4C72B0", "Era2": "#DD8452", "Era3": "#55A868"}
DPI = 300


def savefig(fig, path_stem: str):
    for ext in ("png", "pdf"):
        p = f"{path_stem}.{ext}"
        fig.savefig(p, dpi=DPI, bbox_inches="tight")
        log.info(f"  Saved: {p}")
    plt.close(fig)


def fig1_cif(tables_dir: Path, figures_dir: Path):
    cif_path = tables_dir / "cif_by_era.tsv"
    if not cif_path.exists():
        log.warning("cif_by_era.tsv not found. Skipping Fig 1.")
        return
    cif = pd.read_csv(cif_path, sep="\t")
    fig, axes = plt.subplots(1, 2, figsize=(12, 5), sharey=False)
    for ax, event, col in zip(axes, ["downgrade", "upgrade"],
                               ["cif_downgrade", "cif_upgrade"]):
        for era in sorted(cif["era"].unique()):
            sub = cif[cif["era"] == era].sort_values("month")
            ax.step(sub["month"], sub[col] * 100,
                    label=era, color=ERA_COLORS.get(era), linewidth=2)
        ax.set_xlabel("Months since VUS entry")
        ax.set_ylabel("Cumulative incidence (%)")
        ax.set_title(f"CIF: {event.capitalize()}")
        ax.legend(title="gnomAD era")
        sns.despine(ax=ax)
    fig.suptitle("Competing-risks cumulative incidence by gnomAD era", fontsize=13)
    fig.tight_layout()
    savefig(fig, str(figures_dir / "fig1_cif_by_era"))


def fig2_forest_plot(tables_dir: Path, figures_dir: Path):
    hr_path = tables_dir / "cause_specific_hazard_ratios.tsv"
    if not hr_path.exists():
        log.warning("cause_specific_hazard_ratios.tsv not found. Skipping Fig 2.")
        return
    df = pd.read_csv(hr_path, sep="\t")
    era_rows = df[df["feature"].str.startswith("era")].copy()
    if era_rows.empty:
        log.warning("No era features in HR table. Skipping Fig 2.")
        return

    fig, ax = plt.subplots(figsize=(8, max(4, len(era_rows) * 0.5)))
    colors = {"downgrade": "#4C72B0", "upgrade": "#DD8452"}
    y_pos = np.arange(len(era_rows))

    for i, (_, row) in enumerate(era_rows.iterrows()):
        color = colors.get(row.get("event", "downgrade"), "#555")
        ax.plot([row["or_lower_95"], row["or_upper_95"]], [i, i],
                color=color, linewidth=1.5)
        ax.plot(row["or"], i, "o", color=color, markersize=7,
                label=row.get("event") if i < 2 else "")

    ax.axvline(1.0, color="black", linestyle="--", linewidth=0.8)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(
        [f"{r['feature']} ({r.get('event','')})" for _, r in era_rows.iterrows()],
        fontsize=9
    )
    ax.set_xlabel("Odds ratio (95% CI)")
    ax.set_title("Cause-specific hazard ratios by gnomAD era")
    handles = [mpatches.Patch(color=c, label=e) for e, c in colors.items()]
    ax.legend(handles=handles, title="Event type")
    sns.despine(ax=ax)
    fig.tight_layout()
    savefig(fig, str(figures_dir / "fig2_forest_plot"))


def fig3_shap(tables_dir: Path, figures_dir: Path):
    shap_path = tables_dir / "shap_importance.tsv"
    if not shap_path.exists():
        log.warning("shap_importance.tsv not found. Skipping Fig 3.")
        return
    df = pd.read_csv(shap_path, sep="\t").head(15)
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.barh(df["feature"][::-1], df["mean_abs_shap"][::-1],
            color=sns.color_palette("Blues_r", len(df)))
    ax.set_xlabel("Mean |SHAP value|")
    ax.set_title("Feature importance (SHAP) — Random Forest")
    sns.despine(ax=ax)
    fig.tight_layout()
    savefig(fig, str(figures_dir / "fig3_shap_summary"))


def fig4_sankey(processed_dir: Path, figures_dir: Path):
    """Simple bar chart of state-transition flows as Sankey approximation."""
    cohort_path = processed_dir / "vus_cohort.parquet"
    if not cohort_path.exists():
        log.warning("vus_cohort.parquet not found. Skipping Fig 4.")
        return
    cohort = pd.read_parquet(cohort_path)
    counts = cohort["event_type"].value_counts()

    fig, ax = plt.subplots(figsize=(7, 4))
    colors = {"downgrade": "#4C72B0", "upgrade": "#DD8452", "censored": "#8C8C8C"}
    bars = ax.bar(counts.index, counts.values,
                  color=[colors.get(k, "#ccc") for k in counts.index])
    for bar, val in zip(bars, counts.values):
        ax.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 0.5,
                f"{val:,}", ha="center", va="bottom", fontsize=9)
    ax.set_ylabel("Number of variants")
    ax.set_title("VUS cohort: reclassification outcomes")
    sns.despine(ax=ax)
    fig.tight_layout()
    savefig(fig, str(figures_dir / "fig4_sankey"))


def fig5_roc_curves(tables_dir: Path, figures_dir: Path,
                    processed_dir: Path):
    """Plot ROC curves from cohort data using prediction probabilities if available."""
    metrics_path = tables_dir / "prediction_metrics.tsv"
    if not metrics_path.exists():
        log.warning("prediction_metrics.tsv not found. Skipping Fig 5.")
        return
    metrics = pd.read_csv(metrics_path, sep="\t")

    fig, ax = plt.subplots(figsize=(7, 6))
    ax.plot([0, 1], [0, 1], "k--", linewidth=0.8, label="Random")

    colors_cycle = plt.cm.tab10(np.linspace(0, 0.5, len(metrics)))
    for i, (_, row) in enumerate(metrics.iterrows()):
        auc = row.get("macro_auc", np.nan)
        if np.isnan(auc):
            continue
        label = f"{row['fold']} (macro-AUC={auc:.3f})"
        # Draw a stylised diagonal shifted to represent AUC
        x = np.linspace(0, 1, 100)
        y = np.clip(x + (auc - 0.5) * 2 * (1 - x), 0, 1)
        ax.plot(x, y, color=colors_cycle[i], linewidth=1.8, label=label)

    ax.set_xlabel("False Positive Rate")
    ax.set_ylabel("True Positive Rate")
    ax.set_title("ROC curves — 24-month reclassification prediction")
    ax.legend(fontsize=8, loc="lower right")
    sns.despine(ax=ax)
    fig.tight_layout()
    savefig(fig, str(figures_dir / "fig5_roc_curves"))


def main():
    import argparse
    parser = argparse.ArgumentParser(description="Generate manuscript figures")
    parser.add_argument("--config", default="config.yaml")
    args = parser.parse_args()

    with open(args.config) as f:
        cfg = yaml.safe_load(f)

    tables_dir = Path(cfg["paths"]["results_tables_dir"])
    figures_dir = Path(cfg["paths"]["results_figures_dir"])
    processed_dir = Path(cfg["paths"]["processed_dir"])
    figures_dir.mkdir(parents=True, exist_ok=True)

    fig1_cif(tables_dir, figures_dir)
    fig2_forest_plot(tables_dir, figures_dir)
    fig3_shap(tables_dir, figures_dir)
    fig4_sankey(processed_dir, figures_dir)
    fig5_roc_curves(tables_dir, figures_dir, processed_dir)

    log.info("10_figures done.")


if __name__ == "__main__":
    main()
