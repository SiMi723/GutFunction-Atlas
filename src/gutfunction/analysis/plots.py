"""Publication-quality matplotlib/seaborn figure generation for GutFunction Atlas."""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from sklearn.metrics import precision_recall_curve, roc_curve

sns.set_theme(style="whitegrid", context="notebook", palette="colorblind")


def plot_alpha_diversity(alpha_df: pd.DataFrame, labels: pd.Series, out_path: str | Path) -> None:
    """Plot taxonomic and functional Shannon diversity and richness by phenotype."""
    plot_df = alpha_df.copy()
    plot_df["Phenotype"] = labels.loc[plot_df.index].values
    metrics = [
        ("tax_richness", "Taxonomic Richness (Observed Species)"),
        ("tax_shannon", "Taxonomic Shannon Index"),
        ("pw_richness", "Functional Richness (Unstratified Pathways)"),
        ("pw_shannon", "Functional Shannon Index"),
    ]
    fig, axes = plt.subplots(2, 2, figsize=(11, 8))
    for ax, (col, title) in zip(axes.ravel(), metrics):
        if col in plot_df.columns:
            sns.boxplot(data=plot_df, x="Phenotype", y=col, ax=ax, showfliers=False)
            sns.stripplot(data=plot_df, x="Phenotype", y=col, ax=ax, color="black", alpha=0.25, size=2.5)
            ax.set_title(title, fontsize=11, fontweight="bold")
            ax.set_xlabel("")
    fig.suptitle("Alpha Diversity: Taxonomic vs. Functional Profiles", fontsize=13, fontweight="bold")
    fig.tight_layout()
    fig.savefig(out_path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def plot_beta_pcoa(
    tax_coords: pd.DataFrame,
    tax_var: np.ndarray,
    pw_coords: pd.DataFrame,
    pw_var: np.ndarray,
    labels: pd.Series,
    tax_perm: dict,
    pw_perm: dict,
    out_path: str | Path,
) -> None:
    """Side-by-side PCoA ordination for Taxonomic and Functional Aitchison distances."""
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 5.2))
    panels = [
        (axes[0], tax_coords, tax_var, tax_perm, "Taxonomy (Aitchison PCoA)"),
        (axes[1], pw_coords, pw_var, pw_perm, "Functional Pathways (Aitchison PCoA)"),
    ]
    for ax, coords, var_ratio, perm, title in panels:
        df = coords.copy()
        df["Phenotype"] = labels.loc[df.index].values
        sns.scatterplot(data=df, x="PCo1", y="PCo2", hue="Phenotype", alpha=0.75, s=38, ax=ax)
        ax.set_xlabel(f"PCo1 ({var_ratio[0]*100:.1f}%)")
        ax.set_ylabel(f"PCo2 ({var_ratio[1]*100:.1f}%)")
        ax.set_title(
            f"{title}\nPERMANOVA R2={perm['R2']:.4f}, F={perm['pseudo_F']:.2f}, p={perm['p_value']:.4f}",
            fontsize=10.5,
            fontweight="bold",
        )
    fig.tight_layout()
    fig.savefig(out_path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def plot_volcano(diff_df: pd.DataFrame, title: str, out_path: str | Path, top_n: int = 8) -> None:
    """Plot differential abundance volcano (Cliff's delta vs -log10 FDR q-value)."""
    df = diff_df.copy()
    df["neg_log10_q"] = -np.log10(np.maximum(df["q_value_bh"], 1e-300))
    df["status"] = np.where(
        ~df["significant_fdr_05"],
        "Not significant (q >= 0.05)",
        np.where(df["cliffs_delta"] > 0, "Enriched in Case (q < 0.05)", "Depleted in Case (q < 0.05)"),
    )
    palette = {
        "Not significant (q >= 0.05)": "#9ca3af",
        "Enriched in Case (q < 0.05)": "#dc2626",
        "Depleted in Case (q < 0.05)": "#2563eb",
    }
    fig, ax = plt.subplots(figsize=(9, 6))
    sns.scatterplot(
        data=df,
        x="cliffs_delta",
        y="neg_log10_q",
        hue="status",
        palette=palette,
        alpha=0.8,
        s=42,
        ax=ax,
    )
    ax.axhline(-np.log10(0.05), linestyle="--", color="black", linewidth=1, alpha=0.7)
    ax.axvline(0.0, linestyle=":", color="gray", linewidth=1)

    sig_top = df[df["significant_fdr_05"]].head(top_n)
    for _, row in sig_top.iterrows():
        label = str(row["feature"])[:38]
        ax.text(row["cliffs_delta"], row["neg_log10_q"] + 0.08, label, fontsize=7.5, alpha=0.9)

    ax.set_xlabel("Cliff's Delta Effect Size (Case vs Control)")
    ax.set_ylabel("-log10(Benjamini-Hochberg q-value)")
    ax.set_title(title, fontsize=12, fontweight="bold")
    ax.legend(title="", loc="upper right", fontsize=8.5)
    fig.tight_layout()
    fig.savefig(out_path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def plot_model_comparison(summary_df: pd.DataFrame, oof_df: pd.DataFrame, out_dir: str | Path) -> None:
    """Plot cross-validated ROC-AUC / PR-AUC bar comparison and pooled OOF ROC/PR curves."""
    out = Path(out_dir)

    # 1. Summary bar chart with error bars
    fig, axes = plt.subplots(1, 2, figsize=(13, 5.2))
    for ax, metric, title in [
        (axes[0], "roc_auc", "Cross-Validated ROC-AUC (Mean +/- SD)"),
        (axes[1], "pr_auc", "Cross-Validated PR-AUC (Mean +/- SD)"),
    ]:
        sns.barplot(data=summary_df, x="model", y=f"{metric}_mean", hue="feature_set", ax=ax)
        # Annotate exact values
        for container in ax.containers:
            ax.bar_label(container, fmt="%.3f", fontsize=8, padding=2)
        ax.set_ylim(0.4, 1.0)
        ax.set_title(title, fontsize=11, fontweight="bold")
        ax.set_xlabel("Model Family")
        ax.set_ylabel(metric.upper())
        ax.legend(title="Feature Representation", fontsize=8.5)
    fig.tight_layout()
    fig.savefig(out / "model_comparison_bars.png", dpi=200, bbox_inches="tight")
    plt.close(fig)

    # 2. Pooled OOF ROC and PR curves per model family
    models = oof_df["model"].unique()
    fig, axes = plt.subplots(len(models), 2, figsize=(11, 4.2 * len(models)))
    if len(models) == 1:
        axes = np.array([axes])
    for row_idx, mname in enumerate(models):
        sub_m = oof_df[oof_df["model"] == mname]
        # Average each subject's OOF probability across repeats for clean curve visualization
        avg_oof = (
            sub_m.groupby(["feature_set", "sample_id"], as_index=False)
            .agg(y_true=("y_true", "first"), y_prob=("y_prob", "mean"))
        )
        for fs in avg_oof["feature_set"].unique():
            sub_fs = avg_oof[avg_oof["feature_set"] == fs]
            fpr, tpr, _ = roc_curve(sub_fs["y_true"], sub_fs["y_prob"])
            prec, rec, _ = precision_recall_curve(sub_fs["y_true"], sub_fs["y_prob"])
            axes[row_idx, 0].plot(fpr, tpr, label=fs, linewidth=2)
            axes[row_idx, 1].plot(rec, prec, label=fs, linewidth=2)
        axes[row_idx, 0].plot([0, 1], [0, 1], "k--", alpha=0.5)
        axes[row_idx, 0].set_title(f"{mname} - Mean OOF ROC Curve", fontweight="bold")
        axes[row_idx, 0].set_xlabel("False Positive Rate")
        axes[row_idx, 0].set_ylabel("True Positive Rate")
        axes[row_idx, 0].legend(fontsize=8)

        baseline_prev = float(avg_oof["y_true"].mean())
        axes[row_idx, 1].axhline(baseline_prev, linestyle="--", color="gray", alpha=0.6)
        axes[row_idx, 1].set_title(f"{mname} - Mean OOF PR Curve", fontweight="bold")
        axes[row_idx, 1].set_xlabel("Recall (Sensitivity)")
        axes[row_idx, 1].set_ylabel("Precision")
        axes[row_idx, 1].legend(fontsize=8)

    fig.tight_layout()
    fig.savefig(out / "model_roc_pr_curves.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


def plot_explainability_summary(
    perm_df: pd.DataFrame,
    shap_df: pd.DataFrame,
    out_path: str | Path,
    top_k: int = 15,
) -> None:
    """Plot top combined-model features by CV permutation importance and held-out SHAP."""
    fig, axes = plt.subplots(1, 2, figsize=(14, 6.5))

    top_perm = perm_df.head(top_k).copy()
    top_perm["short_name"] = top_perm["feature"].astype(str).str.slice(0, 42)
    sns.barplot(
        data=top_perm,
        y="short_name",
        x="perm_importance_mean",
        hue="modality",
        dodge=False,
        ax=axes[0],
    )
    axes[0].set_title(f"Top {top_k} Features: CV Permutation Importance (ROC-AUC Drop)", fontweight="bold")
    axes[0].set_xlabel("Mean ROC-AUC Drop on Held-Out Folds")
    axes[0].set_ylabel("")

    top_shap = shap_df.head(top_k).copy()
    top_shap["short_name"] = top_shap["feature"].astype(str).str.slice(0, 42)
    sns.barplot(
        data=top_shap,
        y="short_name",
        x="mean_abs_shap",
        hue="modality",
        dodge=False,
        ax=axes[1],
    )
    axes[1].set_title(f"Top {top_k} Features: Held-Out Mean |SHAP Value|", fontweight="bold")
    axes[1].set_xlabel("Mean |SHAP|")
    axes[1].set_ylabel("")

    fig.tight_layout()
    fig.savefig(out_path, dpi=200, bbox_inches="tight")
    plt.close(fig)
