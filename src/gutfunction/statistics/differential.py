"""Differential abundance and statistical comparison utilities."""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests


def run_differential_analysis(
    raw_matrix: pd.DataFrame,
    clr_matrix: pd.DataFrame,
    y: pd.Series,
    alpha: float = 0.05,
    fdr_method: str = "fdr_bh",
    n_bootstrap: int = 300,
    seed: int = 42,
) -> pd.DataFrame:
    """Run Mann-Whitney U tests, Cliff's delta, CLR mean difference (with 95% CI), and BH FDR.

    Parameters
    ----------
    raw_matrix : pd.DataFrame
        Prevalence-filtered raw abundance matrix (samples x features) used for non-parametric rank tests
        and raw prevalence/mean summaries.
    clr_matrix : pd.DataFrame
        Centered Log-Ratio (CLR) transformed matrix aligned to `raw_matrix` (samples x features).
    y : pd.Series
        Binary phenotype indicator (1 = positive/case, 0 = negative/control).
    """
    pos_mask = (y.loc[raw_matrix.index] == 1).to_numpy()
    neg_mask = ~pos_mask
    n_pos = int(pos_mask.sum())
    n_neg = int(neg_mask.sum())
    if n_pos == 0 or n_neg == 0:
        raise ValueError("Both positive and negative groups must have >= 1 sample.")

    rng = np.random.default_rng(seed)
    rows: list[dict[str, Any]] = []

    raw_pos = raw_matrix.to_numpy(dtype=float)[pos_mask]
    raw_neg = raw_matrix.to_numpy(dtype=float)[neg_mask]
    clr_pos = clr_matrix.to_numpy(dtype=float)[pos_mask]
    clr_neg = clr_matrix.to_numpy(dtype=float)[neg_mask]

    # Small pseudocount for raw log2 fold-change reporting
    pos_vals = raw_matrix.to_numpy(dtype=float)
    nz = pos_vals[pos_vals > 0]
    fc_eps = float(0.5 * np.min(nz)) if nz.size > 0 else 1e-6

    for j, feat in enumerate(raw_matrix.columns):
        x_pos = raw_pos[:, j]
        x_neg = raw_neg[:, j]
        c_pos = clr_pos[:, j]
        c_neg = clr_neg[:, j]

        u_stat, p_val = stats.mannwhitneyu(x_pos, x_neg, alternative="two-sided")
        cliffs_delta = float((2.0 * u_stat) / (n_pos * n_neg) - 1.0)

        mean_pos = float(np.mean(x_pos))
        mean_neg = float(np.mean(x_neg))
        median_pos = float(np.median(x_pos))
        median_neg = float(np.median(x_neg))
        prev_pos = float(np.mean(x_pos > 0))
        prev_neg = float(np.mean(x_neg > 0))
        log2_fc = float(np.log2((mean_pos + fc_eps) / (mean_neg + fc_eps)))

        clr_diff = float(np.mean(c_pos) - np.mean(c_neg))

        # Bootstrap 95% CI on CLR mean difference
        if n_bootstrap > 0:
            idx_p = rng.integers(0, n_pos, size=(n_bootstrap, n_pos))
            idx_n = rng.integers(0, n_neg, size=(n_bootstrap, n_neg))
            boot_diffs = c_pos[idx_p].mean(axis=1) - c_neg[idx_n].mean(axis=1)
            ci_low, ci_high = np.percentile(boot_diffs, [2.5, 97.5])
        else:
            ci_low, ci_high = np.nan, np.nan

        rows.append(
            {
                "feature": feat,
                "n_pos": n_pos,
                "n_neg": n_neg,
                "prevalence_pos": prev_pos,
                "prevalence_neg": prev_neg,
                "mean_pos": mean_pos,
                "mean_neg": mean_neg,
                "median_pos": median_pos,
                "median_neg": median_neg,
                "log2_fold_change": log2_fc,
                "clr_mean_diff": clr_diff,
                "clr_diff_ci95_low": float(ci_low),
                "clr_diff_ci95_high": float(ci_high),
                "cliffs_delta": cliffs_delta,
                "mannwhitney_u": float(u_stat),
                "p_value": float(p_val),
            }
        )

    df = pd.DataFrame(rows)
    _, q_vals, _, _ = multipletests(df["p_value"].to_numpy(), alpha=alpha, method=fdr_method)
    df["q_value_bh"] = q_vals
    df["significant_fdr_05"] = df["q_value_bh"] < alpha
    df["direction"] = np.where(df["cliffs_delta"] >= 0, "Enriched in Case", "Depleted in Case")
    return df.sort_values(by=["q_value_bh", "p_value"], ascending=[True, True]).reset_index(drop=True)


def run_covariate_adjusted_clr_tests(
    clr_matrix: pd.DataFrame,
    metadata: pd.DataFrame,
    y: pd.Series,
    covariate_cols: list[str],
    alpha: float = 0.05,
) -> pd.DataFrame:
    """Fit OLS models: CLR_abundance ~ phenotype + covariates for sensitivity analysis.

    Samples with missing covariates are dropped before fitting (complete-case sensitivity check).
    """
    work_meta = metadata.loc[clr_matrix.index, covariate_cols].copy()
    work_meta["__target__"] = y.loc[clr_matrix.index].astype(float)

    # Encode categorical covariates cleanly
    design_df = pd.get_dummies(work_meta, drop_first=True, dtype=float)
    complete_mask = design_df.notna().all(axis=1)
    design_complete = design_df.loc[complete_mask]
    if len(design_complete) < 20 or design_complete["__target__"].nunique() < 2:
        return pd.DataFrame()

    X_design = sm.add_constant(design_complete, has_constant="add")
    clr_sub = clr_matrix.loc[design_complete.index]

    records: list[dict[str, Any]] = []
    for feat in clr_sub.columns:
        endog = clr_sub[feat].to_numpy(dtype=float)
        fit = sm.OLS(endog, X_design).fit()
        coef = float(fit.params["__target__"])
        pval = float(fit.pvalues["__target__"])
        ci_low, ci_high = fit.conf_int().loc["__target__"].tolist()
        records.append(
            {
                "feature": feat,
                "n_complete_cases": int(len(design_complete)),
                "adj_clr_coef": coef,
                "adj_ci95_low": float(ci_low),
                "adj_ci95_high": float(ci_high),
                "adj_p_value": pval,
            }
        )

    out = pd.DataFrame(records)
    _, q_vals, _, _ = multipletests(out["adj_p_value"].to_numpy(), alpha=alpha, method="fdr_bh")
    out["adj_q_value_bh"] = q_vals
    out["adj_significant_fdr_05"] = out["adj_q_value_bh"] < alpha
    return out.sort_values("adj_q_value_bh").reset_index(drop=True)
