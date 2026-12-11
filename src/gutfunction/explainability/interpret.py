"""Explainable AI: permutation importance, SHAP attribution, and modality contribution breakdown."""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd
import shap
from sklearn.base import clone
from sklearn.inspection import permutation_importance
from sklearn.model_selection import StratifiedGroupKFold, StratifiedKFold
from sklearn.pipeline import Pipeline

from gutfunction.models.experiment import build_feature_preprocessor


def _strip_prefix(name: str) -> tuple[str, str]:
    if name.startswith("tax__"):
        return "Taxonomy", name[len("tax__") :]
    if name.startswith("pw__"):
        return "Pathway", name[len("pw__") :]
    return "Other", name


def compute_cv_permutation_importance(
    taxonomy_df: pd.DataFrame,
    pathway_df: pd.DataFrame,
    y: pd.Series,
    subject_ids: pd.Series,
    reference_pipeline: Pipeline,
    feature_set_key: str,
    n_splits: int = 5,
    n_repeats: int = 10,
    seed: int = 42,
) -> pd.DataFrame:
    """Compute held-out permutation importance (ROC-AUC drop) across CV folds.

    Permutes transformed features on each test fold using the fold-fitted estimator,
    preventing training-set overfitting from inflating importance estimates.
    """
    tax_cols = list(taxonomy_df.columns)
    pw_cols = list(pathway_df.columns)
    X_joint = pd.concat([taxonomy_df, pathway_df], axis=1)
    y_arr = y.to_numpy(dtype=int)
    groups = subject_ids.loc[X_joint.index].to_numpy()
    has_repeated = len(np.unique(groups)) < len(groups)

    if has_repeated:
        splitter = StratifiedGroupKFold(n_splits=n_splits, shuffle=True, random_state=seed)
        splits = list(splitter.split(X_joint, y_arr, groups=groups))
    else:
        splitter = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=seed)
        splits = list(splitter.split(X_joint, y_arr))

    # Extract fitted hyperparameters & preprocessing settings
    prep_template = reference_pipeline.named_steps["prep"]
    clf_template = reference_pipeline.named_steps["clf"]

    importance_accum: dict[str, list[float]] = {}

    for fold_idx, (tr_idx, te_idx) in enumerate(splits):
        X_tr, X_te = X_joint.iloc[tr_idx], X_joint.iloc[te_idx]
        y_tr, y_te = y_arr[tr_idx], y_arr[te_idx]

        prep = clone(prep_template)
        clf = clone(clf_template)
        X_tr_t = prep.fit_transform(X_tr, y_tr)
        X_te_t = prep.transform(X_te)
        feat_names = list(prep.get_feature_names_out())

        clf.fit(X_tr_t, y_tr)
        perm = permutation_importance(
            clf,
            X_te_t,
            y_te,
            scoring="roc_auc",
            n_repeats=n_repeats,
            random_state=seed + fold_idx,
            n_jobs=1,
        )
        for fname, mean_imp in zip(feat_names, perm.importances_mean):
            importance_accum.setdefault(fname, []).append(float(mean_imp))

    rows: list[dict[str, Any]] = []
    for raw_name, vals in importance_accum.items():
        modality, clean_name = _strip_prefix(raw_name)
        rows.append(
            {
                "prefixed_feature": raw_name,
                "feature": clean_name,
                "modality": modality,
                "perm_importance_mean": float(np.mean(vals)),
                "perm_importance_std": float(np.std(vals, ddof=1)) if len(vals) > 1 else 0.0,
                "n_folds_present": len(vals),
            }
        )

    df = pd.DataFrame(rows).sort_values("perm_importance_mean", ascending=False).reset_index(drop=True)
    return df


def compute_shap_summary(
    taxonomy_df: pd.DataFrame,
    pathway_df: pd.DataFrame,
    y: pd.Series,
    reference_pipeline: Pipeline,
    model_name: str,
    seed: int = 42,
) -> tuple[pd.DataFrame, np.ndarray, np.ndarray, list[str]]:
    """Compute SHAP values on a stratified 20% held-out validation split (fit on 80% train).

    Returns (summary_df, shap_values_matrix, X_test_transformed, feature_names).
    """
    X_joint = pd.concat([taxonomy_df, pathway_df], axis=1)
    y_arr = y.to_numpy(dtype=int)

    splitter = StratifiedKFold(n_splits=5, shuffle=True, random_state=seed)
    tr_idx, te_idx = next(splitter.split(X_joint, y_arr))

    X_tr, X_te = X_joint.iloc[tr_idx], X_joint.iloc[te_idx]
    y_tr = y_arr[tr_idx]

    prep = clone(reference_pipeline.named_steps["prep"])
    clf = clone(reference_pipeline.named_steps["clf"])

    X_tr_t = prep.fit_transform(X_tr, y_tr)
    X_te_t = prep.transform(X_te)
    feat_names = list(prep.get_feature_names_out())

    clf.fit(X_tr_t, y_tr)

    if model_name == "logistic_regression":
        explainer = shap.LinearExplainer(clf, X_tr_t)
        sv = explainer.shap_values(X_te_t)
    elif model_name in ("random_forest", "hist_gradient_boosting"):
        explainer = shap.TreeExplainer(clf)
        sv = explainer.shap_values(X_te_t)
        # RandomForest binary TreeExplainer may return (n, p, 2) or list of 2 arrays
        if isinstance(sv, list):
            sv = sv[1]
        elif sv.ndim == 3:
            sv = sv[:, :, 1]
    else:
        raise ValueError(f"SHAP explainer not configured for model: {model_name}")

    sv = np.asarray(sv, dtype=float)
    mean_abs = np.mean(np.abs(sv), axis=0)
    mean_signed = np.mean(sv, axis=0)

    # Direction correlation: correlation between feature value and SHAP value in test set
    corr_dir = []
    for j in range(sv.shape[1]):
        col = X_te_t[:, j]
        if np.std(col) > 0 and np.std(sv[:, j]) > 0:
            corr_dir.append(float(np.corrcoef(col, sv[:, j])[0, 1]))
        else:
            corr_dir.append(0.0)

    rows: list[dict[str, Any]] = []
    for fname, ma, ms, cd in zip(feat_names, mean_abs, mean_signed, corr_dir):
        modality, clean_name = _strip_prefix(fname)
        rows.append(
            {
                "prefixed_feature": fname,
                "feature": clean_name,
                "modality": modality,
                "mean_abs_shap": float(ma),
                "mean_shap": float(ms),
                "feature_shap_corr": float(cd),
            }
        )

    summary_df = pd.DataFrame(rows).sort_values("mean_abs_shap", ascending=False).reset_index(drop=True)
    return summary_df, sv, X_te_t, feat_names
