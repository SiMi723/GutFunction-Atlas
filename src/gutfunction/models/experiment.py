"""Leakage-safe comparative ML pipeline for Taxonomy vs. Pathway vs. Combined models."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np
import pandas as pd
from sklearn.compose import ColumnTransformer
from sklearn.ensemble import HistGradientBoostingClassifier, RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GridSearchCV, RepeatedStratifiedKFold, StratifiedGroupKFold, StratifiedKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

from gutfunction.evaluation.metrics import compute_binary_metrics
from gutfunction.preprocessing.qc import CLRTransformer, PrevalenceFilter


@dataclass
class ExperimentResult:
    """Outputs of the cross-validated comparison across feature sets and model families."""

    fold_metrics: pd.DataFrame
    summary_metrics: pd.DataFrame
    oof_predictions: pd.DataFrame
    fitted_full_pipelines: dict[tuple[str, str], Pipeline]
    cv_strategy_description: str


def build_feature_preprocessor(
    tax_cols: list[str],
    pathway_cols: list[str],
    feature_set: str,
    min_prevalence: float = 0.10,
    pathway_transform: str = "clr",
    scale_features: bool = True,
) -> ColumnTransformer:
    """Build a leakage-safe ColumnTransformer keeping taxonomy and pathway transforms independent.

    Keeping separate CLR/scaling branches avoids mixing taxonomic relative abundances and
    pathway RPK/CPM abundances into a single compositional denominator.
    """

    def _branch_steps(transform_kind: str) -> list[tuple[str, Any]]:
        steps: list[tuple[str, Any]] = [
            ("prev_filter", PrevalenceFilter(min_prevalence=min_prevalence)),
        ]
        if transform_kind == "clr":
            steps.append(("clr", CLRTransformer()))
        elif transform_kind == "log1p":
            from sklearn.preprocessing import FunctionTransformer

            steps.append(("log1p", FunctionTransformer(np.log1p, feature_names_out="one-to-one")))
        if scale_features:
            steps.append(("scaler", StandardScaler()))
        return steps

    transformers: list[tuple[str, Pipeline, list[str]]] = []
    if feature_set in ("taxonomy_only", "combined"):
        transformers.append(("tax", Pipeline(_branch_steps("clr")), tax_cols))
    if feature_set in ("pathway_only", "combined"):
        transformers.append(("pw", Pipeline(_branch_steps(pathway_transform)), pathway_cols))

    if not transformers:
        raise ValueError(f"Unknown feature_set: {feature_set}")

    return ColumnTransformer(transformers=transformers, remainder="drop", verbose_feature_names_out=True)


def _make_estimator_and_grid(model_name: str, seed: int) -> tuple[Any, dict[str, list[Any]]]:
    """Return estimator and lightweight hyperparameter grid for inner CV tuning."""
    if model_name == "logistic_regression":
        est = LogisticRegression(
            penalty="l2",
            solver="lbfgs",
            class_weight="balanced",
            max_iter=2000,
            random_state=seed,
        )
        grid = {"clf__C": [0.01, 0.1, 1.0, 10.0]}
        return est, grid

    if model_name == "random_forest":
        est = RandomForestClassifier(
            n_estimators=200,
            min_samples_leaf=3,
            class_weight="balanced_subsample",
            random_state=seed,
            n_jobs=4,
        )
        grid = {"clf__max_depth": [8, None]}
        return est, grid

    if model_name == "hist_gradient_boosting":
        est = HistGradientBoostingClassifier(
            max_iter=80,
            max_depth=3,
            l2_regularization=1.0,
            class_weight="balanced",
            random_state=seed,
        )
        grid = {"clf__learning_rate": [0.05, 0.1]}
        return est, grid

    raise ValueError(f"Unsupported model_name: {model_name}")


def run_comparative_ml_experiment(
    taxonomy_df: pd.DataFrame,
    pathway_df: pd.DataFrame,
    y: pd.Series,
    subject_ids: pd.Series,
    min_prevalence: float = 0.10,
    pathway_transform: str = "clr",
    n_splits: int = 5,
    n_repeats: int = 3,
    seed: int = 42,
    model_names: tuple[str, ...] = ("logistic_regression", "random_forest", "hist_gradient_boosting"),
    tune_hyperparameters: bool = True,
) -> ExperimentResult:
    """Evaluate Model A (Taxonomy), Model B (Pathways), and Model C (Combined) on identical splits."""
    if list(taxonomy_df.index) != list(pathway_df.index) or list(taxonomy_df.index) != list(y.index):
        raise ValueError("Sample indices must match identically across taxonomy, pathways, and y.")

    tax_cols = list(taxonomy_df.columns)
    pw_cols = list(pathway_df.columns)
    X_joint = pd.concat([taxonomy_df, pathway_df], axis=1)
    y_arr = y.to_numpy(dtype=int)
    groups = subject_ids.loc[X_joint.index].to_numpy()

    has_repeated = len(np.unique(groups)) < len(groups)
    if has_repeated:
        splitter = StratifiedGroupKFold(n_splits=n_splits, shuffle=True, random_state=seed)
        splits = list(splitter.split(X_joint, y_arr, groups=groups))
        cv_desc = f"StratifiedGroupKFold(n_splits={n_splits}) grouped by subject_id"
    else:
        splitter = RepeatedStratifiedKFold(n_splits=n_splits, n_repeats=n_repeats, random_state=seed)
        splits = list(splitter.split(X_joint, y_arr))
        cv_desc = f"RepeatedStratifiedKFold(n_splits={n_splits}, n_repeats={n_repeats}) on independent subjects"

    feature_sets = {
        "Model A: Taxonomy Only": "taxonomy_only",
        "Model B: Pathways Only": "pathway_only",
        "Model C: Combined": "combined",
    }

    fold_records: list[dict[str, Any]] = []
    oof_records: list[dict[str, Any]] = []
    fitted_full: dict[tuple[str, str], Pipeline] = {}

    for fs_label, fs_key in feature_sets.items():
        for model_name in model_names:
            print(f"  [ML] Evaluating {fs_label} | {model_name} ({len(splits)} splits)...", flush=True)
            for fold_idx, (train_idx, test_idx) in enumerate(splits):
                X_train, X_test = X_joint.iloc[train_idx], X_joint.iloc[test_idx]
                y_train, y_test = y_arr[train_idx], y_arr[test_idx]
                grp_train = groups[train_idx]

                # Explicit leakage invariant check
                assert set(groups[train_idx]).isdisjoint(set(groups[test_idx])), "Subject leakage between train/test!"

                prep = build_feature_preprocessor(
                    tax_cols=tax_cols,
                    pathway_cols=pw_cols,
                    feature_set=fs_key,
                    min_prevalence=min_prevalence,
                    pathway_transform=pathway_transform,
                    scale_features=(model_name == "logistic_regression"),
                )
                est, grid = _make_estimator_and_grid(model_name=model_name, seed=seed)
                pipe = Pipeline([("prep", prep), ("clf", est)])

                if tune_hyperparameters:
                    inner_cv = (
                        StratifiedGroupKFold(n_splits=2, shuffle=True, random_state=seed)
                        if has_repeated
                        else StratifiedKFold(n_splits=2, shuffle=True, random_state=seed)
                    )
                    search = GridSearchCV(
                        estimator=pipe,
                        param_grid=grid,
                        cv=inner_cv,
                        scoring="roc_auc",
                        n_jobs=1,
                        refit=True,
                    )
                    fit_kwargs = {"groups": grp_train} if has_repeated else {}
                    search.fit(X_train, y_train, **fit_kwargs)
                    best_pipe = search.best_estimator_
                    best_params = str(search.best_params_)
                else:
                    pipe.fit(X_train, y_train)
                    best_pipe = pipe
                    best_params = "{}"

                y_prob = best_pipe.predict_proba(X_test)[:, 1]
                m = compute_binary_metrics(y_test, y_prob)
                repeat_id = fold_idx // n_splits
                fold_in_rep = fold_idx % n_splits

                fold_records.append(
                    {
                        "feature_set": fs_label,
                        "feature_set_key": fs_key,
                        "model": model_name,
                        "split_idx": fold_idx,
                        "repeat": repeat_id,
                        "fold": fold_in_rep,
                        "n_train": int(len(train_idx)),
                        "n_test": int(len(test_idx)),
                        "n_features_after_filter": int(best_pipe.named_steps["prep"].transform(X_train[:2]).shape[1]),
                        "best_params": best_params,
                        **m,
                    }
                )

                test_sample_ids = X_joint.index[test_idx]
                for sid, yt, yp in zip(test_sample_ids, y_test, y_prob):
                    oof_records.append(
                        {
                            "feature_set": fs_label,
                            "model": model_name,
                            "split_idx": fold_idx,
                            "repeat": repeat_id,
                            "sample_id": sid,
                            "y_true": int(yt),
                            "y_prob": float(yp),
                        }
                    )

            # Fit final reference pipeline on full dataset solely for downstream inspection/explainability
            # (never used to compute generalization metrics)
            full_prep = build_feature_preprocessor(
                tax_cols=tax_cols,
                pathway_cols=pw_cols,
                feature_set=fs_key,
                min_prevalence=min_prevalence,
                pathway_transform=pathway_transform,
                scale_features=(model_name == "logistic_regression"),
            )
            full_est, full_grid = _make_estimator_and_grid(model_name=model_name, seed=seed)
            full_pipe = Pipeline([("prep", full_prep), ("clf", full_est)])
            if tune_hyperparameters:
                full_cv = (
                    StratifiedGroupKFold(n_splits=3, shuffle=True, random_state=seed)
                    if has_repeated
                    else StratifiedKFold(n_splits=3, shuffle=True, random_state=seed)
                )
                full_search = GridSearchCV(
                    estimator=full_pipe,
                    param_grid=full_grid,
                    cv=full_cv,
                    scoring="roc_auc",
                    n_jobs=1,
                    refit=True,
                )
                fit_kwargs = {"groups": groups} if has_repeated else {}
                full_search.fit(X_joint, y_arr, **fit_kwargs)
                fitted_full[(fs_label, model_name)] = full_search.best_estimator_
            else:
                full_pipe.fit(X_joint, y_arr)
                fitted_full[(fs_label, model_name)] = full_pipe

    fold_df = pd.DataFrame(fold_records)
    oof_df = pd.DataFrame(oof_records)

    metric_cols = ["roc_auc", "pr_auc", "f1", "precision", "recall_sensitivity", "specificity"]
    summary_rows: list[dict[str, Any]] = []
    for (fs_label, model_name), grp in fold_df.groupby(["feature_set", "model"], sort=False):
        row: dict[str, Any] = {
            "feature_set": fs_label,
            "model": model_name,
            "n_splits_total": int(len(grp)),
            "mean_n_features": float(grp["n_features_after_filter"].mean()),
        }
        for mc in metric_cols:
            row[f"{mc}_mean"] = float(grp[mc].mean())
            row[f"{mc}_std"] = float(grp[mc].std(ddof=1))
        summary_rows.append(row)

    summary_df = pd.DataFrame(summary_rows)
    return ExperimentResult(
        fold_metrics=fold_df,
        summary_metrics=summary_df,
        oof_predictions=oof_df,
        fitted_full_pipelines=fitted_full,
        cv_strategy_description=cv_desc,
    )
