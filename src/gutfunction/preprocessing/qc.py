"""Quality control, biological feature partitioning, filtering, and CLR transforms."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np
import pandas as pd
from sklearn.base import BaseEstimator, TransformerMixin


@dataclass(frozen=True)
class PathwayPartitionSummary:
    """Breakdown of HUMAnN3 pathway features into unstratified, stratified, and technical categories."""

    unstratified_columns: list[str]
    stratified_columns: list[str]
    technical_columns: list[str]
    stats: dict[str, Any]


def partition_pathway_features(
    pathways: pd.DataFrame,
    technical_prefixes: tuple[str, ...] = ("UNMAPPED", "UNINTEGRATED"),
) -> PathwayPartitionSummary:
    """Separate unstratified pathway rows from taxon-stratified rows and technical bins.

    In HUMAnN3 / curatedMetagenomicData pathway_abundance:
    - Stratified entries contain `|` (e.g., `PWY-1042: glycolysis|g__Bacteroides.s__Bacteroides_vulgatus`)
      and represent per-taxon contributions to a community pathway rather than independent pathways.
    - Technical categories (`UNMAPPED`, `UNINTEGRATED`) quantify unmapped or unintegrated reads.
    """
    cols = list(pathways.columns)
    technical_cols = [
        c for c in cols if any(c.startswith(prefix) for prefix in technical_prefixes)
    ]
    tech_set = set(technical_cols)
    stratified_cols = [c for c in cols if "|" in c and c not in tech_set]
    strat_set = set(stratified_cols)
    unstratified_cols = [c for c in cols if c not in tech_set and c not in strat_set]

    total_mass = float(pathways.to_numpy().sum())
    tech_mass = float(pathways[technical_cols].to_numpy().sum()) if technical_cols else 0.0
    strat_mass = float(pathways[stratified_cols].to_numpy().sum()) if stratified_cols else 0.0
    unstrat_mass = float(pathways[unstratified_cols].to_numpy().sum()) if unstratified_cols else 0.0

    stats = {
        "n_total_columns": len(cols),
        "n_unstratified": len(unstratified_cols),
        "n_stratified": len(stratified_cols),
        "n_technical": len(technical_cols),
        "technical_features": technical_cols,
        "technical_abundance_fraction": (tech_mass / total_mass) if total_mass > 0 else 0.0,
        "stratified_abundance_fraction": (strat_mass / total_mass) if total_mass > 0 else 0.0,
        "unstratified_abundance_fraction": (unstrat_mass / total_mass) if total_mass > 0 else 0.0,
    }
    return PathwayPartitionSummary(
        unstratified_columns=unstratified_cols,
        stratified_columns=stratified_cols,
        technical_columns=technical_cols,
        stats=stats,
    )


def compute_qc_report(
    matrix: pd.DataFrame,
    modality_name: str,
) -> tuple[dict[str, Any], pd.DataFrame, pd.DataFrame]:
    """Compute sample-level and feature-level QC metrics for a numeric abundance matrix."""
    arr = matrix.to_numpy(dtype=float)
    n_samples, n_features = arr.shape

    sample_sums = matrix.sum(axis=1)
    sample_nonzero = (matrix > 0).sum(axis=1)
    sample_qc = pd.DataFrame(
        {
            "sample_id": matrix.index,
            "total_abundance": sample_sums.values,
            "n_detected_features": sample_nonzero.values,
            "pct_zero": (matrix == 0).mean(axis=1).values * 100.0,
        }
    )

    prevalence = (matrix > 0).mean(axis=0)
    mean_ab = matrix.mean(axis=0)
    median_ab = matrix.median(axis=0)
    max_ab = matrix.max(axis=0)
    std_ab = matrix.std(axis=0)
    feature_qc = pd.DataFrame(
        {
            "feature": matrix.columns,
            "prevalence": prevalence.values,
            "n_nonzero_samples": (matrix > 0).sum(axis=0).values,
            "mean_abundance": mean_ab.values,
            "median_abundance": median_ab.values,
            "max_abundance": max_ab.values,
            "std_abundance": std_ab.values,
        }
    )

    summary = {
        "modality": modality_name,
        "n_samples": int(n_samples),
        "n_features": int(n_features),
        "n_missing_cells": int(np.isnan(arr).sum()),
        "global_sparsity_pct": float((arr == 0).mean() * 100.0),
        "sample_sum_min": float(sample_sums.min()),
        "sample_sum_median": float(sample_sums.median()),
        "sample_sum_max": float(sample_sums.max()),
        "features_zero_everywhere": int((prevalence == 0).sum()),
        "features_ge_10pct_prevalence": int((prevalence >= 0.10).sum()),
        "features_ge_20pct_prevalence": int((prevalence >= 0.20).sum()),
    }
    return summary, sample_qc, feature_qc


class PrevalenceFilter(BaseEstimator, TransformerMixin):
    """Filter features below minimum prevalence (and optional mean abundance) computed on training data only."""

    def __init__(self, min_prevalence: float = 0.10, min_mean_abundance: float = 0.0) -> None:
        self.min_prevalence = min_prevalence
        self.min_mean_abundance = min_mean_abundance

    def fit(self, X: pd.DataFrame | np.ndarray, y: Any = None) -> "PrevalenceFilter":
        arr = X.to_numpy(dtype=float) if isinstance(X, pd.DataFrame) else np.asarray(X, dtype=float)
        prev = (arr > 0).mean(axis=0)
        mean_ab = arr.mean(axis=0)
        self.keep_mask_ = (prev >= self.min_prevalence) & (mean_ab >= self.min_mean_abundance)
        if not np.any(self.keep_mask_):
            # Fallback to keeping non-zero features if threshold is overly strict
            self.keep_mask_ = prev > 0
        if isinstance(X, pd.DataFrame):
            self.feature_names_in_ = np.asarray(X.columns, dtype=object)
            self.selected_features_ = list(X.columns[self.keep_mask_])
        else:
            self.selected_features_ = list(np.flatnonzero(self.keep_mask_))
        return self

    def transform(self, X: pd.DataFrame | np.ndarray) -> np.ndarray:
        arr = X.to_numpy(dtype=float) if isinstance(X, pd.DataFrame) else np.asarray(X, dtype=float)
        return arr[:, self.keep_mask_]

    def get_feature_names_out(self, input_features: Any = None) -> np.ndarray:
        if input_features is not None:
            return np.asarray(input_features, dtype=object)[self.keep_mask_]
        if hasattr(self, "feature_names_in_"):
            return self.feature_names_in_[self.keep_mask_]
        return np.asarray([f"f_{i}" for i in self.selected_features_], dtype=object)


class CLRTransformer(BaseEstimator, TransformerMixin):
    """Centered Log-Ratio (CLR) transformation with training-fold-estimated pseudocount.

    Applies sample-wise CLR: log(x + eps) - mean(log(x + eps)), where `eps` is half the
    minimum positive value observed in the training fold (or a safe fallback 1e-6).
    """

    def __init__(self, pseudocount_strategy: str = "half_min_nonzero", fallback_eps: float = 1e-6) -> None:
        self.pseudocount_strategy = pseudocount_strategy
        self.fallback_eps = fallback_eps

    def fit(self, X: pd.DataFrame | np.ndarray, y: Any = None) -> "CLRTransformer":
        arr = X.to_numpy(dtype=float) if isinstance(X, pd.DataFrame) else np.asarray(X, dtype=float)
        pos = arr[arr > 0]
        if self.pseudocount_strategy == "half_min_nonzero" and pos.size > 0:
            self.eps_ = float(0.5 * np.min(pos))
        else:
            self.eps_ = float(self.fallback_eps)
        return self

    def transform(self, X: pd.DataFrame | np.ndarray) -> np.ndarray:
        arr = X.to_numpy(dtype=float) if isinstance(X, pd.DataFrame) else np.asarray(X, dtype=float)
        if np.any(arr < 0):
            raise ValueError("CLRTransformer received negative abundance values.")
        log_x = np.log(arr + self.eps_)
        row_means = np.mean(log_x, axis=1, keepdims=True)
        return log_x - row_means

    def get_feature_names_out(self, input_features: Any = None) -> np.ndarray:
        if input_features is not None:
            return np.asarray(input_features, dtype=object)
        return np.asarray([], dtype=object)
