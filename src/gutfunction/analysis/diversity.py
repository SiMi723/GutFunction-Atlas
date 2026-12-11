"""Alpha diversity, beta diversity ordination (PCoA), and PERMANOVA analysis."""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd
from scipy.spatial.distance import pdist, squareform


def compute_alpha_diversity(matrix: pd.DataFrame, prefix: str = "tax") -> pd.DataFrame:
    """Compute observed richness, Shannon entropy, Simpson index (1 - D), and Pielou evenness."""
    arr = matrix.to_numpy(dtype=float)
    row_sums = arr.sum(axis=1, keepdims=True)
    # Normalize rows to proportions for entropy calculation
    props = np.divide(arr, row_sums, out=np.zeros_like(arr), where=row_sums > 0)

    richness = (arr > 0).sum(axis=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        log_p = np.where(props > 0, np.log(props), 0.0)
    shannon = -np.sum(props * log_p, axis=1)
    simpson = 1.0 - np.sum(props ** 2, axis=1)
    pielou = np.where(richness > 1, shannon / np.log(np.maximum(richness, 2)), 0.0)

    return pd.DataFrame(
        {
            "sample_id": matrix.index,
            f"{prefix}_richness": richness,
            f"{prefix}_shannon": shannon,
            f"{prefix}_simpson": simpson,
            f"{prefix}_pielou_evenness": pielou,
        }
    ).set_index("sample_id")


def compute_distance_matrix(matrix: pd.DataFrame, metric: str = "braycurtis") -> pd.DataFrame:
    """Compute pairwise sample distance matrix (`braycurtis` or `euclidean` for Aitchison on CLR)."""
    arr = matrix.to_numpy(dtype=float)
    dists = squareform(pdist(arr, metric=metric))
    return pd.DataFrame(dists, index=matrix.index, columns=matrix.index)


def compute_pcoa(distance_matrix: pd.DataFrame, n_components: int = 3) -> tuple[pd.DataFrame, np.ndarray]:
    """Classical multidimensional scaling (PCoA) on a symmetric dissimilarity matrix."""
    D = distance_matrix.to_numpy(dtype=float)
    n = D.shape[0]
    D2 = D ** 2
    H = np.eye(n) - np.ones((n, n)) / n
    B = -0.5 * H @ D2 @ H

    eigvals, eigvecs = np.linalg.eigh(B)
    idx = np.argsort(eigvals)[::-1]
    eigvals = eigvals[idx]
    eigvecs = eigvecs[:, idx]

    pos_vals = np.maximum(eigvals, 0.0)
    total_pos = pos_vals.sum()
    explained_ratio = pos_vals / total_pos if total_pos > 0 else np.zeros_like(pos_vals)

    k = min(n_components, n)
    coords = eigvecs[:, :k] * np.sqrt(pos_vals[:k])
    coord_df = pd.DataFrame(
        coords,
        index=distance_matrix.index,
        columns=[f"PCo{i + 1}" for i in range(k)],
    )
    return coord_df, explained_ratio[:k]


def run_permanova(
    distance_matrix: pd.DataFrame,
    group_labels: pd.Series,
    n_permutations: int = 999,
    seed: int = 42,
) -> dict[str, Any]:
    """One-way PERMANOVA (Anderson 2001) on a precomputed distance matrix.

    Assumes one observation per independent subject.
    """
    aligned_labels = group_labels.loc[distance_matrix.index].to_numpy()
    D = distance_matrix.to_numpy(dtype=float)
    n = D.shape[0]
    D2 = D ** 2

    def _pseudo_f(labels: np.ndarray) -> tuple[float, float]:
        unique_groups = np.unique(labels)
        g = len(unique_groups)
        ss_total = np.sum(D2) / (2.0 * n)
        ss_within = 0.0
        for grp in unique_groups:
            mask = labels == grp
            nk = int(np.sum(mask))
            if nk > 1:
                sub = D2[np.ix_(mask, mask)]
                ss_within += np.sum(sub) / (2.0 * nk)
        ss_among = ss_total - ss_within
        r2 = ss_among / ss_total if ss_total > 0 else 0.0
        denom = ss_within / (n - g) if (n - g) > 0 else 0.0
        f_stat = (ss_among / (g - 1)) / denom if (g > 1 and denom > 0) else 0.0
        return float(f_stat), float(r2)

    obs_f, obs_r2 = _pseudo_f(aligned_labels)
    rng = np.random.default_rng(seed)
    ge_count = 1
    for _ in range(n_permutations):
        perm_labels = rng.permutation(aligned_labels)
        perm_f, _ = _pseudo_f(perm_labels)
        if perm_f >= obs_f:
            ge_count += 1
    p_value = ge_count / (n_permutations + 1)

    return {
        "n_samples": int(n),
        "n_groups": int(len(np.unique(aligned_labels))),
        "pseudo_F": obs_f,
        "R2": obs_r2,
        "p_value": float(p_value),
        "n_permutations": int(n_permutations),
    }
