"""Software unit tests for alpha/beta diversity, PERMANOVA, and CLR feature naming (synthetic data)."""

from __future__ import annotations

from pathlib import Path
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from gutfunction.analysis.diversity import (
    compute_alpha_diversity,
    compute_distance_matrix,
    compute_pcoa,
    run_permanova,
)
from gutfunction.preprocessing.qc import CLRTransformer


def test_alpha_diversity_and_permanova_on_synthetic_groups() -> None:
    idx = [f"S{i}" for i in range(12)]
    labels = pd.Series(["Case"] * 6 + ["Control"] * 6, index=idx)
    mat = pd.DataFrame(
        {
            "f1": [80, 78, 82, 75, 79, 81, 10, 12, 8, 11, 9, 13],
            "f2": [10, 12, 8, 15, 11, 9, 80, 78, 82, 79, 81, 77],
            "f3": [10, 10, 10, 10, 10, 10, 10, 10, 10, 10, 10, 10],
        },
        index=idx,
        dtype=float,
    )
    alpha = compute_alpha_diversity(mat, prefix="tax")
    assert (alpha["tax_richness"] == 3).all()
    assert (alpha["tax_shannon"] > 0).all()

    dist = compute_distance_matrix(mat, metric="braycurtis")
    coords, var_ratio = compute_pcoa(dist, n_components=2)
    assert coords.shape == (12, 2)
    assert var_ratio[0] > 0.5

    perm = run_permanova(dist, labels, n_permutations=99, seed=42)
    assert perm["R2"] > 0.7
    assert perm["p_value"] < 0.05


def test_clr_get_feature_names_out() -> None:
    df = pd.DataFrame({"a": [1.0, 2.0], "b": [3.0, 4.0]})
    clr = CLRTransformer().fit(df)
    names = clr.get_feature_names_out(["a", "b"])
    assert list(names) == ["a", "b"]
