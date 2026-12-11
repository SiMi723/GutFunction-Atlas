"""Software unit tests for differential abundance statistics and BH FDR (synthetic data)."""

from __future__ import annotations

from pathlib import Path
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from gutfunction.preprocessing.qc import CLRTransformer
from gutfunction.statistics.differential import run_differential_analysis


def test_differential_analysis_detects_synthetic_signal() -> None:
    rng = np.random.default_rng(123)
    n_per_group = 30
    idx = [f"S{i}" for i in range(2 * n_per_group)]
    y = pd.Series([1] * n_per_group + [0] * n_per_group, index=idx)

    # Feature 1 strongly enriched in cases; Feature 2 null noise
    f_case = np.concatenate([rng.uniform(40, 80, n_per_group), rng.uniform(1, 5, n_per_group)])
    f_null = rng.uniform(10, 20, 2 * n_per_group)
    f_bal = 100.0 - f_case - f_null
    raw = pd.DataFrame({"enriched_feat": f_case, "null_feat": f_null, "other_feat": np.maximum(f_bal, 1.0)}, index=idx)
    clr = pd.DataFrame(CLRTransformer().fit_transform(raw), index=idx, columns=raw.columns)

    res = run_differential_analysis(raw, clr, y, n_bootstrap=50, seed=42)
    row_enriched = res[res["feature"] == "enriched_feat"].iloc[0]
    row_null = res[res["feature"] == "null_feat"].iloc[0]

    assert row_enriched["cliffs_delta"] > 0.8
    assert bool(row_enriched["significant_fdr_05"]) is True
    assert row_null["q_value_bh"] > 0.05
