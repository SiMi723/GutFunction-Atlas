"""Software unit tests for leakage-safe ML experiment pipeline (synthetic data)."""

from __future__ import annotations

from pathlib import Path
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from gutfunction.models.experiment import run_comparative_ml_experiment


def test_comparative_ml_runs_without_subject_leakage() -> None:
    rng = np.random.default_rng(7)
    n_subjects = 40
    # 2 repeated samples per subject -> 80 samples total
    subj_ids = np.repeat([f"SUBJ_{i}" for i in range(n_subjects)], 2)
    sample_ids = [f"SMP_{i}" for i in range(2 * n_subjects)]
    y_subj = np.array([1] * (n_subjects // 2) + [0] * (n_subjects // 2))
    y = pd.Series(np.repeat(y_subj, 2), index=sample_ids)
    subjects = pd.Series(subj_ids, index=sample_ids)

    signal = np.where(y.to_numpy() == 1, 50.0, 10.0) + rng.normal(0, 5.0, len(y))
    tax = pd.DataFrame(
        {
            "sp1": np.maximum(signal, 0.1),
            "sp2": rng.uniform(5, 25, len(y)),
            "sp3": rng.uniform(5, 25, len(y)),
        },
        index=sample_ids,
    )
    pw = pd.DataFrame(
        {
            "PWY-1": np.maximum(signal * 10.0, 1.0),
            "PWY-2": rng.uniform(100, 300, len(y)),
            "PWY-3": rng.uniform(100, 300, len(y)),
        },
        index=sample_ids,
    )

    res = run_comparative_ml_experiment(
        taxonomy_df=tax,
        pathway_df=pw,
        y=y,
        subject_ids=subjects,
        min_prevalence=0.1,
        n_splits=4,
        n_repeats=1,
        seed=42,
        model_names=("logistic_regression", "random_forest"),
        tune_hyperparameters=False,
    )
    assert "StratifiedGroupKFold" in res.cv_strategy_description
    assert set(res.summary_metrics["feature_set"]) == {
        "Model A: Taxonomy Only",
        "Model B: Pathways Only",
        "Model C: Combined",
    }
    assert (res.summary_metrics["roc_auc_mean"] > 0.85).all()
