"""Software unit tests for pathway partitioning, prevalence filtering, and CLR transform (synthetic data)."""

from __future__ import annotations

from pathlib import Path
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from gutfunction.preprocessing.qc import CLRTransformer, PrevalenceFilter, partition_pathway_features


def test_pathway_partitioning_separates_unstratified_stratified_technical() -> None:
    df = pd.DataFrame(
        {
            "UNMAPPED": [100.0, 120.0],
            "UNINTEGRATED": [200.0, 180.0],
            "PWY-1042: glycolysis": [50.0, 60.0],
            "PWY-1042: glycolysis|g__Bacteroides.s__Bacteroides_vulgatus": [30.0, 40.0],
            "PWY-5100: pyruvate fermentation": [20.0, 10.0],
        },
        index=["S1", "S2"],
    )
    part = partition_pathway_features(df)
    assert part.technical_columns == ["UNMAPPED", "UNINTEGRATED"]
    assert part.stratified_columns == ["PWY-1042: glycolysis|g__Bacteroides.s__Bacteroides_vulgatus"]
    assert part.unstratified_columns == ["PWY-1042: glycolysis", "PWY-5100: pyruvate fermentation"]


def test_prevalence_filter_fit_transform() -> None:
    df = pd.DataFrame(
        {
            "common": [1.0, 2.0, 3.0, 4.0],
            "rare": [0.0, 0.0, 0.0, 1.0],
        }
    )
    pf = PrevalenceFilter(min_prevalence=0.5)
    out = pf.fit_transform(df)
    assert out.shape == (4, 1)
    assert list(pf.get_feature_names_out()) == ["common"]


def test_clr_rows_sum_to_zero() -> None:
    df = pd.DataFrame(
        {
            "f1": [10.0, 0.0, 5.0],
            "f2": [20.0, 30.0, 15.0],
            "f3": [70.0, 70.0, 80.0],
        }
    )
    clr = CLRTransformer()
    transformed = clr.fit_transform(df)
    assert np.allclose(transformed.sum(axis=1), 0.0, atol=1e-10)
