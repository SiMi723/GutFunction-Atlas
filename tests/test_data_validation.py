"""Software unit tests for data alignment, validation, and subject deduplication (synthetic fixtures)."""

from __future__ import annotations

from pathlib import Path
import sys

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from gutfunction.data.loader import load_and_align_raw_tables


def _write_synthetic_cohort(tmp_path: Path, duplicate_sample: bool = False, mismatch: bool = False) -> None:
    meta = pd.DataFrame(
        {
            "sample_id": ["S1", "S2", "S3", "S4"],
            "subject_id": ["P1", "P1", "P2", "P3"],
            "study_condition": ["CRC", "CRC", "control", "control"],
            "days_from_first_collection": [0, 30, 0, 0],
        }
    )
    if duplicate_sample:
        meta = pd.concat([meta, meta.iloc[[0]]], ignore_index=True)

    tax = pd.DataFrame(
        {"sp_a": [10.0, 20.0, 30.0, 40.0], "sp_b": [90.0, 80.0, 70.0, 60.0]},
        index=["S1", "S2", "S3", "S4"],
    )
    pw_index = ["S1", "S2", "S3", "S999"] if mismatch else ["S4", "S2", "S1", "S3"]
    pw = pd.DataFrame(
        {"PWY-1": [100.0, 200.0, 300.0, 400.0], "PWY-2": [50.0, 40.0, 30.0, 20.0]},
        index=pw_index,
    )
    meta.to_csv(tmp_path / "sample_metadata.csv", index=False)
    tax.to_csv(tmp_path / "relative_abundance.csv")
    pw.to_csv(tmp_path / "pathway_abundance.csv")


def test_load_align_deduplicates_subjects_and_orders_identically(tmp_path: Path) -> None:
    _write_synthetic_cohort(tmp_path)
    aligned = load_and_align_raw_tables(
        raw_dir=tmp_path,
        target_column="study_condition",
        positive_label="CRC",
        negative_label="control",
        deduplicate_subjects=True,
    )
    assert list(aligned.metadata.index) == ["S1", "S3", "S4"]
    assert list(aligned.taxonomy.index) == ["S1", "S3", "S4"]
    assert list(aligned.pathways.index) == ["S1", "S3", "S4"]
    assert aligned.audit_log["n_unique_subjects"] == 3
    assert aligned.audit_log["n_samples_final"] == 3
    assert int(aligned.y.sum()) == 1


def test_duplicate_sample_id_raises(tmp_path: Path) -> None:
    _write_synthetic_cohort(tmp_path, duplicate_sample=True)
    with pytest.raises(ValueError, match="Duplicate sample IDs"):
        load_and_align_raw_tables(tmp_path, "study_condition", "CRC", "control")


def test_mismatched_sample_id_raises(tmp_path: Path) -> None:
    _write_synthetic_cohort(tmp_path, mismatch=True)
    with pytest.raises(ValueError, match="Silent sample mismatch"):
        load_and_align_raw_tables(tmp_path, "study_condition", "CRC", "control")
