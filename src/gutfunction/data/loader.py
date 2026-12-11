"""Data loading, modality alignment, integrity validation, and subject deduplication."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd


@dataclass(frozen=True)
class AlignedCohortData:
    """Validated, sample-aligned multi-modal microbiome cohort dataset."""

    metadata: pd.DataFrame
    taxonomy: pd.DataFrame
    pathways: pd.DataFrame
    y: pd.Series
    subject_ids: pd.Series
    audit_log: dict[str, Any]


def load_and_align_raw_tables(
    raw_dir: str | Path,
    target_column: str,
    positive_label: str,
    negative_label: str,
    subject_id_col: str = "subject_id",
    sample_id_col: str = "sample_id",
    deduplicate_subjects: bool = True,
    repeated_measures_strategy: str = "first_per_subject",
) -> AlignedCohortData:
    """Load extracted R tables, validate alignment, encode binary target, and handle repeated measures.

    Matrices exported from R have samples as rows (indexed by sample_id) or first column `sample_id`.
    """
    raw_path = Path(raw_dir)
    meta_path = raw_path / "sample_metadata.csv"
    tax_path = raw_path / "relative_abundance.csv"
    path_path = raw_path / "pathway_abundance.csv"

    for p in (meta_path, tax_path, path_path):
        if not p.exists():
            raise FileNotFoundError(f"Required raw data file not found: {p}")

    meta = pd.read_csv(meta_path, dtype={sample_id_col: str, subject_id_col: str})
    tax = pd.read_csv(tax_path, index_col=0)
    pw = pd.read_csv(path_path, index_col=0)
    tax.index = tax.index.astype(str)
    pw.index = pw.index.astype(str)

    # Validate no duplicate sample IDs in any modality
    if meta[sample_id_col].duplicated().any():
        dups = meta.loc[meta[sample_id_col].duplicated(), sample_id_col].tolist()
        raise ValueError(f"Duplicate sample IDs in metadata: {dups[:5]}")
    if tax.index.duplicated().any():
        raise ValueError("Duplicate sample IDs in taxonomy matrix")
    if pw.index.duplicated().any():
        raise ValueError("Duplicate sample IDs in pathway matrix")

    meta = meta.set_index(sample_id_col, drop=False)
    meta.index.name = None

    # Check exact sample intersection across all three tables
    meta_ids = set(meta.index)
    tax_ids = set(tax.index)
    pw_ids = set(pw.index)

    common_ids = sorted(meta_ids & tax_ids & pw_ids)
    if not common_ids:
        raise ValueError("Zero overlapping sample_ids across metadata, taxonomy, and pathways.")

    dropped_from_meta = len(meta_ids - set(common_ids))
    dropped_from_tax = len(tax_ids - set(common_ids))
    dropped_from_pw = len(pw_ids - set(common_ids))
    if dropped_from_meta or dropped_from_tax or dropped_from_pw:
        raise ValueError(
            f"Silent sample mismatch detected: dropped meta={dropped_from_meta}, "
            f"tax={dropped_from_tax}, pathways={dropped_from_pw}"
        )

    meta = meta.loc[common_ids].copy()

    # Keep only samples belonging to the two specified phenotype classes
    valid_mask = meta[target_column].isin([positive_label, negative_label])
    n_excluded_phenotype = int((~valid_mask).sum())
    meta = meta.loc[valid_mask].copy()

    if meta[subject_id_col].isna().any():
        n_missing_subj = int(meta[subject_id_col].isna().sum())
        raise ValueError(f"Found {n_missing_subj} samples with missing {subject_id_col}.")

    n_samples_pre_dedup = int(len(meta))
    n_unique_subjects = int(meta[subject_id_col].nunique())

    if deduplicate_subjects and n_samples_pre_dedup > n_unique_subjects:
        meta = _select_one_sample_per_subject(
            meta=meta,
            subject_id_col=subject_id_col,
            sample_id_col=sample_id_col,
            strategy=repeated_measures_strategy,
        )

    ordered_ids = meta[sample_id_col].tolist()
    tax = tax.loc[ordered_ids].copy()
    pw = pw.loc[ordered_ids].copy()

    # Final strict ordering and identity assertion
    assert list(meta.index) == ordered_ids
    assert list(tax.index) == ordered_ids
    assert list(pw.index) == ordered_ids

    # Numeric coercion & NaN check
    tax = tax.apply(pd.to_numeric, errors="raise")
    pw = pw.apply(pd.to_numeric, errors="raise")
    if tax.isna().any().any():
        raise ValueError("NaN values found in taxonomic abundance matrix.")
    if pw.isna().any().any():
        raise ValueError("NaN values found in pathway abundance matrix.")

    y = (meta[target_column] == positive_label).astype(int)
    y.name = "target"
    subject_ids = meta[subject_id_col].astype(str)

    audit_log = {
        "n_samples_raw_aligned": n_samples_pre_dedup,
        "n_excluded_non_target_phenotype": n_excluded_phenotype,
        "n_unique_subjects": n_unique_subjects,
        "deduplicate_subjects": deduplicate_subjects,
        "repeated_measures_strategy": repeated_measures_strategy,
        "n_samples_final": int(len(meta)),
        "n_positive": int((y == 1).sum()),
        "n_negative": int((y == 0).sum()),
        "positive_label": positive_label,
        "negative_label": negative_label,
        "n_tax_features_raw": int(tax.shape[1]),
        "n_pathway_features_raw": int(pw.shape[1]),
    }

    return AlignedCohortData(
        metadata=meta,
        taxonomy=tax,
        pathways=pw,
        y=y,
        subject_ids=subject_ids,
        audit_log=audit_log,
    )


def _select_one_sample_per_subject(
    meta: pd.DataFrame,
    subject_id_col: str,
    sample_id_col: str,
    strategy: str,
) -> pd.DataFrame:
    """Select one deterministic baseline/first sample per subject to preserve independence."""
    work = meta.reset_index(drop=True).copy()
    sort_cols = [subject_id_col]
    if "days_from_first_collection" in work.columns and work["days_from_first_collection"].notna().any():
        sort_cols.append("days_from_first_collection")
    elif "visit_number" in work.columns and work["visit_number"].notna().any():
        sort_cols.append("visit_number")
    sort_cols.append(sample_id_col)

    work = work.sort_values(by=sort_cols, ascending=True, kind="mergesort")
    if strategy in ("baseline_or_first_per_subject", "first_per_subject"):
        deduped = work.drop_duplicates(subset=[subject_id_col], keep="first")
    else:
        raise ValueError(f"Unsupported repeated_measures_strategy: {strategy}")

    deduped = deduped.sort_values(by=sample_id_col, kind="mergesort").set_index(sample_id_col, drop=False)
    deduped.index.name = None
    return deduped
