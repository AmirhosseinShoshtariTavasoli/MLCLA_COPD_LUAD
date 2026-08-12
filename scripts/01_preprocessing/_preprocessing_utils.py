"""
Shared helpers for MLCLA-Net discovery-dataset preprocessing.

Numerical feature-filtering thresholds are supplied explicitly by the caller.
The manuscript describes low-expression/low-variance filtering but does not
define one universal numerical cutoff for every input representation.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from _utils import LOGGER, read_table, write_table


FINAL_FEATURE_COUNTS = {
    ("COPD", "miRNA"): 378,
    ("COPD", "mRNA"): 15641,
    ("LUAD", "miRNA"): 1046,
    ("LUAD", "mRNA"): 19203,
}


def load_feature_matrix(path: str | Path, index_col: int = 0) -> pd.DataFrame:
    table = read_table(path).copy()

    if table.empty:
        raise ValueError(f"Expression table is empty: {path}")

    if not 0 <= index_col < len(table.columns):
        raise ValueError(
            f"index_col={index_col} is outside the available columns."
        )

    feature_col = table.columns[index_col]
    table[feature_col] = table[feature_col].astype(str).str.strip()

    if (table[feature_col] == "").any():
        raise ValueError("Expression matrix contains empty feature identifiers.")

    if table[feature_col].duplicated().any():
        examples = (
            table.loc[
                table[feature_col].duplicated(keep=False),
                feature_col,
            ]
            .head(10)
            .tolist()
        )
        raise ValueError(
            "Expression input contains duplicate row identifiers before "
            f"preprocessing. Examples: {examples}"
        )

    expr = table.set_index(feature_col)
    expr = expr.apply(pd.to_numeric, errors="coerce")

    if expr.isna().all(axis=1).any():
        examples = expr.index[expr.isna().all(axis=1)].tolist()[:10]
        raise ValueError(
            "Features with no numeric expression values were found. "
            f"Examples: {examples}"
        )

    return expr


def filter_features(
    expr: pd.DataFrame,
    min_expression: float | None = None,
    min_samples_at_or_above: int | None = None,
    min_variance: float | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """
    Apply explicit expression and/or variance filters.

    Expression filter:
      retain feature if at least min_samples_at_or_above samples have
      expression >= min_expression.

    Variance filter:
      retain feature if sample variance >= min_variance.
    """
    before = len(expr)
    keep = pd.Series(True, index=expr.index)

    if min_expression is not None:
        if min_samples_at_or_above is None:
            raise ValueError(
                "min_samples_at_or_above is required when min_expression is used."
            )
        if min_samples_at_or_above <= 0:
            raise ValueError("min_samples_at_or_above must be positive.")

        keep &= (
            expr.ge(float(min_expression))
            .sum(axis=1)
            .ge(int(min_samples_at_or_above))
        )

    if min_variance is not None:
        if min_variance < 0:
            raise ValueError("min_variance must be non-negative.")
        keep &= expr.var(axis=1, ddof=1).ge(float(min_variance))

    filtered = expr.loc[keep].copy()

    audit = pd.DataFrame([{
        "features_before_filter": before,
        "features_after_filter": len(filtered),
        "removed_features": before - len(filtered),
        "min_expression": min_expression,
        "min_samples_at_or_above": min_samples_at_or_above,
        "min_variance": min_variance,
    }])

    return filtered, audit


def validate_final_feature_count(
    expr: pd.DataFrame,
    disease: str,
    modality: str,
) -> None:
    key = (disease, modality)
    expected = FINAL_FEATURE_COUNTS[key]

    if len(expr) != expected:
        raise ValueError(
            f"{disease} {modality} retained features={len(expr)}, "
            f"expected={expected}."
        )


def counts_to_per_million(expr: pd.DataFrame) -> pd.DataFrame:
    totals = expr.sum(axis=0)

    if (totals <= 0).any():
        bad = totals.index[totals <= 0].tolist()
        raise ValueError(
            "Cannot convert to per-million abundance because one or more "
            f"samples have non-positive library totals: {bad[:10]}"
        )

    return expr.div(totals, axis=1) * 1_000_000.0


def normalize_tcga_sample_barcode(value: object) -> str:
    """
    Convert TCGA aliquot/file-level barcodes to sample-level barcodes.

    Example:
      TCGA-AB-1234-01A-01R-0000-07 -> TCGA-AB-1234-01A
    """
    text = str(value).strip()

    if not text.upper().startswith("TCGA-"):
        return text

    parts = text.split("-")
    if len(parts) < 4:
        return text

    return "-".join(parts[:4])


def harmonize_tcga_columns(expr: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """
    Harmonize TCGA expression columns to sample-level barcodes.

    If multiple columns collapse to the same sample barcode, expression is
    averaged across those columns and the event is recorded in the audit table.
    """
    original = list(map(str, expr.columns))
    normalized = [normalize_tcga_sample_barcode(c) for c in original]

    mapping = pd.DataFrame({
        "original_sample": original,
        "harmonized_sample": normalized,
    })

    work = expr.copy()
    work.columns = normalized

    if work.columns.duplicated().any():
        work = work.T.groupby(level=0, sort=False).mean().T

    return work, mapping


def write_expression(
    expr: pd.DataFrame,
    output: str | Path,
    feature_name: str,
) -> None:
    frame = expr.copy()
    frame.index.name = feature_name
    write_table(frame.reset_index(), output)
