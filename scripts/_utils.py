"""
Shared utility functions for the MLCLA-Net reproducibility workflow.

The helpers in this module provide consistent file I/O, logging, configuration
loading, normalization, probe-to-symbol collapsing, and Benjamini-Hochberg
multiple-testing correction for the repository scripts.
"""

from __future__ import annotations

import argparse
import logging
from pathlib import Path
from typing import Iterable

import numpy as np
import pandas as pd
import yaml


def setup_logger(name: str = "MLCLA-Net") -> logging.Logger:
    """Create or return the repository logger."""
    logger = logging.getLogger(name)

    if not logger.handlers:
        handler = logging.StreamHandler()
        handler.setFormatter(logging.Formatter("[%(levelname)s] %(message)s"))
        logger.addHandler(handler)

    logger.setLevel(logging.INFO)
    logger.propagate = False
    return logger


LOGGER = setup_logger()


def repo_root() -> Path:
    """Return the repository root when this file is stored as scripts/_utils.py."""
    return Path(__file__).resolve().parents[1]


def load_yaml(path: str | Path) -> dict:
    """Load a YAML mapping from disk."""
    path = Path(path)

    if not path.exists():
        raise FileNotFoundError(f"YAML file not found: {path}")

    with path.open("r", encoding="utf-8") as handle:
        data = yaml.safe_load(handle)

    if data is None:
        return {}

    if not isinstance(data, dict):
        raise ValueError(
            f"Expected a YAML mapping in {path}, got {type(data).__name__}."
        )

    return data


def ensure_parent(path: str | Path) -> Path:
    """Create the parent directory for an output path and return the Path."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    return path


def read_table(
    path: str | Path,
    sheet_name: str | int | None = None,
) -> pd.DataFrame:
    """
    Read a supported tabular file into a DataFrame.

    Supported formats:
      - CSV
      - TSV/TAB
      - TXT with delimiter auto-detection
      - XLSX/XLS

    For Excel files, the first worksheet is read when sheet_name is omitted.
    This avoids pandas' sheet_name=None behavior, which returns a dictionary
    rather than a DataFrame.
    """
    path = Path(path)

    if not path.exists():
        raise FileNotFoundError(f"Table not found: {path}")

    suffix = path.suffix.lower()

    if suffix in {".xlsx", ".xls"}:
        selected_sheet = 0 if sheet_name is None else sheet_name
        table = pd.read_excel(path, sheet_name=selected_sheet)

    elif suffix == ".csv":
        table = pd.read_csv(path)

    elif suffix in {".tsv", ".tab"}:
        table = pd.read_csv(path, sep="\t")

    elif suffix == ".txt":
        table = pd.read_csv(path, sep=None, engine="python")

    else:
        raise ValueError(
            f"Unsupported table format {suffix!r} for {path}. "
            "Supported: .csv, .tsv, .tab, .txt, .xlsx, .xls"
        )

    if not isinstance(table, pd.DataFrame):
        raise TypeError(
            f"Expected DataFrame from {path}, got {type(table).__name__}."
        )

    return table


def write_table(
    df: pd.DataFrame,
    path: str | Path,
    index: bool = False,
) -> None:
    """
    Write a DataFrame using the output filename extension.

    Supported formats:
      - CSV
      - TSV/TAB/TXT
      - XLSX/XLS
    """
    if not isinstance(df, pd.DataFrame):
        raise TypeError(
            f"write_table expects a pandas DataFrame, got {type(df).__name__}."
        )

    path = ensure_parent(path)
    suffix = path.suffix.lower()

    if suffix in {".xlsx", ".xls"}:
        df.to_excel(path, index=index)

    elif suffix == ".csv":
        df.to_csv(path, index=index)

    elif suffix in {".tsv", ".tab", ".txt"}:
        df.to_csv(path, sep="\t", index=index)

    else:
        raise ValueError(
            f"Unsupported output format {suffix!r} for {path}. "
            "Supported: .csv, .tsv, .tab, .txt, .xlsx, .xls"
        )


def log2_transform(
    df: pd.DataFrame,
    pseudo_count: float = 1.0,
) -> pd.DataFrame:
    """
    Apply log2(x + pseudo_count) to a numeric expression matrix.

    The transformation is rejected if any transformed argument would be
    non-positive.
    """
    if pseudo_count < 0:
        raise ValueError("pseudo_count must be non-negative.")

    numeric = df.astype(float)

    if ((numeric + pseudo_count) <= 0).to_numpy().any():
        raise ValueError(
            "log2 transformation encountered values with "
            "expression + pseudo_count <= 0."
        )

    return np.log2(numeric + pseudo_count)


def quantile_normalize(df: pd.DataFrame) -> pd.DataFrame:
    """
    Quantile-normalize the columns of a complete numeric expression matrix.

    This preserves the repository's original sorted-rank mean implementation.
    Missing values are rejected because their rank behavior is undefined in
    this implementation.
    """
    values = df.to_numpy(dtype=float)

    if np.isnan(values).any():
        raise ValueError(
            "quantile_normalize requires a complete matrix without missing values."
        )

    sorted_idx = np.argsort(values, axis=0, kind="mergesort")
    sorted_values = np.sort(values, axis=0)
    mean_ranks = sorted_values.mean(axis=1)

    normalized = np.zeros(values.shape, dtype=float)
    for col in range(values.shape[1]):
        normalized[sorted_idx[:, col], col] = mean_ranks

    return pd.DataFrame(
        normalized,
        index=df.index.copy(),
        columns=df.columns.copy(),
    )


def collapse_by_symbol(
    expression: pd.DataFrame,
    annotation: pd.DataFrame,
    probe_col: str,
    symbol_col: str,
    agg: str = "mean",
) -> pd.DataFrame:
    """
    Map probe-level expression rows to gene/miRNA symbols and collapse duplicates.

    Supported aggregation rules: mean, median.
    """
    if probe_col not in annotation.columns:
        raise ValueError(
            f"Probe column {probe_col!r} not found in annotation table."
        )
    if symbol_col not in annotation.columns:
        raise ValueError(
            f"Symbol column {symbol_col!r} not found in annotation table."
        )
    if agg not in {"mean", "median"}:
        raise ValueError("agg must be 'mean' or 'median'.")

    ann = annotation[[probe_col, symbol_col]].dropna().copy()
    ann[probe_col] = ann[probe_col].astype(str).str.strip()
    ann[symbol_col] = ann[symbol_col].astype(str).str.strip()

    ann = ann[
        (ann[probe_col] != "")
        & (ann[symbol_col] != "")
    ]

    probe_symbol_counts = ann.groupby(probe_col)[symbol_col].nunique()
    ambiguous = probe_symbol_counts[probe_symbol_counts > 1]
    if not ambiguous.empty:
        examples = ambiguous.index.tolist()[:10]
        raise ValueError(
            "Annotation contains probes mapping to multiple distinct symbols. "
            "Resolve ambiguous mappings before collapse. "
            f"Examples: {examples}"
        )

    ann = ann.drop_duplicates(subset=[probe_col], keep="first")

    expr = expression.copy()
    expr.index = expr.index.astype(str).str.strip()

    shared_probes = expr.index.intersection(ann[probe_col])
    expr = expr.loc[shared_probes]

    mapper = ann.set_index(probe_col)[symbol_col].to_dict()
    expr.index = expr.index.map(mapper)

    expr = expr[expr.index.notna()]
    expr = expr[expr.index.astype(str).str.strip() != ""]

    if agg == "median":
        return expr.groupby(expr.index, sort=True).median()

    return expr.groupby(expr.index, sort=True).mean()


def benjamini_hochberg(
    p_values: Iterable[float],
) -> np.ndarray:
    """
    Benjamini-Hochberg FDR adjustment.

    Input values must be finite probabilities in [0, 1].
    Output order matches input order.
    """
    p = np.asarray(list(p_values), dtype=float)

    if p.ndim != 1:
        p = p.ravel()

    n = len(p)
    if n == 0:
        return np.array([], dtype=float)

    if not np.isfinite(p).all():
        raise ValueError(
            "Benjamini-Hochberg correction requires finite p-values."
        )

    if ((p < 0) | (p > 1)).any():
        raise ValueError(
            "Benjamini-Hochberg correction requires p-values in [0, 1]."
        )

    order = np.argsort(p, kind="mergesort")
    ranked = p[order]

    adjusted = ranked * n / np.arange(1, n + 1, dtype=float)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    adjusted = np.clip(adjusted, 0.0, 1.0)

    output = np.empty(n, dtype=float)
    output[order] = adjusted
    return output


def parse_args(description: str) -> argparse.ArgumentParser:
    """Create a standard repository argument parser with config support."""
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument(
        "--config",
        default="config/config.yaml",
        help="Path to project configuration YAML.",
    )
    return parser
