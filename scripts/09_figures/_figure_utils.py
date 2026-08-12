"""
Shared plotting helpers for the MLCLA-Net main figures.

The helpers intentionally use Matplotlib defaults unless a figure-specific
mapping is scientifically required. All scripts save publication-resolution
PNG output and optionally PDF/SVG according to the filename extension.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from _utils import read_table


def load_table(path):
    return read_table(path)


def ensure_output(path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    return path


def save_figure(fig, output, dpi=600):
    output = ensure_output(output)
    suffix = output.suffix.lower()
    if suffix not in {".png", ".pdf", ".svg", ".tif", ".tiff"}:
        raise ValueError(
            f"Unsupported figure extension {suffix!r}; use PNG, PDF, SVG, or TIFF."
        )
    fig.savefig(output, dpi=dpi, bbox_inches="tight")
    plt.close(fig)


def panel_label(ax, label):
    ax.text(
        -0.08, 1.05, label,
        transform=ax.transAxes,
        fontsize=12,
        fontweight="bold",
        va="top",
        ha="right",
    )


def first_existing_column(df, candidates, required=True):
    for col in candidates:
        if col in df.columns:
            return col
    if required:
        raise ValueError(
            f"None of the required columns {candidates} were found; "
            f"available={list(df.columns)}"
        )
    return None


def parse_gene_list(value):
    if pd.isna(value):
        return []
    text = str(value).strip()
    if not text:
        return []
    for sep in (";", ",", "|"):
        if sep in text:
            return [x.strip() for x in text.split(sep) if x.strip()]
    return [text]


def zscore_rows(matrix):
    x = matrix.astype(float)
    means = x.mean(axis=1)
    stds = x.std(axis=1, ddof=0).replace(0, np.nan)
    z = x.sub(means, axis=0).div(stds, axis=0)
    return z.fillna(0.0)


def read_expression(path):
    df = load_table(path)
    feature_col = df.columns[0]
    df[feature_col] = df[feature_col].astype(str)
    if df[feature_col].duplicated().any():
        raise ValueError(f"Duplicate feature identifiers in {path}")
    return df.set_index(feature_col).apply(pd.to_numeric, errors="coerce")


def read_metadata(path, sample_col, group_col):
    meta = load_table(path).copy()
    if sample_col not in meta.columns or group_col not in meta.columns:
        raise ValueError(
            f"Metadata requires {sample_col!r} and {group_col!r}; "
            f"available={list(meta.columns)}"
        )
    meta[sample_col] = meta[sample_col].astype(str)
    meta[group_col] = meta[group_col].astype(str)
    return meta
