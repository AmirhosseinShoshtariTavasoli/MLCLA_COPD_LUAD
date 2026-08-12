"""
Generate sample-level PCA and hierarchical-clustering QC summaries.

This script does not automatically remove samples. It provides deterministic
QC outputs and can optionally apply an explicit exclusion list supplied by the
analyst, preserving a record of any exclusions.
"""

from __future__ import annotations

from pathlib import Path
import sys
sys.path.append(str(Path(__file__).resolve().parents[1]))

import argparse

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import linkage
from scipy.spatial.distance import pdist

from _preprocessing_utils import load_feature_matrix, write_expression
from _utils import LOGGER, read_table, write_table


def pca_samples(expr: pd.DataFrame, top_variable_features: int | None):
    work = expr.copy()

    if top_variable_features is not None:
        if top_variable_features <= 1:
            raise ValueError("--top-variable-features must exceed 1.")
        variances = work.var(axis=1, ddof=1)
        selected = variances.nlargest(
            min(top_variable_features, len(variances))
        ).index
        work = work.loc[selected]

    x = work.T.to_numpy(dtype=float)

    if np.isnan(x).any():
        raise ValueError("PCA QC requires a matrix without missing values.")

    # Center features; use SVD to avoid an additional sklearn dependency.
    x = x - x.mean(axis=0, keepdims=True)
    u, s, _ = np.linalg.svd(x, full_matrices=False)

    scores = u * s
    variance = s ** 2
    explained = (
        variance / variance.sum()
        if variance.sum() > 0
        else np.zeros_like(variance)
    )

    pc1 = scores[:, 0] if scores.shape[1] >= 1 else np.zeros(len(work.columns))
    pc2 = scores[:, 1] if scores.shape[1] >= 2 else np.zeros(len(work.columns))

    coords = pd.DataFrame({
        "sample": work.columns.astype(str),
        "PC1": pc1,
        "PC2": pc2,
        "PC1_explained_variance_fraction": explained[0] if len(explained) else 0.0,
        "PC2_explained_variance_fraction": explained[1] if len(explained) > 1 else 0.0,
    })

    return coords, work


def main():
    parser = argparse.ArgumentParser(
        description="Generate PCA and hierarchical-clustering sample QC outputs."
    )
    parser.add_argument("--expression", required=True)
    parser.add_argument("--index-col", type=int, default=0)
    parser.add_argument("--top-variable-features", type=int, default=None)
    parser.add_argument(
        "--exclude-samples-file",
        default=None,
        help="Optional one-column table of explicitly excluded sample identifiers.",
    )
    parser.add_argument(
        "--feature-name",
        default="feature",
    )
    parser.add_argument(
        "--output-dir",
        default="results/intermediate/preprocessing/qc",
    )
    parser.add_argument(
        "--filtered-output",
        default=None,
        help="Optional output matrix after explicit sample exclusions.",
    )
    args = parser.parse_args()

    expr = load_feature_matrix(args.expression, args.index_col)

    coords, qc_expr = pca_samples(
        expr,
        args.top_variable_features,
    )

    sample_matrix = qc_expr.T.to_numpy(dtype=float)
    distances = pdist(sample_matrix, metric="euclidean")
    linkage_matrix = linkage(distances, method="average")

    linkage_table = pd.DataFrame(
        linkage_matrix,
        columns=["cluster_a", "cluster_b", "distance", "cluster_size"],
    )

    exclusions = []
    if args.exclude_samples_file:
        table = read_table(args.exclude_samples_file)
        exclusions = (
            table.iloc[:, 0]
            .dropna()
            .astype(str)
            .str.strip()
            .tolist()
        )
        exclusions = [x for x in exclusions if x]

        unknown = sorted(set(exclusions) - set(expr.columns.astype(str)))
        if unknown:
            raise ValueError(
                "Exclusion list contains samples absent from the matrix: "
                f"{unknown[:10]}"
            )

        expr = expr.drop(columns=exclusions)

    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    write_table(coords, output_dir / "sample_pca_coordinates.csv")
    write_table(linkage_table, output_dir / "hierarchical_clustering_linkage.csv")
    write_table(
        pd.DataFrame({
            "excluded_sample": exclusions,
        }),
        output_dir / "explicit_sample_exclusions.csv",
    )

    if args.filtered_output:
        write_expression(
            expr,
            args.filtered_output,
            args.feature_name,
        )

    LOGGER.info(
        "QC complete: samples=%d exclusions=%d output_dir=%s",
        qc_expr.shape[1],
        len(exclusions),
        output_dir,
    )


if __name__ == "__main__":
    main()
