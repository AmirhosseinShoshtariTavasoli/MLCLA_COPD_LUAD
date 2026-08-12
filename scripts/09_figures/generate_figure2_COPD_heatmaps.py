"""
Generate Figure 2: COPD transcriptomic preprocessing and
disease-specific network overview.

Panels:
A. selected differentially expressed miRNAs
B. selected differentially expressed genes
C. selected miRNA-mRNA association matrix
D. selected gene co-expression matrix
"""

from __future__ import annotations

from pathlib import Path
import sys
sys.path.append(str(Path(__file__).resolve().parents[1]))

import argparse
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from _figure_utils import (
    load_table,
    panel_label,
    read_expression,
    read_metadata,
    save_figure,
    zscore_rows,
)


def selected_features(de_path, n):
    de = load_table(de_path)
    if "feature" not in de.columns:
        raise ValueError(f"DE table {de_path} requires a 'feature' column.")
    if "FDR" in de.columns:
        de = de.sort_values(["FDR", "p_value"] if "p_value" in de.columns else ["FDR"])
    return de["feature"].astype(str).head(n).tolist()


def expression_panel(ax, expr_path, de_path, meta_path, sample_col, group_col, n, title):
    expr = read_expression(expr_path)
    features = [g for g in selected_features(de_path, n) if g in expr.index]
    if not features:
        raise ValueError(f"No selected DE features were found in {expr_path}")

    meta = read_metadata(meta_path, sample_col, group_col)
    group_map = meta.set_index(sample_col)[group_col].to_dict()
    samples = [s for s in expr.columns if s in group_map]
    if not samples:
        raise ValueError("No expression columns match metadata samples.")

    samples = sorted(samples, key=lambda s: (group_map[s], s))
    matrix = zscore_rows(expr.loc[features, samples])

    image = ax.imshow(matrix.to_numpy(), aspect="auto")
    ax.set_title(title, fontsize=10)
    ax.set_yticks(range(len(features)))
    ax.set_yticklabels(features, fontsize=6)
    ax.set_xticks(range(len(samples)))
    ax.set_xticklabels([group_map[s] for s in samples], rotation=90, fontsize=5)
    plt.colorbar(image, ax=ax, fraction=0.035, pad=0.02, label="Row z-score")


def association_panel(ax, edge_path, n_nodes, title, bipartite=True):
    edges = load_table(edge_path)
    required = {"source", "target"}
    if not required.issubset(edges.columns):
        raise ValueError(f"{edge_path} requires source,target columns.")

    score_col = "spearman_r" if "spearman_r" in edges.columns else None
    work = edges.copy()
    if score_col:
        work["_strength"] = pd.to_numeric(work[score_col], errors="coerce").abs()
        work = work.sort_values("_strength", ascending=False)

    # Degree-based feature selection to keep the heatmap interpretable.
    counts = pd.concat([work["source"], work["target"]]).astype(str).value_counts()
    selected = set(counts.head(n_nodes).index)
    sub = work[
        work["source"].astype(str).isin(selected)
        & work["target"].astype(str).isin(selected)
    ].copy()

    if sub.empty:
        # For bipartite input, select source and target sets independently.
        src = work["source"].astype(str).value_counts().head(max(2, n_nodes // 2)).index
        tgt = work["target"].astype(str).value_counts().head(max(2, n_nodes // 2)).index
        sub = work[
            work["source"].astype(str).isin(src)
            & work["target"].astype(str).isin(tgt)
        ].copy()

    if sub.empty:
        raise ValueError(f"No edges available for {title}")

    sources = sorted(sub["source"].astype(str).unique())
    targets = sorted(sub["target"].astype(str).unique())

    matrix = pd.DataFrame(0.0, index=sources, columns=targets)
    for _, row in sub.iterrows():
        u, v = str(row["source"]), str(row["target"])
        value = float(row[score_col]) if score_col and pd.notna(row[score_col]) else 1.0
        if u in matrix.index and v in matrix.columns:
            matrix.loc[u, v] = value

    image = ax.imshow(matrix.to_numpy(), aspect="auto")
    ax.set_title(title, fontsize=10)
    ax.set_yticks(range(len(matrix.index)))
    ax.set_yticklabels(matrix.index, fontsize=5)
    ax.set_xticks(range(len(matrix.columns)))
    ax.set_xticklabels(matrix.columns, rotation=90, fontsize=5)
    plt.colorbar(image, ax=ax, fraction=0.035, pad=0.02)


def main():
    parser = argparse.ArgumentParser(description="Generate Figure 2 COPD heatmaps.")
    parser.add_argument("--mirna-expression", required=True)
    parser.add_argument("--mrna-expression", required=True)
    parser.add_argument("--mirna-de", required=True)
    parser.add_argument("--mrna-de", required=True)
    parser.add_argument("--metadata", required=True)
    parser.add_argument("--mirna-mrna-edges", required=True)
    parser.add_argument("--gene-edges", required=True)
    parser.add_argument("--sample-col", default="sample")
    parser.add_argument("--group-col", default="group")
    parser.add_argument("--top-de", type=int, default=25)
    parser.add_argument("--network-nodes", type=int, default=30)
    parser.add_argument(
        "--output",
        default="results/figures/Figure2_COPD_overview.png",
    )
    args = parser.parse_args()

    fig, axes = plt.subplots(2, 2, figsize=(14, 11))

    expression_panel(
        axes[0, 0], args.mirna_expression, args.mirna_de,
        args.metadata, args.sample_col, args.group_col,
        args.top_de, "COPD differentially expressed miRNAs",
    )
    expression_panel(
        axes[0, 1], args.mrna_expression, args.mrna_de,
        args.metadata, args.sample_col, args.group_col,
        args.top_de, "COPD differentially expressed genes",
    )
    association_panel(
        axes[1, 0], args.mirna_mrna_edges,
        args.network_nodes, "COPD miRNA–mRNA associations",
    )
    association_panel(
        axes[1, 1], args.gene_edges,
        args.network_nodes, "COPD gene co-expression",
        bipartite=False,
    )

    for label, ax in zip("ABCD", axes.flat):
        panel_label(ax, label)

    fig.suptitle(
        "COPD transcriptomic preprocessing and disease-specific network overview",
        fontsize=14,
        fontweight="bold",
    )
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    save_figure(fig, args.output)


if __name__ == "__main__":
    main()
