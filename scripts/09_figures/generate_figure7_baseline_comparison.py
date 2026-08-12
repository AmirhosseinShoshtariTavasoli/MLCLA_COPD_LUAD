"""
Generate Figure 7: structural benchmark comparison.

Panels:
A. average intralayer modularity
B. whole-supra-network modularity
C. strict alignment of the frozen 150 genuine three-layer genes
D. qualifying-community count
"""

from __future__ import annotations

from pathlib import Path
import sys
sys.path.append(str(Path(__file__).resolve().parents[1]))

import argparse
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from _figure_utils import load_table, panel_label, save_figure


METHOD_ORDER = [
    "MLCLA",
    "Louvain",
    "Leiden",
    "LabelPropagation",
    "GreedyModularity",
    "ConnectedComponents",
]


def bar_panel(ax, df, value_col, title, ylabel):
    ax.bar(df["method"], df[value_col].astype(float))
    ax.set_title(title, fontsize=10)
    ax.set_ylabel(ylabel)
    ax.tick_params(axis="x", rotation=35, labelsize=7)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    for i, value in enumerate(df[value_col].astype(float)):
        label = f"{value:.3f}" if abs(value) < 2 else f"{value:.0f}"
        ax.text(i, value, label, ha="center", va="bottom", fontsize=7)


def main():
    parser = argparse.ArgumentParser(description="Generate Figure 7 benchmark comparison.")
    parser.add_argument("--input", required=True)
    parser.add_argument(
        "--output",
        default="results/figures/Figure7_structural_benchmark.png",
    )
    args = parser.parse_args()

    df = load_table(args.input).copy()
    required = {
        "method",
        "average_intralayer_modularity",
        "supra_modularity",
        "strict_alignment_fraction",
        "qualifying_communities",
    }
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"Benchmark summary lacks columns {sorted(missing)}.")

    df["method"] = pd.Categorical(
        df["method"],
        categories=METHOD_ORDER,
        ordered=True,
    )
    df = df.sort_values("method").dropna(subset=["method"]).reset_index(drop=True)

    fig, axes = plt.subplots(2, 2, figsize=(13, 9.5))

    bar_panel(
        axes[0, 0], df,
        "average_intralayer_modularity",
        "Average intralayer modularity",
        "Modularity",
    )
    bar_panel(
        axes[0, 1], df,
        "supra_modularity",
        "Whole-supra-network modularity",
        "Modularity",
    )
    bar_panel(
        axes[1, 0], df,
        "strict_alignment_fraction",
        "Strict three-layer alignment",
        "Fraction of 150 shared genes",
    )
    bar_panel(
        axes[1, 1], df,
        "qualifying_communities",
        "Qualifying communities",
        "Count",
    )

    for label, ax in zip("ABCD", axes.flat):
        panel_label(ax, label)

    fig.suptitle(
        "Structural benchmark comparison on the harmonized supra-network",
        fontsize=14,
        fontweight="bold",
    )
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    save_figure(fig, args.output)


if __name__ == "__main__":
    main()
