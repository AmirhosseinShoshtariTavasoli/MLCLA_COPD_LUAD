"""
Generate Figure 8: external validation of the frozen 150 genuine
three-layer shared genes.

Panels:
A. matched and FDR-supported counts in each cohort
B. cross-disease and all-four support
C. directional concordance within LUAD and COPD
D. signed log2FC for the 13 genes FDR-supported in all four datasets
"""

from __future__ import annotations

from pathlib import Path
import sys
sys.path.append(str(Path(__file__).resolve().parents[1]))

import argparse
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from _figure_utils import load_table, panel_label, save_figure


DATASETS = ["GSE32863", "GSE19804", "GSE57148", "GSE76925"]


def main():
    parser = argparse.ArgumentParser(description="Generate Figure 8 external validation.")
    parser.add_argument("--dataset-summary", required=True)
    parser.add_argument("--cross-summary", required=True)
    parser.add_argument("--directional", required=True)
    parser.add_argument("--cross-gene-support", required=True)
    parser.add_argument(
        "--output",
        default="results/figures/Figure8_external_validation.png",
    )
    args = parser.parse_args()

    ds = load_table(args.dataset_summary).copy()
    cross = load_table(args.cross_summary).copy()
    directional = load_table(args.directional).copy()
    genes = load_table(args.cross_gene_support).copy()

    fig, axes = plt.subplots(2, 2, figsize=(13, 9.5))

    # A
    ds = ds.set_index("dataset").reindex(DATASETS).reset_index()
    x = np.arange(len(ds))
    width = 0.38
    axes[0, 0].bar(x - width/2, ds["matched"], width, label="Matched")
    axes[0, 0].bar(x + width/2, ds["FDR_supported"], width, label="FDR-supported")
    axes[0, 0].set_xticks(x)
    axes[0, 0].set_xticklabels(DATASETS, rotation=20)
    axes[0, 0].set_ylabel("Genes")
    axes[0, 0].set_title("External cohort support", fontsize=10)
    axes[0, 0].legend(fontsize=8)

    # B
    row = cross.iloc[0]
    labels = ["Cross-disease\nFDR support", "FDR-supported\nin all four"]
    values = [
        int(row["cross_disease_FDR_supported"]),
        int(row["FDR_supported_in_all_four"]),
    ]
    axes[0, 1].bar(labels, values)
    axes[0, 1].set_ylabel("Genes")
    axes[0, 1].set_title("Repeated support across cohorts", fontsize=10)
    for i, value in enumerate(values):
        axes[0, 1].text(i, value, str(value), ha="center", va="bottom")

    # C
    directional = directional.set_index("disease").reindex(["LUAD", "COPD"]).reset_index()
    axes[1, 0].bar(
        directional["disease"],
        directional["concordance_percent"],
    )
    axes[1, 0].axhline(50, linestyle="--", linewidth=1)
    axes[1, 0].set_ylim(0, 100)
    axes[1, 0].set_ylabel("Directional concordance (%)")
    axes[1, 0].set_title("Within-disease directional concordance", fontsize=10)
    for i, row in directional.iterrows():
        axes[1, 0].text(
            i,
            float(row["concordance_percent"]),
            f"{int(row['concordant_genes'])}/{int(row['genes_compared'])}",
            ha="center",
            va="bottom",
            fontsize=8,
        )

    # D
    all_four = genes.loc[genes["FDR_in_all_4"].eq("Yes")].copy()
    if all_four.empty:
        raise ValueError("No all-four FDR-supported genes found.")

    effect_cols = [f"{d}_log2FC" for d in DATASETS]
    missing = [c for c in effect_cols if c not in all_four.columns]
    if missing:
        raise ValueError(f"Cross-gene support table lacks effect columns {missing}")

    matrix = all_four.set_index("gene")[effect_cols]
    image = axes[1, 1].imshow(matrix.to_numpy(dtype=float), aspect="auto")
    axes[1, 1].set_yticks(range(len(matrix.index)))
    axes[1, 1].set_yticklabels(matrix.index, fontsize=7)
    axes[1, 1].set_xticks(range(len(effect_cols)))
    axes[1, 1].set_xticklabels(DATASETS, rotation=25, fontsize=8)
    axes[1, 1].set_title(
        "Signed log2FC: genes supported in all four cohorts",
        fontsize=10,
    )
    plt.colorbar(image, ax=axes[1, 1], fraction=0.035, pad=0.02, label="log2FC")

    for label, ax in zip("ABCD", axes.flat):
        panel_label(ax, label)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    fig.suptitle(
        "External validation of the 150 genuine three-layer shared genes",
        fontsize=14,
        fontweight="bold",
    )
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    save_figure(fig, args.output)


if __name__ == "__main__":
    main()
