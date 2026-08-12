"""
Generate Figure 1: MLCLA-Net workflow for COPD-LUAD multilayer integration.

This is a reproducible schematic rather than a data-derived statistical plot.
"""

from __future__ import annotations

from pathlib import Path
import sys
sys.path.append(str(Path(__file__).resolve().parents[1]))

import argparse
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

from _figure_utils import save_figure


def box(ax, x, y, w, h, text, fontsize=9):
    patch = FancyBboxPatch(
        (x, y), w, h,
        boxstyle="round,pad=0.012",
        linewidth=1.2,
        fill=False,
    )
    ax.add_patch(patch)
    ax.text(
        x + w / 2, y + h / 2, text,
        ha="center", va="center",
        fontsize=fontsize,
        wrap=True,
    )
    return patch


def arrow(ax, x1, y1, x2, y2):
    ax.add_patch(FancyArrowPatch(
        (x1, y1), (x2, y2),
        arrowstyle="-|>",
        mutation_scale=12,
        linewidth=1.1,
    ))


def main():
    parser = argparse.ArgumentParser(
        description="Generate Figure 1 workflow schematic."
    )
    parser.add_argument(
        "--output",
        default="results/figures/Figure1_MLCLA_workflow.png",
    )
    args = parser.parse_args()

    fig, ax = plt.subplots(figsize=(13, 7.2))
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")

    box(ax, 0.03, 0.69, 0.18, 0.17,
        "COPD\nGSE38974\nmiRNA + mRNA")
    box(ax, 0.03, 0.40, 0.18, 0.17,
        "LUAD\nTCGA-LUAD\nmiRNA-seq + mRNA-seq")

    box(ax, 0.27, 0.69, 0.18, 0.17,
        "Preprocessing\nDifferential expression\nCOPD networks")
    box(ax, 0.27, 0.40, 0.18, 0.17,
        "Preprocessing\nDifferential expression\nLUAD networks")

    box(ax, 0.51, 0.54, 0.20, 0.18,
        "Identifier harmonization\nThree-layer supra-network\n9,546 node-layer objects\n187,672 edges")

    box(ax, 0.76, 0.54, 0.20, 0.18,
        "MLCLA-Net\nλ sensitivity\nCommunity detection")

    box(ax, 0.14, 0.11, 0.18, 0.15,
        "Structural benchmark\nLouvain / Leiden /\nLabel Propagation /\nGreedy / Components")
    box(ax, 0.41, 0.11, 0.18, 0.15,
        "150 genuine\nthree-layer genes")
    box(ax, 0.68, 0.11, 0.14, 0.15,
        "Functional\nenrichment")
    box(ax, 0.84, 0.11, 0.13, 0.15,
        "External\nvalidation\n4 GEO cohorts")

    arrow(ax, 0.21, 0.775, 0.27, 0.775)
    arrow(ax, 0.21, 0.485, 0.27, 0.485)
    arrow(ax, 0.45, 0.775, 0.51, 0.65)
    arrow(ax, 0.45, 0.485, 0.51, 0.61)
    arrow(ax, 0.71, 0.63, 0.76, 0.63)

    arrow(ax, 0.86, 0.54, 0.50, 0.26)
    arrow(ax, 0.83, 0.54, 0.23, 0.26)
    arrow(ax, 0.59, 0.18, 0.68, 0.18)
    arrow(ax, 0.59, 0.18, 0.84, 0.18)

    ax.set_title(
        "MLCLA-Net workflow for COPD–LUAD multilayer transcriptomic integration",
        loc="left",
        fontweight="bold",
        fontsize=14,
        pad=12,
    )

    save_figure(fig, args.output)


if __name__ == "__main__":
    main()
