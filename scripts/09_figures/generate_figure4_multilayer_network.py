"""
Generate Figure 4: schematic architecture of the harmonized three-layer
COPD-miRNA-LUAD supra-network.

The displayed graph is a degree-prioritized visualization subset of the final
supra-network. It is not presented as the complete topology or as a retained
MLCLA community map.
"""

from __future__ import annotations

from pathlib import Path
import sys
sys.path.append(str(Path(__file__).resolve().parents[1]))

import argparse
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import networkx as nx
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401

from _figure_utils import load_table, save_figure


LAYER_Z = {
    "COPD_gene": 0.0,
    "miRNA_cross": 1.0,
    "LUAD_gene": 2.0,
}


def prefix(node):
    text = str(node)
    if "::" not in text:
        raise ValueError(f"Expected Layer::Identifier node, got {text!r}")
    return text.split("::", 1)[0]


def base(node):
    return str(node).split("::", 1)[1]


def main():
    parser = argparse.ArgumentParser(
        description="Generate Figure 4 three-layer supra-network schematic."
    )
    parser.add_argument("--supra-edges", required=True)
    parser.add_argument("--shared-genes", required=True)
    parser.add_argument("--max-nodes-per-layer", type=int, default=120)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument(
        "--output",
        default="results/figures/Figure4_harmonized_supra_network.png",
    )
    args = parser.parse_args()

    edges = load_table(args.supra_edges)
    if not {"source", "target"}.issubset(edges.columns):
        raise ValueError("Supra edge table requires source and target columns.")

    g = nx.Graph()
    for _, row in edges.iterrows():
        g.add_edge(str(row["source"]), str(row["target"]))

    shared_table = load_table(args.shared_genes)
    gene_col = "gene" if "gene" in shared_table.columns else shared_table.columns[0]
    shared = set(shared_table[gene_col].dropna().astype(str))

    selected = set()
    degree = dict(g.degree())
    for layer in LAYER_Z:
        nodes = [n for n in g.nodes if prefix(n) == layer]
        nodes = sorted(nodes, key=lambda n: (-degree[n], n))
        selected.update(nodes[: args.max_nodes_per_layer])
        selected.update(n for n in nodes if base(n) in shared)

    sub = g.subgraph(selected).copy()

    rng = np.random.default_rng(args.seed)
    positions = {}
    for layer, z in LAYER_Z.items():
        nodes = [n for n in sub.nodes if prefix(n) == layer]
        if not nodes:
            continue
        layer_graph = sub.subgraph(nodes)
        xy = nx.spring_layout(layer_graph, seed=args.seed, dim=2)
        for node in nodes:
            p = xy.get(node, rng.normal(size=2))
            positions[node] = (float(p[0]), float(p[1]), z)

    fig = plt.figure(figsize=(12, 9))
    ax = fig.add_subplot(111, projection="3d")

    # Plane outlines.
    for layer, z in LAYER_Z.items():
        ax.plot(
            [-1.2, 1.2, 1.2, -1.2, -1.2],
            [-1.2, -1.2, 1.2, 1.2, -1.2],
            [z] * 5,
            linewidth=0.8,
            alpha=0.35,
        )

    # Edges: intralayer faint, interlayer more visible.
    for u, v in sub.edges():
        if u not in positions or v not in positions:
            continue
        x1, y1, z1 = positions[u]
        x2, y2, z2 = positions[v]
        alpha = 0.08 if z1 == z2 else 0.35
        lw = 0.35 if z1 == z2 else 0.8
        ax.plot([x1, x2], [y1, y2], [z1, z2], alpha=alpha, linewidth=lw)

    for layer, z in LAYER_Z.items():
        nodes = [n for n in sub.nodes if prefix(n) == layer and n in positions]
        if not nodes:
            continue
        xs = [positions[n][0] for n in nodes]
        ys = [positions[n][1] for n in nodes]
        zs = [positions[n][2] for n in nodes]
        sizes = [12 + 5 * np.sqrt(max(degree[n], 1)) for n in nodes]
        ax.scatter(xs, ys, zs, s=sizes, alpha=0.72, label=layer.replace("_", " "))

        shared_nodes = [n for n in nodes if base(n) in shared]
        if shared_nodes:
            ax.scatter(
                [positions[n][0] for n in shared_nodes],
                [positions[n][1] for n in shared_nodes],
                [positions[n][2] for n in shared_nodes],
                s=[22 + 5 * np.sqrt(max(degree[n], 1)) for n in shared_nodes],
                facecolors="none",
                linewidths=0.8,
            )

    ax.set_zticks(list(LAYER_Z.values()))
    ax.set_zticklabels([
        "COPD gene co-expression",
        "miRNA-associated cross-regulatory",
        "LUAD gene co-expression",
    ])
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_title(
        "Harmonized COPD–miRNA–LUAD supra-network architecture",
        loc="left",
        fontweight="bold",
    )
    ax.legend(loc="upper left", bbox_to_anchor=(0.01, 0.95))
    ax.view_init(elev=22, azim=-58)

    save_figure(fig, args.output)


if __name__ == "__main__":
    main()
