from __future__ import annotations

from pathlib import Path
import sys
sys.path.append(str(Path(__file__).resolve().parents[1]))

import argparse
from collections import defaultdict
import time

from _baseline_utils import (
    canonicalize_communities,
    load_unweighted_supra_graph,
    write_run_outputs,
)


def main():
    parser = argparse.ArgumentParser(description="Run Leiden structural baseline.")
    parser.add_argument("--supra-edges", required=True)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument(
        "--output",
        default="results/baseline_comparison/leiden_assignments.csv",
    )
    parser.add_argument(
        "--summary-output",
        default="results/baseline_comparison/leiden_run_summary.csv",
    )
    args = parser.parse_args()

    try:
        import igraph as ig
        import leidenalg
    except ImportError as exc:
        raise ImportError(
            "Leiden requires both 'igraph' and 'leidenalg'."
        ) from exc

    _, nx_graph = load_unweighted_supra_graph(args.supra_edges)

    nodes = sorted(nx_graph.nodes())
    index = {node: i for i, node in enumerate(nodes)}
    ig_edges = [(index[u], index[v]) for u, v in nx_graph.edges()]

    graph = ig.Graph(n=len(nodes), edges=ig_edges, directed=False)
    graph.es["weight"] = [1.0] * graph.ecount()

    start = time.perf_counter()
    partition = leidenalg.find_partition(
        graph,
        leidenalg.ModularityVertexPartition,
        weights="weight",
        seed=args.seed,
    )
    runtime = time.perf_counter() - start

    groups = defaultdict(set)
    for node, membership in zip(nodes, partition.membership):
        groups[membership].add(node)

    assignments = canonicalize_communities(groups.values(), "Leiden")
    write_run_outputs(
        assignments,
        args.output,
        args.summary_output,
        "Leiden",
        runtime,
        nx_graph,
        {
            "implementation": "leidenalg ModularityVertexPartition",
            "partition": "ModularityVertexPartition",
            "seed": args.seed,
            "weighting": "unit",
        },
    )


if __name__ == "__main__":
    main()
