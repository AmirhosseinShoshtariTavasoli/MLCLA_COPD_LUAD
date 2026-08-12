from __future__ import annotations

from pathlib import Path
import sys
sys.path.append(str(Path(__file__).resolve().parents[1]))

import argparse
import time

from _baseline_utils import (
    canonicalize_communities,
    load_unweighted_supra_graph,
    write_run_outputs,
)


def main():
    parser = argparse.ArgumentParser(description="Run igraph fast-greedy structural baseline.")
    parser.add_argument("--supra-edges", required=True)
    parser.add_argument(
        "--output",
        default="results/baseline_comparison/greedy_modularity_assignments.csv",
    )
    parser.add_argument(
        "--summary-output",
        default="results/baseline_comparison/greedy_modularity_run_summary.csv",
    )
    args = parser.parse_args()

    try:
        import igraph as ig
    except ImportError as exc:
        raise ImportError(
            "Greedy modularity requires the 'igraph' package."
        ) from exc

    _, nx_graph = load_unweighted_supra_graph(args.supra_edges)

    nodes = sorted(nx_graph.nodes())
    index = {node: i for i, node in enumerate(nodes)}
    ig_edges = [(index[u], index[v]) for u, v in nx_graph.edges()]

    graph = ig.Graph(n=len(nodes), edges=ig_edges, directed=False)
    graph.es["weight"] = [1.0] * graph.ecount()

    start = time.perf_counter()
    dendrogram = graph.community_fastgreedy(weights="weight")
    clustering = dendrogram.as_clustering()
    runtime = time.perf_counter() - start

    communities = [
        {nodes[index] for index in cluster}
        for cluster in clustering
    ]

    assignments = canonicalize_communities(
        communities,
        "GreedyModularity",
    )
    write_run_outputs(
        assignments,
        args.output,
        args.summary_output,
        "GreedyModularity",
        runtime,
        nx_graph,
        {
            "implementation": "igraph community_fastgreedy",
            "weighting": "unit",
        },
    )


if __name__ == "__main__":
    main()
