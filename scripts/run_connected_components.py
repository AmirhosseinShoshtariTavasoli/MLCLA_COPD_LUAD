from __future__ import annotations

from pathlib import Path
import sys
sys.path.append(str(Path(__file__).resolve().parents[1]))

import argparse
import time

import networkx as nx

from _baseline_utils import (
    canonicalize_communities,
    load_unweighted_supra_graph,
    write_run_outputs,
)


def main():
    parser = argparse.ArgumentParser(
        description="Run connected-components structural control."
    )
    parser.add_argument("--supra-edges", required=True)
    parser.add_argument(
        "--output",
        default="results/baseline_comparison/connected_components_assignments.csv",
    )
    parser.add_argument(
        "--summary-output",
        default="results/baseline_comparison/connected_components_run_summary.csv",
    )
    args = parser.parse_args()

    _, graph = load_unweighted_supra_graph(args.supra_edges)

    start = time.perf_counter()
    communities = list(nx.connected_components(graph))
    runtime = time.perf_counter() - start

    assignments = canonicalize_communities(
        communities,
        "ConnectedComponents",
    )
    write_run_outputs(
        assignments,
        args.output,
        args.summary_output,
        "ConnectedComponents",
        runtime,
        graph,
        {
            "implementation": "networkx connected_components",
            "role": "structural_control",
            "weighting": "not_applicable",
        },
    )


if __name__ == "__main__":
    main()
