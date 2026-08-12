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
    parser = argparse.ArgumentParser(description="Run label-propagation structural baseline.")
    parser.add_argument("--supra-edges", required=True)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument(
        "--output",
        default="results/baseline_comparison/label_propagation_assignments.csv",
    )
    parser.add_argument(
        "--summary-output",
        default="results/baseline_comparison/label_propagation_run_summary.csv",
    )
    args = parser.parse_args()

    _, graph = load_unweighted_supra_graph(args.supra_edges)

    start = time.perf_counter()
    communities = list(
        nx.algorithms.community.asyn_lpa_communities(
            graph,
            weight="weight",
            seed=args.seed,
        )
    )
    runtime = time.perf_counter() - start

    assignments = canonicalize_communities(
        communities,
        "LabelPropagation",
    )
    write_run_outputs(
        assignments,
        args.output,
        args.summary_output,
        "LabelPropagation",
        runtime,
        graph,
        {
            "implementation": "networkx asyn_lpa_communities",
            "seed": args.seed,
            "weighting": "unit",
        },
    )


if __name__ == "__main__":
    main()
