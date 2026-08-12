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
    parser = argparse.ArgumentParser(description="Run Louvain structural baseline.")
    parser.add_argument("--supra-edges", required=True)
    parser.add_argument("--resolution", type=float, default=1.0)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument(
        "--output",
        default="results/baseline_comparison/louvain_assignments.csv",
    )
    parser.add_argument(
        "--summary-output",
        default="results/baseline_comparison/louvain_run_summary.csv",
    )
    args = parser.parse_args()

    try:
        import community as community_louvain
    except ImportError as exc:
        raise ImportError(
            "Louvain requires the 'python-louvain' package."
        ) from exc

    _, graph = load_unweighted_supra_graph(args.supra_edges)

    start = time.perf_counter()
    partition = community_louvain.best_partition(
        graph,
        weight="weight",
        resolution=args.resolution,
        random_state=args.seed,
    )
    runtime = time.perf_counter() - start

    groups = defaultdict(set)
    for node, community in partition.items():
        groups[community].add(node)

    assignments = canonicalize_communities(groups.values(), "Louvain")
    write_run_outputs(
        assignments,
        args.output,
        args.summary_output,
        "Louvain",
        runtime,
        graph,
        {
            "implementation": "python-louvain best_partition",
            "resolution": args.resolution,
            "seed": args.seed,
            "weighting": "unit",
        },
    )


if __name__ == "__main__":
    main()
