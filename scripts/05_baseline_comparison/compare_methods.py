"""
Compute the final structural benchmark across MLCLA-Net and baseline methods.

The benchmark is deliberately structural. It does not include enrichment,
survival, candidate-yield, or composite biological scores.
"""

from __future__ import annotations

from pathlib import Path
import sys
sys.path.append(str(Path(__file__).resolve().parents[1]))

import argparse
import hashlib
import math
from collections import defaultdict

import networkx as nx
import numpy as np
import pandas as pd

from _baseline_utils import (
    EXPECTED_PREFIXES,
    base_identifier,
    load_unweighted_supra_graph,
    node_prefix,
)
from _utils import LOGGER, read_table, write_table


FINAL_EXPECTED = {
    "MLCLA": {
        "communities": 518, "largest": 1631, "three_layer": 1,
        "qualifying": 0, "unique_qualifying": 0, "strict_aligned": 1,
        "supra_modularity": 0.5637, "copd_modularity": 0.4093,
        "cross_modularity": 0.4737, "luad_modularity": 0.6968,
        "average_intralayer_modularity": 0.5266,
    },
    "Louvain": {
        "communities": 177, "largest": 2021, "three_layer": 14,
        "qualifying": 0, "unique_qualifying": 0, "strict_aligned": 17,
        "supra_modularity": 0.6339, "copd_modularity": 0.4783,
        "cross_modularity": 0.2281, "luad_modularity": 0.7092,
        "average_intralayer_modularity": 0.4719,
    },
    "Leiden": {
        "communities": 165, "largest": 1543, "three_layer": 14,
        "qualifying": 1, "unique_qualifying": 5, "strict_aligned": 24,
        "supra_modularity": 0.6339, "copd_modularity": 0.4909,
        "cross_modularity": 0.2393, "luad_modularity": 0.7092,
        "average_intralayer_modularity": 0.4798,
    },
    "LabelPropagation": {
        "communities": 443, "largest": 4713, "three_layer": 8,
        "qualifying": 0, "unique_qualifying": 0, "strict_aligned": 5,
        "supra_modularity": 0.4647, "copd_modularity": 0.1146,
        "cross_modularity": 0.3580, "luad_modularity": 0.7036,
        "average_intralayer_modularity": 0.3921,
    },
    "GreedyModularity": {
        "communities": 217, "largest": 2484, "three_layer": 8,
        "qualifying": 2, "unique_qualifying": 12, "strict_aligned": 27,
        "supra_modularity": 0.5566, "copd_modularity": 0.3133,
        "cross_modularity": 0.2076, "luad_modularity": 0.5339,
        "average_intralayer_modularity": 0.3516,
    },
    "ConnectedComponents": {
        "communities": 144, "largest": 9115, "three_layer": 1,
        "qualifying": 1, "unique_qualifying": 150, "strict_aligned": 150,
        "supra_modularity": 0.0047, "copd_modularity": 0.0003,
        "cross_modularity": 0.0800, "luad_modularity": 0.0114,
        "average_intralayer_modularity": 0.0306,
    },
}


def parse_mapping(values, label):
    result = {}
    for value in values or []:
        if "=" not in value:
            raise ValueError(f"{label} must use METHOD=PATH syntax: {value!r}")
        method, path = value.split("=", 1)
        method = method.strip()
        path = path.strip()
        if not method or not path:
            raise ValueError(f"Invalid {label}: {value!r}")
        if method in result:
            raise ValueError(f"Duplicate {label} method: {method}")
        result[method] = path
    return result


def sha256_file(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def load_frozen_shared_genes(path):
    table = read_table(path)
    if table.empty:
        raise ValueError("Frozen shared-gene table is empty.")
    if "gene" in table.columns:
        col = "gene"
    elif "base_identifier" in table.columns:
        col = "base_identifier"
    else:
        col = table.columns[0]
    genes = {
        str(value).strip()
        for value in table[col].dropna()
        if str(value).strip()
    }
    if not genes:
        raise ValueError("No frozen shared genes could be loaded.")
    return genes


def validate_assignments(assignments, graph, method):
    required = {"node", "community"}
    missing = required - set(assignments.columns)
    if missing:
        raise ValueError(f"{method}: missing assignment columns {sorted(missing)}")

    x = assignments[["node", "community"]].copy()
    x["node"] = x["node"].astype(str)
    x["community"] = x["community"].astype(str)

    if x["node"].duplicated().any():
        raise ValueError(f"{method}: duplicate node assignments found.")

    graph_nodes = set(graph.nodes())
    assignment_nodes = set(x["node"])

    missing_nodes = graph_nodes - assignment_nodes
    extra_nodes = assignment_nodes - graph_nodes
    if missing_nodes or extra_nodes:
        raise ValueError(
            f"{method}: assignments do not exactly cover the benchmark graph "
            f"(missing={len(missing_nodes)}, extra={len(extra_nodes)})."
        )

    x["layer"] = x["node"].map(node_prefix)
    x["base_identifier"] = x["node"].map(base_identifier)
    return x


def communities_as_sets(assignments):
    return [
        set(sub["node"])
        for _, sub in assignments.groupby("community", sort=False)
    ]


def layer_graph(graph, prefix):
    g = nx.Graph()
    layer_nodes = [node for node in graph.nodes() if node_prefix(node) == prefix]
    g.add_nodes_from(layer_nodes)
    for u, v in graph.edges():
        if node_prefix(u) == prefix and node_prefix(v) == prefix:
            g.add_edge(u, v, weight=1.0)
    return g


def modularity_for_assignments(graph, assignments):
    communities = communities_as_sets(assignments)
    return float(
        nx.algorithms.community.quality.modularity(
            graph,
            communities,
            weight="weight",
        )
    )


def per_layer_modularity(graph, assignments):
    scores = {}
    for prefix in EXPECTED_PREFIXES:
        g = layer_graph(graph, prefix)
        layer_nodes = set(g.nodes())
        communities = []
        for _, sub in assignments.groupby("community", sort=False):
            nodes = set(sub["node"]) & layer_nodes
            if nodes:
                communities.append(nodes)

        if g.number_of_edges() == 0:
            scores[prefix] = 0.0
        else:
            scores[prefix] = float(
                nx.algorithms.community.quality.modularity(
                    g,
                    communities,
                    weight="weight",
                )
            )
    return scores


def strict_alignment_detail(assignments, frozen_genes, method):
    rows = []
    for gene in sorted(frozen_genes):
        sub = assignments.loc[assignments["base_identifier"] == gene]

        layer_communities = {}
        complete = True
        for prefix in EXPECTED_PREFIXES:
            communities = sorted(
                sub.loc[sub["layer"] == prefix, "community"].unique()
            )
            layer_communities[prefix] = communities
            if len(communities) != 1:
                complete = False

        all_labels = {
            label
            for labels in layer_communities.values()
            for label in labels
        }
        aligned = complete and len(all_labels) == 1

        rows.append({
            "method": method,
            "gene": gene,
            "COPD_gene_community": ";".join(layer_communities["COPD_gene"]),
            "cross_regulatory_community": ";".join(layer_communities["miRNA_cross"]),
            "LUAD_gene_community": ";".join(layer_communities["LUAD_gene"]),
            "strict_aligned": aligned,
        })
    return pd.DataFrame(rows)


def community_detail(assignments, frozen_genes, method, min_shared=5):
    rows = []
    frozen = set(frozen_genes)

    for community, sub in assignments.groupby("community", sort=False):
        layers = sorted(set(sub["layer"]))
        shared = sorted(set(sub["base_identifier"]) & frozen)
        qualifies = (
            set(EXPECTED_PREFIXES).issubset(layers)
            and len(shared) >= min_shared
        )

        rows.append({
            "method": method,
            "community": community,
            "community_size": len(sub),
            "layer_count": len(layers),
            "layers": ";".join(layers),
            "genuine_shared_genes_n": len(shared),
            "genuine_shared_genes": ";".join(shared),
            "qualifies": qualifies,
        })

    return pd.DataFrame(rows)


def load_runtime(path):
    table = read_table(path)
    if table.empty or "runtime_seconds" not in table.columns:
        raise ValueError(f"Runtime summary {path} lacks runtime_seconds.")
    return float(table.iloc[0]["runtime_seconds"])


def summarize_method(
    graph,
    assignments,
    frozen_genes,
    method,
    runtime_seconds=None,
    min_shared=5,
):
    details = community_detail(
        assignments,
        frozen_genes,
        method,
        min_shared=min_shared,
    )
    alignment = strict_alignment_detail(
        assignments,
        frozen_genes,
        method,
    )

    qualifying = details.loc[details["qualifies"]].copy()
    qualifying_gene_union = set()
    for value in qualifying["genuine_shared_genes"]:
        if value:
            qualifying_gene_union.update(value.split(";"))

    layer_scores = per_layer_modularity(graph, assignments)
    avg_intralayer = float(np.mean(list(layer_scores.values())))

    sizes = details["community_size"]
    summary = {
        "method": method,
        "communities": int(len(details)),
        "largest_community_size": int(sizes.max()),
        "three_layer_communities": int((details["layer_count"] == 3).sum()),
        "qualifying_communities": int(details["qualifies"].sum()),
        "unique_qualifying_shared_genes": int(len(qualifying_gene_union)),
        "strict_aligned_genes_n": int(alignment["strict_aligned"].sum()),
        "strict_aligned_genes": (
            f"{int(alignment['strict_aligned'].sum())}/{len(frozen_genes)}"
        ),
        "strict_alignment_fraction": float(
            alignment["strict_aligned"].sum() / len(frozen_genes)
        ),
        "supra_modularity": modularity_for_assignments(graph, assignments),
        "COPD_modularity": layer_scores["COPD_gene"],
        "cross_regulatory_modularity": layer_scores["miRNA_cross"],
        "LUAD_modularity": layer_scores["LUAD_gene"],
        "average_intralayer_modularity": avg_intralayer,
        "runtime_seconds": runtime_seconds,
    }
    return summary, details, alignment, qualifying


def validate_final(summary_table):
    errors = []

    for _, row in summary_table.iterrows():
        method = row["method"]
        if method not in FINAL_EXPECTED:
            continue

        expected = FINAL_EXPECTED[method]
        exact_checks = {
            "communities": int(row["communities"]),
            "largest": int(row["largest_community_size"]),
            "three_layer": int(row["three_layer_communities"]),
            "qualifying": int(row["qualifying_communities"]),
            "unique_qualifying": int(row["unique_qualifying_shared_genes"]),
            "strict_aligned": int(row["strict_aligned_genes_n"]),
        }

        for key, observed in exact_checks.items():
            if observed != expected[key]:
                errors.append(
                    f"{method} {key}: observed={observed}, expected={expected[key]}"
                )

        float_checks = {
            "supra_modularity": float(row["supra_modularity"]),
            "copd_modularity": float(row["COPD_modularity"]),
            "cross_modularity": float(row["cross_regulatory_modularity"]),
            "luad_modularity": float(row["LUAD_modularity"]),
            "average_intralayer_modularity":
                float(row["average_intralayer_modularity"]),
        }

        for key, observed in float_checks.items():
            if not math.isclose(
                observed,
                expected[key],
                rel_tol=0.0,
                abs_tol=5e-4,
            ):
                errors.append(
                    f"{method} {key}: observed={observed:.6f}, "
                    f"expected={expected[key]:.4f}"
                )

    if errors:
        raise ValueError(
            "Final structural benchmark validation failed:\n  "
            + "\n  ".join(errors)
        )


def main():
    parser = argparse.ArgumentParser(
        description="Compare MLCLA-Net and structural baseline partitions."
    )
    parser.add_argument("--supra-edges", required=True)
    parser.add_argument("--shared-genes", required=True)
    parser.add_argument(
        "--assignment",
        action="append",
        required=True,
        help="Repeat as METHOD=assignment.csv",
    )
    parser.add_argument(
        "--runtime-summary",
        action="append",
        default=[],
        help="Optional repeatable METHOD=run_summary.csv",
    )
    parser.add_argument("--min-shared", type=int, default=5)
    parser.add_argument(
        "--output-dir",
        default="results/baseline_comparison",
    )
    parser.add_argument(
        "--validate-final",
        action="store_true",
        help="Validate structural metrics against the final manuscript benchmark.",
    )
    args = parser.parse_args()

    if args.min_shared <= 0:
        raise ValueError("--min-shared must be positive.")

    assignment_paths = parse_mapping(args.assignment, "--assignment")
    runtime_paths = parse_mapping(args.runtime_summary, "--runtime-summary")

    _, graph = load_unweighted_supra_graph(args.supra_edges)
    frozen_genes = load_frozen_shared_genes(args.shared_genes)

    summaries = []
    all_details = []
    all_alignment = []
    all_qualifying = []

    for method, path in assignment_paths.items():
        assignments = validate_assignments(
            read_table(path),
            graph,
            method,
        )
        runtime = (
            load_runtime(runtime_paths[method])
            if method in runtime_paths
            else None
        )

        summary, details, alignment, qualifying = summarize_method(
            graph,
            assignments,
            frozen_genes,
            method,
            runtime_seconds=runtime,
            min_shared=args.min_shared,
        )
        summaries.append(summary)
        all_details.append(details)
        all_alignment.append(alignment)
        all_qualifying.append(qualifying)

    summary_table = pd.DataFrame(summaries)
    if args.validate_final:
        validate_final(summary_table)

    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    write_table(
        summary_table,
        output_dir / "structural_benchmark_summary.csv",
    )
    write_table(
        pd.concat(all_details, ignore_index=True),
        output_dir / "community_detail.csv",
    )
    write_table(
        pd.concat(all_alignment, ignore_index=True),
        output_dir / "shared_gene_alignment_detail.csv",
    )

    qualifying_table = pd.concat(all_qualifying, ignore_index=True)
    write_table(
        qualifying_table,
        output_dir / "qualifying_communities.csv",
    )

    config_rows = [
        ("network", "Harmonized three-layer supra-network"),
        ("node_layer_objects", graph.number_of_nodes()),
        ("edges", graph.number_of_edges()),
        ("weighting", "Unweighted; all executable edge weights = 1.0"),
        ("frozen_genuine_shared_gene_set", len(frozen_genes)),
        ("qualifying_community_rule",
         f"All 3 layers + >= {args.min_shared} frozen genuine three-layer shared genes"),
        ("strict_alignment_definition",
         "All three genuine layer-specific copies assigned to the same community"),
        ("supra_network_sha256", sha256_file(args.supra_edges)),
        ("frozen_shared_gene_file_sha256", sha256_file(args.shared_genes)),
    ]
    write_table(
        pd.DataFrame(config_rows, columns=["parameter", "value"]),
        output_dir / "benchmark_configuration.csv",
    )

    LOGGER.info(
        "Saved final structural benchmark outputs for %d methods to %s",
        len(summary_table),
        output_dir,
    )


if __name__ == "__main__":
    main()
