"""
Shared helpers for structural baseline community-detection benchmarks.
"""

from __future__ import annotations

from collections import defaultdict
from pathlib import Path
import time

import networkx as nx
import numpy as np
import pandas as pd

from _utils import LOGGER, read_table, write_table


LAYER_PREFIX_TO_NAME = {
    "COPD_gene": "COPD_gene_coexpression",
    "miRNA_cross": "miRNA_associated_cross_regulatory",
    "LUAD_gene": "LUAD_gene_coexpression",
}

EXPECTED_PREFIXES = tuple(LAYER_PREFIX_TO_NAME)


def node_prefix(node: object) -> str:
    text = str(node).strip()
    if "::" not in text:
        raise ValueError(
            f"Node label must use LayerPrefix::BaseIdentifier format: {text!r}"
        )
    prefix = text.split("::", 1)[0].strip()
    if prefix not in LAYER_PREFIX_TO_NAME:
        raise ValueError(
            f"Unexpected layer prefix {prefix!r}; expected {list(EXPECTED_PREFIXES)}"
        )
    return prefix


def base_identifier(node: object) -> str:
    text = str(node).strip()
    if "::" not in text:
        raise ValueError(
            f"Node label must use LayerPrefix::BaseIdentifier format: {text!r}"
        )
    base = text.split("::", 1)[1].strip()
    if not base:
        raise ValueError(f"Empty base identifier in node {text!r}")
    return base


def load_unweighted_supra_graph(path: str | Path):
    """
    Load the final harmonized supra-network and enforce unit executable weights.
    """
    edges = read_table(path).copy()
    if edges.empty:
        raise ValueError("Supra-network edge table is empty.")

    lookup = {str(c).strip().lower(): c for c in edges.columns}
    if "source" not in lookup or "target" not in lookup:
        raise ValueError(
            f"Supra-network requires source and target columns; found {list(edges.columns)}"
        )

    source_col = lookup["source"]
    target_col = lookup["target"]

    if "weight" in lookup:
        weight_col = lookup["weight"]
        weights = pd.to_numeric(edges[weight_col], errors="coerce")
        if weights.isna().any():
            raise ValueError("Supra-network contains non-numeric executable weights.")
        if not np.allclose(weights.to_numpy(float), 1.0, atol=1e-12, rtol=0.0):
            raise ValueError(
                "The final structural benchmark is unweighted; all executable "
                "edge weights must equal 1.0."
            )

    graph = nx.Graph()
    seen_pairs = set()

    for _, row in edges.iterrows():
        if pd.isna(row[source_col]) or pd.isna(row[target_col]):
            continue

        u = str(row[source_col]).strip()
        v = str(row[target_col]).strip()
        if not u or not v:
            continue
        if u == v:
            raise ValueError(f"Self-loop encountered in final supra-network: {u!r}")

        node_prefix(u)
        node_prefix(v)

        pair = tuple(sorted((u, v)))
        if pair in seen_pairs:
            raise ValueError(
                f"Duplicate undirected supra-network edge encountered: {pair}"
            )
        seen_pairs.add(pair)

        graph.add_edge(u, v, weight=1.0)

    if graph.number_of_nodes() == 0:
        raise ValueError("No valid graph nodes were loaded.")

    return edges, graph


def canonicalize_communities(communities, method: str) -> pd.DataFrame:
    """
    Give deterministic method-specific community labels.

    Communities are ordered by decreasing size and then lexicographically by
    the smallest node identifier.
    """
    cleaned = []
    for community in communities:
        nodes = sorted({str(node) for node in community})
        if nodes:
            cleaned.append(nodes)

    cleaned.sort(key=lambda nodes: (-len(nodes), nodes[0]))

    rows = []
    for index, nodes in enumerate(cleaned):
        community_label = f"{method}_{index:05d}"
        for node in nodes:
            rows.append({"node": node, "community": community_label})

    out = pd.DataFrame(rows, columns=["node", "community"])
    if out["node"].duplicated().any():
        raise ValueError("A node was assigned to more than one community.")
    return out.sort_values("node").reset_index(drop=True)


def write_run_outputs(
    assignments: pd.DataFrame,
    output: str | Path,
    summary_output: str | Path,
    method: str,
    runtime_seconds: float,
    graph: nx.Graph,
    settings: dict,
) -> None:
    write_table(assignments, output)

    summary = {
        "method": method,
        "runtime_seconds": float(runtime_seconds),
        "runtime_scope": "community_detection_only",
        "nodes": graph.number_of_nodes(),
        "edges": graph.number_of_edges(),
        **settings,
    }
    write_table(pd.DataFrame([summary]), summary_output)

    LOGGER.info(
        "%s: communities=%d nodes=%d edges=%d runtime=%.6f s",
        method,
        assignments["community"].nunique(),
        graph.number_of_nodes(),
        graph.number_of_edges(),
        runtime_seconds,
    )
