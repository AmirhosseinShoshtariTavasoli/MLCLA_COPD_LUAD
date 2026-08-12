"""
Construct the harmonized three-layer MLCLA-Net supra-network.

The executable topology is unweighted. Intralayer edges are retained only in
the layer in which they are observed, and interlayer identity links are added
only between node-layer objects with the same harmonized biological identifier.
"""

from __future__ import annotations

from pathlib import Path
import sys
sys.path.append(str(Path(__file__).resolve().parents[1]))

import argparse
from itertools import combinations

import pandas as pd

from _utils import LOGGER, read_table, write_table


LAYER_SPECS = (
    ("COPD_gene", "COPD_gene_coexpression"),
    ("miRNA_cross", "miRNA_associated_cross_regulatory"),
    ("LUAD_gene", "LUAD_gene_coexpression"),
)

FINAL_EXPECTED = {
    "COPD_gene_coexpression_nodes": 5076,
    "miRNA_associated_cross_regulatory_nodes": 1996,
    "LUAD_gene_coexpression_nodes": 2474,
    "COPD_gene_coexpression_edges": 138838,
    "miRNA_associated_cross_regulatory_edges": 3886,
    "LUAD_gene_coexpression_edges": 42629,
    "intralayer_edges": 185353,
    "identity_links": 2319,
    "total_edges": 187672,
    "shared_at_least_two": 2019,
    "shared_all_three": 150,
}


def strip_layer_prefix(value: object) -> str:
    text = str(value).strip()
    return text.split("::", 1)[-1].strip()


def _find_col(df: pd.DataFrame, candidates: tuple[str, ...]) -> str:
    lookup = {str(c).strip().lower(): c for c in df.columns}
    for name in candidates:
        if name.lower() in lookup:
            return lookup[name.lower()]
    raise ValueError(f"Required column not found. Tried: {candidates}; available={list(df.columns)}")


def normalize_intralayer_edges(df: pd.DataFrame, prefix: str, layer: str) -> pd.DataFrame:
    source_col = _find_col(df, ("source", "src", "node1", "gene1", "from"))
    target_col = _find_col(df, ("target", "dst", "node2", "gene2", "to"))

    x = pd.DataFrame({
        "source_base": df[source_col].map(strip_layer_prefix),
        "target_base": df[target_col].map(strip_layer_prefix),
    })
    x = x[(x["source_base"] != "") & (x["target_base"] != "")]
    x = x[x["source_base"] != x["target_base"]].copy()

    # Canonicalize undirected pairs before prefixing.
    pairs = x.apply(
        lambda r: tuple(sorted((r["source_base"], r["target_base"]))),
        axis=1,
        result_type="expand",
    )
    pairs.columns = ["source_base", "target_base"]
    pairs = pairs.drop_duplicates(ignore_index=True)

    return pd.DataFrame({
        "source": prefix + "::" + pairs["source_base"],
        "target": prefix + "::" + pairs["target_base"],
        "weight": 1.0,
        "layer": layer,
        "edge_type": "intralayer",
    })


def load_exclusions(path: str | None) -> set[str]:
    if not path:
        return set()
    df = read_table(path)
    if df.empty:
        return set()
    col = "identifier" if "identifier" in df.columns else df.columns[0]
    return {strip_layer_prefix(v) for v in df[col].dropna() if str(v).strip()}


def node_base_sets(layer_edges: dict[str, pd.DataFrame]) -> dict[str, set[str]]:
    result: dict[str, set[str]] = {}
    for layer, df in layer_edges.items():
        nodes = set(df["source"]).union(df["target"])
        result[layer] = {strip_layer_prefix(n) for n in nodes}
    return result


def make_identity_links(
    base_sets: dict[str, set[str]],
    exclusions: set[str],
) -> tuple[pd.DataFrame, set[str], set[str]]:
    layer_to_prefix = {layer: prefix for prefix, layer in LAYER_SPECS}
    layers = [layer for _, layer in LAYER_SPECS]

    rows = []
    shared_any: set[str] = set()

    for layer_a, layer_b in combinations(layers, 2):
        shared = (base_sets[layer_a] & base_sets[layer_b]) - exclusions
        shared_any.update(shared)
        for identifier in sorted(shared):
            rows.append({
                "source": f"{layer_to_prefix[layer_a]}::{identifier}",
                "target": f"{layer_to_prefix[layer_b]}::{identifier}",
                "weight": 1.0,
                "layer": "interlayer",
                "edge_type": "same_identifier",
            })

    shared_all = set.intersection(*(base_sets[layer] for layer in layers)) - exclusions
    identity = pd.DataFrame(
        rows,
        columns=["source", "target", "weight", "layer", "edge_type"],
    )
    return identity, shared_any, shared_all


def build_summary(
    layer_edges: dict[str, pd.DataFrame],
    base_sets: dict[str, set[str]],
    identity: pd.DataFrame,
    shared_any: set[str],
    shared_all: set[str],
) -> pd.DataFrame:
    rows = []
    for _, layer in LAYER_SPECS:
        rows.extend([
            {"metric": f"{layer}_nodes", "value": len(base_sets[layer])},
            {"metric": f"{layer}_edges", "value": len(layer_edges[layer])},
        ])
    intralayer_n = sum(len(x) for x in layer_edges.values())
    rows.extend([
        {"metric": "total_node_layer_objects", "value": sum(len(x) for x in base_sets.values())},
        {"metric": "intralayer_edges", "value": intralayer_n},
        {"metric": "identity_links", "value": len(identity)},
        {"metric": "total_edges", "value": intralayer_n + len(identity)},
        {"metric": "shared_at_least_two", "value": len(shared_any)},
        {"metric": "shared_all_three", "value": len(shared_all)},
    ])
    return pd.DataFrame(rows)


def validate_final(summary: pd.DataFrame) -> None:
    observed = dict(zip(summary["metric"], summary["value"]))
    errors = []
    for metric, expected in FINAL_EXPECTED.items():
        if observed.get(metric) != expected:
            errors.append(f"{metric}: observed={observed.get(metric)!r}, expected={expected}")
    if observed.get("total_node_layer_objects") != 9546:
        errors.append(
            f"total_node_layer_objects: observed={observed.get('total_node_layer_objects')!r}, expected=9546"
        )
    if errors:
        raise ValueError("Final-network validation failed:\n  " + "\n  ".join(errors))


def main() -> None:
    parser = argparse.ArgumentParser(description="Build harmonized MLCLA-Net supra-network.")
    parser.add_argument("--copd-gene", required=True, help="COPD gene co-expression edge table.")
    parser.add_argument("--mirna-cross", required=True, help="miRNA-associated cross-regulatory edge table.")
    parser.add_argument("--luad-gene", required=True, help="LUAD gene co-expression edge table.")
    parser.add_argument(
        "--exclude-identifiers",
        help="Optional one-column table of unresolved/ambiguous identifiers to exclude from identity linking.",
    )
    parser.add_argument(
        "--output",
        default="results/selected_mlcla_outputs/supra_edges.csv",
    )
    parser.add_argument(
        "--summary-output",
        default="results/selected_mlcla_outputs/supra_network_build_summary.csv",
    )
    parser.add_argument(
        "--shared-genes-output",
        default="results/selected_mlcla_outputs/genuine_three_layer_shared_genes.csv",
    )
    parser.add_argument(
        "--validate-final",
        action="store_true",
        help="Require the final manuscript network counts exactly.",
    )
    args = parser.parse_args()

    inputs = {
        "COPD_gene_coexpression": (read_table(args.copd_gene), "COPD_gene"),
        "miRNA_associated_cross_regulatory": (read_table(args.mirna_cross), "miRNA_cross"),
        "LUAD_gene_coexpression": (read_table(args.luad_gene), "LUAD_gene"),
    }

    layer_edges = {
        layer: normalize_intralayer_edges(df, prefix, layer)
        for layer, (df, prefix) in inputs.items()
    }
    base_sets = node_base_sets(layer_edges)
    exclusions = load_exclusions(args.exclude_identifiers)

    identity, shared_any, shared_all = make_identity_links(base_sets, exclusions)
    supra = pd.concat([*layer_edges.values(), identity], ignore_index=True)
    supra = supra.drop_duplicates(subset=["source", "target", "layer", "edge_type"], ignore_index=True)

    summary = build_summary(layer_edges, base_sets, identity, shared_any, shared_all)
    if args.validate_final:
        validate_final(summary)

    shared_df = pd.DataFrame({
        "gene": sorted(shared_all),
        "COPD_gene_layer": "Yes",
        "cross_regulatory_layer": "Yes",
        "LUAD_gene_layer": "Yes",
        "final_status": "Genuine three-layer shared gene",
    })

    write_table(supra, args.output)
    write_table(summary, args.summary_output)
    write_table(shared_df, args.shared_genes_output)

    LOGGER.info("Saved supra-network: %s (%d edges)", args.output, len(supra))
    LOGGER.info("Saved build summary: %s", args.summary_output)
    LOGGER.info("Saved genuine three-layer shared genes: %s (%d genes)", args.shared_genes_output, len(shared_df))


if __name__ == "__main__":
    main()
