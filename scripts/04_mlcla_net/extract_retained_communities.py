"""
Evaluate MLCLA communities using the prespecified cross-disease qualification rule.

A qualifying community must:
1) contain node-layer objects from all three biological layers; and
2) contain at least five distinct genes from the frozen genuine three-layer
   shared-gene set.

This criterion is distinct from strict three-layer label alignment.
"""

from __future__ import annotations

from pathlib import Path
import sys
sys.path.append(str(Path(__file__).resolve().parents[1]))

import argparse

import pandas as pd

from _utils import LOGGER, read_table, write_table


EXPECTED_LAYER_PREFIXES = {"COPD_gene", "miRNA_cross", "LUAD_gene"}


def layer_of(node: object) -> str:
    return str(node).split("::", 1)[0].strip()


def base_identifier(node: object) -> str:
    return str(node).split("::", 1)[-1].strip()


def load_frozen_shared_genes(path: str) -> set[str]:
    df = read_table(path)
    if df.empty:
        raise ValueError("Frozen shared-gene file is empty.")
    if "gene" in df.columns:
        col = "gene"
    elif "base_identifier" in df.columns:
        col = "base_identifier"
    else:
        col = df.columns[0]
    genes = {str(v).strip() for v in df[col].dropna() if str(v).strip()}
    if not genes:
        raise ValueError("No shared genes could be read from the supplied file.")
    return genes


def main() -> None:
    parser = argparse.ArgumentParser(description="Evaluate qualifying MLCLA communities.")
    parser.add_argument("--assignments", required=True)
    parser.add_argument(
        "--shared-genes",
        required=True,
        help="Frozen genuine three-layer shared-gene file.",
    )
    parser.add_argument("--min-shared", type=int, default=5)
    parser.add_argument(
        "--output",
        default="results/selected_mlcla_outputs/qualifying_communities_from_assignments.csv",
    )
    parser.add_argument(
        "--summary-output",
        default="results/selected_mlcla_outputs/qualifying_community_check.csv",
    )
    parser.add_argument(
        "--expect-zero",
        action="store_true",
        help="Fail if one or more qualifying communities are found.",
    )
    args = parser.parse_args()

    df = read_table(args.assignments)
    required = {"node", "community"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"Assignments file is missing columns: {sorted(missing)}")

    frozen = load_frozen_shared_genes(args.shared_genes)

    x = df[["node", "community"]].copy()
    x["layer_prefix"] = x["node"].map(layer_of)
    x["base_identifier"] = x["node"].map(base_identifier)

    summaries = []
    for community, sub in x.groupby("community", sort=False):
        layers = set(sub["layer_prefix"])
        present_layers = sorted(layers & EXPECTED_LAYER_PREFIXES)
        community_shared = sorted(set(sub["base_identifier"]) & frozen)

        qualifies = (
            EXPECTED_LAYER_PREFIXES.issubset(layers)
            and len(community_shared) >= args.min_shared
        )
        if qualifies:
            summaries.append({
                "community": community,
                "community_size": len(sub),
                "layers_present": ";".join(present_layers),
                "genuine_shared_genes_n": len(community_shared),
                "genuine_shared_genes": ";".join(community_shared),
                "qualifies": "Yes",
            })

    columns = [
        "community",
        "community_size",
        "layers_present",
        "genuine_shared_genes_n",
        "genuine_shared_genes",
        "qualifies",
    ]
    qualifying = pd.DataFrame(summaries, columns=columns)

    summary = pd.DataFrame([{
        "required_layers": 3,
        "minimum_genuine_three_layer_shared_genes": args.min_shared,
        "frozen_shared_gene_set_size": len(frozen),
        "qualifying_communities": len(qualifying),
    }])

    if args.expect_zero and len(qualifying) != 0:
        raise ValueError(
            f"Expected zero qualifying communities for the final primary run, observed {len(qualifying)}."
        )

    write_table(qualifying, args.output)
    write_table(summary, args.summary_output)

    LOGGER.info("Qualifying communities: %d", len(qualifying))
    LOGGER.info("Saved qualification table: %s", args.output)
    LOGGER.info("Saved qualification summary: %s", args.summary_output)


if __name__ == "__main__":
    main()
