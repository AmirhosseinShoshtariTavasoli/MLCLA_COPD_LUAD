from __future__ import annotations

from pathlib import Path
import sys
sys.path.append(str(Path(__file__).resolve().parents[1]))

import argparse
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from _utils import read_table, write_table, benjamini_hochberg, LOGGER


def load_expression_matrix(path: str) -> pd.DataFrame:
    """Load feature-by-sample expression matrix and validate its structure."""
    df = read_table(path)
    if df.shape[1] < 3:
        raise ValueError("Expression matrix must contain one feature column and at least two sample columns.")

    feature_col = df.columns[0]
    if df[feature_col].isna().any():
        raise ValueError(f"Feature identifier column {feature_col!r} contains missing values.")

    df[feature_col] = df[feature_col].astype(str).str.strip()
    if (df[feature_col] == "").any():
        raise ValueError("Feature identifier column contains empty identifiers.")
    if df[feature_col].duplicated().any():
        examples = df.loc[df[feature_col].duplicated(keep=False), feature_col].head(10).tolist()
        raise ValueError(
            "Expression matrix contains duplicate feature identifiers. "
            f"Collapse duplicates before network reconstruction. Examples: {examples}"
        )

    x = df.set_index(feature_col)
    x = x.apply(pd.to_numeric, errors="coerce")
    if x.isna().all(axis=1).any():
        bad = x.index[x.isna().all(axis=1)].tolist()[:10]
        raise ValueError(f"Features with no numeric expression values were found: {bad}")
    return x


def align_samples(a: pd.DataFrame, b: pd.DataFrame, min_samples: int = 3):
    """Align two feature-by-sample matrices using exact shared sample identifiers."""
    bcols = set(b.columns)
    common = [c for c in a.columns if c in bcols]
    if len(common) < min_samples:
        raise ValueError(
            f"Only {len(common)} matched samples were found; at least {min_samples} are required."
        )
    LOGGER.info("Matched samples for correlation analysis: %d", len(common))
    return a.loc[:, common], b.loc[:, common]


def safe_bh(p_values):
    p = np.asarray(p_values, dtype=float)
    if p.size == 0:
        return np.array([], dtype=float)
    return np.asarray(benjamini_hochberg(p), dtype=float)


def association_sign(rho: float) -> str:
    if rho < 0:
        return "negative"
    if rho > 0:
        return "positive"
    return "zero"


def build_edges(expr: pd.DataFrame, abs_r: float = 0.6):
    """Build a non-redundant undirected LUAD gene co-expression edge table."""
    genes = list(expr.index)
    rows = []

    for i in range(len(genes) - 1):
        x = expr.iloc[i].to_numpy(dtype=float)
        for j in range(i + 1, len(genes)):
            rho, p = spearmanr(x, expr.iloc[j].to_numpy(dtype=float), nan_policy="omit")
            if np.isnan(rho) or np.isnan(p):
                continue
            if abs(rho) >= abs_r:
                rows.append((genes[i], genes[j], float(rho), float(p)))

    out = pd.DataFrame(rows, columns=["source", "target", "spearman_r", "p_value"])
    if out.empty:
        return out
    out["network"] = "LUAD_gene_coexpression"
    return out.sort_values(["source", "target"]).reset_index(drop=True)


def active_node_count(edges: pd.DataFrame) -> int:
    if edges.empty:
        return 0
    return len(set(edges["source"]).union(edges["target"]))


def main():
    parser = argparse.ArgumentParser(description="Build LUAD gene co-expression network.")
    parser.add_argument("--expression", required=True)
    parser.add_argument("--abs-r", type=float, default=0.6)
    parser.add_argument(
        "--output",
        default="results/intermediate/networks/LUAD_gene_coexpression_edges.csv",
    )
    parser.add_argument(
        "--validate-final-layer",
        action="store_true",
        help="Require 2,474 active nodes and 42,629 retained edges.",
    )
    args = parser.parse_args()

    if not (0.0 <= args.abs_r <= 1.0):
        raise ValueError("--abs-r must be in [0, 1].")

    expr = load_expression_matrix(args.expression)
    edges = build_edges(expr, abs_r=args.abs_r)

    if args.validate_final_layer:
        nodes = active_node_count(edges)
        errors = []
        if nodes != 2474:
            errors.append(f"active nodes={nodes}, expected=2474")
        if len(edges) != 42629:
            errors.append(f"edges={len(edges)}, expected=42629")
        if errors:
            raise ValueError("Final LUAD layer validation failed: " + "; ".join(errors))

    write_table(edges, args.output)
    LOGGER.info(
        "Saved LUAD gene co-expression network: %s | edges=%d | active_nodes=%d",
        args.output,
        len(edges),
        active_node_count(edges),
    )


if __name__ == "__main__":
    main()
