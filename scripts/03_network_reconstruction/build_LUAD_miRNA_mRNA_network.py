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


def filter_features(matrix: pd.DataFrame, feature_file: str | None, feature_col: str):
    if not feature_file:
        return matrix

    table = read_table(feature_file)
    if feature_col not in table.columns:
        raise ValueError(
            f"Feature-list column {feature_col!r} not found in {feature_file}; "
            f"available columns={list(table.columns)}"
        )

    requested = table[feature_col].dropna().astype(str).str.strip()
    requested = [x for x in requested if x]
    kept = [x for x in requested if x in matrix.index]
    if not kept:
        raise ValueError(f"No requested features from {feature_file} were found in the expression matrix.")

    # Preserve ranking/order from the supplied file while deduplicating.
    seen = set()
    kept = [x for x in kept if not (x in seen or seen.add(x))]
    LOGGER.info("Feature filter %s: retained %d/%d requested features", feature_file, len(kept), len(requested))
    return matrix.loc[kept]


def build_edges(mirna: pd.DataFrame, mrna: pd.DataFrame, abs_r: float = 0.4, fdr_cutoff: float = 0.1):
    rows = []
    for mir, x in mirna.iterrows():
        xv = x.to_numpy(dtype=float)
        for gene, y in mrna.iterrows():
            rho, p = spearmanr(xv, y.to_numpy(dtype=float), nan_policy="omit")
            if np.isnan(rho) or np.isnan(p):
                continue
            rows.append((mir, gene, float(rho), float(p)))

    out = pd.DataFrame(rows, columns=["source", "target", "spearman_r", "p_value"])
    if out.empty:
        out["FDR"] = pd.Series(dtype=float)
        out["association_sign"] = pd.Series(dtype=str)
        return out

    out["FDR"] = safe_bh(out["p_value"])
    keep = (out["spearman_r"].abs() >= abs_r) & (out["FDR"] <= fdr_cutoff)
    out = out.loc[keep].copy()
    out["association_sign"] = out["spearman_r"].map(association_sign)
    out["network"] = "LUAD_miRNA_mRNA_association"
    return out.sort_values(["FDR", "p_value", "source", "target"]).reset_index(drop=True)


def main():
    parser = argparse.ArgumentParser(
        description="Build LUAD miRNA-mRNA association network from matched primary-tumor expression matrices."
    )
    parser.add_argument("--mirna", required=True)
    parser.add_argument("--mrna", required=True)
    parser.add_argument("--feature-mirnas-file", default=None)
    parser.add_argument("--feature-genes-file", default=None)
    parser.add_argument("--feature-col", default="feature")
    parser.add_argument("--abs-r", type=float, default=0.4)
    parser.add_argument("--fdr", type=float, default=0.1)
    parser.add_argument("--min-matched-samples", type=int, default=3)
    parser.add_argument(
        "--output",
        default="results/intermediate/networks/LUAD_miRNA_mRNA_edges.csv",
    )
    args = parser.parse_args()

    if not (0.0 <= args.abs_r <= 1.0):
        raise ValueError("--abs-r must be in [0, 1].")
    if not (0.0 < args.fdr <= 1.0):
        raise ValueError("--fdr must be in (0, 1].")

    mirna = filter_features(
        load_expression_matrix(args.mirna),
        args.feature_mirnas_file,
        args.feature_col,
    )
    mrna = filter_features(
        load_expression_matrix(args.mrna),
        args.feature_genes_file,
        args.feature_col,
    )
    mirna, mrna = align_samples(mirna, mrna, args.min_matched_samples)

    edges = build_edges(mirna, mrna, abs_r=args.abs_r, fdr_cutoff=args.fdr)
    write_table(edges, args.output)

    LOGGER.info(
        "Saved LUAD miRNA-mRNA association network: %s | edges=%d | miRNAs=%d | genes=%d",
        args.output,
        len(edges),
        edges["source"].nunique() if len(edges) else 0,
        edges["target"].nunique() if len(edges) else 0,
    )


if __name__ == "__main__":
    main()
