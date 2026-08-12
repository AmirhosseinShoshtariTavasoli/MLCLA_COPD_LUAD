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


def build_edges(mirna: pd.DataFrame, mrna: pd.DataFrame, fdr_cutoff: float, abs_r: float = 0.0):
    """
    Reconstruct the COPD miRNA-mRNA association network.

    The main topology retains both positive and negative statistically supported
    associations. Negative associations can be exported separately for biological
    interpretation, but they are not the only sign allowed in the main topology.
    """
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
    keep = (out["FDR"] <= fdr_cutoff) & (out["spearman_r"].abs() >= abs_r)
    out = out.loc[keep].copy()
    out["association_sign"] = out["spearman_r"].map(association_sign)
    out["network"] = "COPD_miRNA_mRNA_association"
    return out.sort_values(["FDR", "p_value", "source", "target"]).reset_index(drop=True)


def main():
    parser = argparse.ArgumentParser(
        description="Build the COPD miRNA-mRNA association network from matched GSE38974 matrices."
    )
    parser.add_argument("--mirna", required=True)
    parser.add_argument("--mrna", required=True)
    parser.add_argument(
        "--fdr",
        type=float,
        required=True,
        help=(
            "BH-FDR cutoff used for statistically supported COPD associations. "
            "This is required rather than silently hard-coded because the final "
            "harmonized Methods do not preserve a unique numeric COPD miRNA-mRNA cutoff."
        ),
    )
    parser.add_argument(
        "--abs-r",
        type=float,
        default=0.0,
        help="Optional absolute Spearman threshold in addition to the FDR criterion.",
    )
    parser.add_argument(
        "--min-matched-samples",
        type=int,
        default=3,
    )
    parser.add_argument(
        "--output",
        default="results/intermediate/networks/COPD_miRNA_mRNA_edges.csv",
    )
    parser.add_argument(
        "--negative-output",
        default=None,
        help="Optional output for the negative-correlation subset used for biological interpretation.",
    )
    args = parser.parse_args()

    if not (0.0 < args.fdr <= 1.0):
        raise ValueError("--fdr must be in (0, 1].")
    if not (0.0 <= args.abs_r <= 1.0):
        raise ValueError("--abs-r must be in [0, 1].")

    mirna = load_expression_matrix(args.mirna)
    mrna = load_expression_matrix(args.mrna)
    mirna, mrna = align_samples(mirna, mrna, args.min_matched_samples)

    edges = build_edges(mirna, mrna, fdr_cutoff=args.fdr, abs_r=args.abs_r)
    write_table(edges, args.output)

    if args.negative_output:
        negative = edges.loc[edges["spearman_r"] < 0].copy()
        write_table(negative, args.negative_output)
        LOGGER.info("Saved COPD negative-association subset: %s", args.negative_output)

    LOGGER.info(
        "Saved COPD miRNA-mRNA association network: %s | edges=%d | miRNAs=%d | genes=%d",
        args.output,
        len(edges),
        edges["source"].nunique() if len(edges) else 0,
        edges["target"].nunique() if len(edges) else 0,
    )


if __name__ == "__main__":
    main()
