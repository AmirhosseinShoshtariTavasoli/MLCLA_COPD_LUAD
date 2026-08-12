"""
Create deterministic summary tables from the full final enrichment output.

This script performs mechanical ranking/counting only. It does not claim that
the top-N rows are the manuscript's curated representative biological themes.
"""

from __future__ import annotations

from pathlib import Path
import sys
sys.path.append(str(Path(__file__).resolve().parents[1]))

import argparse

import pandas as pd

from _utils import LOGGER, read_table, write_table


def find_fdr_column(df: pd.DataFrame, requested: str | None) -> str:
    if requested:
        if requested not in df.columns:
            raise ValueError(
                f"Requested FDR column {requested!r} not found; "
                f"available={list(df.columns)}"
            )
        return requested

    for candidate in (
        "Adjusted P-value",
        "FDR",
        "adjusted_p_value",
        "adj_p",
    ):
        if candidate in df.columns:
            return candidate

    lower = {str(c).strip().lower(): c for c in df.columns}
    for key in ("adjusted p-value", "fdr", "adjusted_p_value"):
        if key in lower:
            return lower[key]

    raise ValueError(
        "Could not identify an adjusted-P/FDR column; "
        f"available={list(df.columns)}"
    )


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Summarize final shared-gene enrichment output."
    )
    parser.add_argument("--input", required=True)
    parser.add_argument("--fdr-col", default=None)
    parser.add_argument("--fdr-threshold", type=float, default=0.05)
    parser.add_argument(
        "--top-per-library",
        type=int,
        default=10,
        help="Mechanically retain the lowest-FDR rows per library.",
    )
    parser.add_argument(
        "--output-dir",
        default="results/enrichment",
    )
    parser.add_argument(
        "--validate-final",
        action="store_true",
        help="Require exactly 78 FDR-significant annotations.",
    )
    args = parser.parse_args()

    if not (0.0 < args.fdr_threshold < 1.0):
        raise ValueError("--fdr-threshold must be between 0 and 1.")
    if args.top_per_library <= 0:
        raise ValueError("--top-per-library must be positive.")

    df = read_table(args.input).copy()
    if df.empty:
        raise ValueError("Enrichment input is empty.")

    if "library" not in df.columns:
        if "Gene_set" in df.columns:
            df["library"] = df["Gene_set"].astype(str)
        else:
            raise ValueError(
                "Input must contain a 'library' or 'Gene_set' column."
            )

    fdr_col = find_fdr_column(df, args.fdr_col)
    df[fdr_col] = pd.to_numeric(df[fdr_col], errors="coerce")
    if df[fdr_col].isna().any():
        raise ValueError(
            f"Non-numeric values found in FDR column {fdr_col!r}."
        )

    significant = (
        df.loc[df[fdr_col] < args.fdr_threshold]
        .sort_values([fdr_col, "library"])
        .reset_index(drop=True)
    )

    if args.validate_final and len(significant) != 78:
        raise ValueError(
            f"Expected 78 FDR-significant annotations; observed {len(significant)}."
        )

    by_library = (
        significant.groupby("library", dropna=False)
        .size()
        .rename("fdr_significant_annotations")
        .reset_index()
        .sort_values(
            ["fdr_significant_annotations", "library"],
            ascending=[False, True],
        )
        .reset_index(drop=True)
    )

    top = (
        significant.groupby("library", group_keys=False, sort=True)
        .head(args.top_per_library)
        .reset_index(drop=True)
    )

    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    write_table(
        significant,
        output_dir / "enrichment_fdr_significant_results.csv",
    )
    write_table(
        by_library,
        output_dir / "enrichment_library_summary.csv",
    )
    write_table(
        top,
        output_dir / "enrichment_top_fdr_terms_by_library.csv",
    )

    LOGGER.info(
        "Saved enrichment summaries: FDR<%g annotations=%d libraries=%d",
        args.fdr_threshold,
        len(significant),
        by_library["library"].nunique(),
    )


if __name__ == "__main__":
    main()
