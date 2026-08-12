"""
Preprocess an external GEO expression matrix for gene-level validation.

Probe-level datasets can be mapped to gene symbols using the corresponding
platform annotation and collapsed by mean expression. A log2(x + 1)
transformation is applied only when explicitly requested.

The final harmonized workflow uses script-side log2 transformation for
GSE57148 and does not apply an additional log2 transformation to GSE32863,
GSE19804, or GSE76925.
"""

from __future__ import annotations

from pathlib import Path
import sys
sys.path.append(str(Path(__file__).resolve().parents[1]))

import argparse

import pandas as pd

from _utils import (
    LOGGER,
    collapse_by_symbol,
    log2_transform,
    read_table,
    write_table,
)


FINAL_DATASETS = {
    "GSE32863": {
        "genes": 19421,
        "samples": 116,
        "log2_by_script": False,
    },
    "GSE19804": {
        "genes": 21755,
        "samples": 120,
        "log2_by_script": False,
    },
    "GSE57148": {
        "genes": 16739,
        "samples": 189,
        "log2_by_script": True,
    },
    "GSE76925": {
        "genes": 17004,
        "samples": 151,
        "log2_by_script": False,
    },
}


def load_expression(path: str, index_col: int) -> pd.DataFrame:
    table = read_table(path)

    if table.empty:
        raise ValueError("Expression input is empty.")

    if not 0 <= index_col < len(table.columns):
        raise ValueError(
            f"--index-col={index_col} is outside the available columns."
        )

    feature_col = table.columns[index_col]
    table[feature_col] = table[feature_col].astype(str).str.strip()

    if table[feature_col].duplicated().any():
        examples = (
            table.loc[
                table[feature_col].duplicated(keep=False),
                feature_col,
            ]
            .head(10)
            .tolist()
        )
        raise ValueError(
            "Expression input contains duplicate row identifiers before "
            f"annotation/collapse. Examples: {examples}"
        )

    expr = table.set_index(feature_col)
    expr = expr.apply(pd.to_numeric, errors="coerce")

    if expr.isna().all(axis=1).any():
        examples = expr.index[expr.isna().all(axis=1)].tolist()[:10]
        raise ValueError(
            "Rows with no numeric expression values were found. "
            f"Examples: {examples}"
        )

    return expr


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Preprocess external GEO expression data."
    )
    parser.add_argument("--input", required=True)
    parser.add_argument("--dataset", required=True)
    parser.add_argument("--annotation", default=None)
    parser.add_argument("--probe-col", default="probe_id")
    parser.add_argument("--symbol-col", default="gene_symbol")
    parser.add_argument("--index-col", type=int, default=0)
    parser.add_argument(
        "--log2-transform",
        action="store_true",
        help="Apply log2(x + 1) after probe-to-gene collapse.",
    )
    parser.add_argument("--output", required=True)
    parser.add_argument(
        "--validate-final-dataset",
        action="store_true",
        help=(
            "Check final expected gene/sample counts and whether script-side "
            "log2 transformation matches the final dataset configuration."
        ),
    )
    args = parser.parse_args()

    expr = load_expression(args.input, args.index_col)

    if args.annotation:
        annotation = read_table(args.annotation)
        expr = collapse_by_symbol(
            expr,
            annotation,
            args.probe_col,
            args.symbol_col,
            agg="mean",
        )
    else:
        # Gene-level input must already have unique identifiers.
        if expr.index.duplicated().any():
            raise ValueError(
                "Gene-level expression matrix contains duplicate identifiers."
            )

    if args.log2_transform:
        expr = log2_transform(expr, pseudo_count=1.0)

    expr.index = expr.index.astype(str).str.strip()
    expr = expr.loc[expr.index != ""]
    expr.index.name = "gene"

    if args.validate_final_dataset:
        if args.dataset not in FINAL_DATASETS:
            raise ValueError(
                "--validate-final-dataset is available only for "
                f"{sorted(FINAL_DATASETS)}."
            )

        expected = FINAL_DATASETS[args.dataset]
        errors = []

        if expr.shape[0] != expected["genes"]:
            errors.append(
                f"genes={expr.shape[0]}, expected={expected['genes']}"
            )
        if expr.shape[1] != expected["samples"]:
            errors.append(
                f"samples={expr.shape[1]}, expected={expected['samples']}"
            )
        if args.log2_transform != expected["log2_by_script"]:
            errors.append(
                "script-side log2 setting does not match the final "
                f"{args.dataset} configuration "
                f"(expected={expected['log2_by_script']})."
            )

        if errors:
            raise ValueError(
                f"{args.dataset} preprocessing validation failed:\n  "
                + "\n  ".join(errors)
            )

    write_table(expr.reset_index(), args.output)

    LOGGER.info(
        "Saved processed external matrix: dataset=%s genes=%d samples=%d "
        "log2_by_script=%s output=%s",
        args.dataset,
        expr.shape[0],
        expr.shape[1],
        args.log2_transform,
        args.output,
    )


if __name__ == "__main__":
    main()
