"""
Preprocess TCGA-LUAD miRNA-seq expression data.

Accepted input scales:
  counts          -> reads per million -> log2(x + 1)
  rpm             -> log2(x + 1)
  normalized      -> log2(x + 1)
  normalized_log2 -> retained as supplied
"""

from __future__ import annotations

from pathlib import Path
import sys
sys.path.append(str(Path(__file__).resolve().parents[1]))

import argparse

from _preprocessing_utils import (
    counts_to_per_million,
    filter_features,
    harmonize_tcga_columns,
    load_feature_matrix,
    validate_final_feature_count,
    write_expression,
)
from _utils import (
    LOGGER,
    log2_transform,
    write_table,
)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Preprocess TCGA-LUAD miRNA-seq expression data."
    )
    parser.add_argument("--input", required=True)
    parser.add_argument(
        "--input-scale",
        required=True,
        choices=["counts", "rpm", "normalized", "normalized_log2"],
    )
    parser.add_argument("--index-col", type=int, default=0)
    parser.add_argument(
        "--harmonize-tcga-barcodes",
        action="store_true",
    )
    parser.add_argument("--min-expression", type=float, default=None)
    parser.add_argument("--min-samples-at-or-above", type=int, default=None)
    parser.add_argument("--min-variance", type=float, default=None)
    parser.add_argument(
        "--output",
        default="data/processed/LUAD_miRNA_log2_normalized.csv",
    )
    parser.add_argument(
        "--audit-output",
        default="results/intermediate/preprocessing/LUAD_miRNA_preprocessing_audit.csv",
    )
    parser.add_argument(
        "--barcode-map-output",
        default="results/intermediate/preprocessing/LUAD_miRNA_barcode_map.csv",
    )
    parser.add_argument(
        "--validate-final-features",
        action="store_true",
        help="Require 1,046 retained miRNA features.",
    )
    args = parser.parse_args()

    expr = load_feature_matrix(args.input, args.index_col)

    if args.input_scale == "counts":
        if (expr < 0).to_numpy().any():
            raise ValueError("Count input contains negative values.")
        expr = counts_to_per_million(expr)

    if args.input_scale != "normalized_log2":
        expr = log2_transform(expr, pseudo_count=1.0)

    barcode_map = None
    if args.harmonize_tcga_barcodes:
        expr, barcode_map = harmonize_tcga_columns(expr)

    expr, audit = filter_features(
        expr,
        min_expression=args.min_expression,
        min_samples_at_or_above=args.min_samples_at_or_above,
        min_variance=args.min_variance,
    )

    audit.insert(0, "dataset", "TCGA-LUAD")
    audit.insert(1, "modality", "miRNA")
    audit["input_scale"] = args.input_scale
    audit["log2_by_script"] = args.input_scale != "normalized_log2"
    audit["tcga_barcode_harmonization"] = args.harmonize_tcga_barcodes

    if args.validate_final_features:
        validate_final_feature_count(expr, "LUAD", "miRNA")

    write_expression(expr, args.output, "miRNA")
    write_table(audit, args.audit_output)

    if barcode_map is not None:
        write_table(barcode_map, args.barcode_map_output)

    LOGGER.info(
        "LUAD miRNA preprocessing complete: retained_features=%d samples=%d output=%s",
        len(expr),
        expr.shape[1],
        args.output,
    )


if __name__ == "__main__":
    main()
