"""
Preprocess TCGA-LUAD mRNA-seq expression data.

Accepted input scales:
  counts          -> counts per million -> log2(x + 1)
  cpm             -> log2(x + 1)
  fpkm            -> log2(x + 1)
  normalized      -> log2(x + 1)
  normalized_log2 -> retained as supplied

Low-expression filtering is explicit rather than tied to an undocumented
hard-coded threshold.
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
    collapse_by_symbol,
    log2_transform,
    read_table,
    write_table,
)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Preprocess TCGA-LUAD mRNA-seq expression data."
    )
    parser.add_argument("--input", required=True)
    parser.add_argument(
        "--input-scale",
        required=True,
        choices=["counts", "cpm", "fpkm", "normalized", "normalized_log2"],
    )
    parser.add_argument("--annotation", default=None)
    parser.add_argument("--id-col", default="ensembl_id")
    parser.add_argument("--symbol-col", default="gene_symbol")
    parser.add_argument("--index-col", type=int, default=0)
    parser.add_argument(
        "--harmonize-tcga-barcodes",
        action="store_true",
        help="Collapse file/aliquot barcodes to TCGA sample-level barcodes.",
    )
    parser.add_argument("--min-expression", type=float, default=None)
    parser.add_argument("--min-samples-at-or-above", type=int, default=None)
    parser.add_argument("--min-variance", type=float, default=None)
    parser.add_argument(
        "--output",
        default="data/processed/LUAD_mRNA_log2_normalized_symbols.csv",
    )
    parser.add_argument(
        "--audit-output",
        default="results/intermediate/preprocessing/LUAD_mRNA_preprocessing_audit.csv",
    )
    parser.add_argument(
        "--barcode-map-output",
        default="results/intermediate/preprocessing/LUAD_mRNA_barcode_map.csv",
    )
    parser.add_argument(
        "--validate-final-features",
        action="store_true",
        help="Require 19,203 retained mRNA-derived gene features.",
    )
    args = parser.parse_args()

    expr = load_feature_matrix(args.input, args.index_col)

    if args.input_scale == "counts":
        if (expr < 0).to_numpy().any():
            raise ValueError("Count input contains negative values.")
        expr = counts_to_per_million(expr)

    if args.annotation:
        annotation = read_table(args.annotation)
        expr = collapse_by_symbol(
            expr,
            annotation,
            args.id_col,
            args.symbol_col,
            agg="mean",
        )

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
    audit.insert(1, "modality", "mRNA")
    audit["input_scale"] = args.input_scale
    audit["log2_by_script"] = args.input_scale != "normalized_log2"
    audit["tcga_barcode_harmonization"] = args.harmonize_tcga_barcodes
    audit["gene_symbol_harmonization"] = bool(args.annotation)

    if args.validate_final_features:
        validate_final_feature_count(expr, "LUAD", "mRNA")

    write_expression(expr, args.output, "gene")
    write_table(audit, args.audit_output)

    if barcode_map is not None:
        write_table(barcode_map, args.barcode_map_output)

    LOGGER.info(
        "LUAD mRNA preprocessing complete: retained_features=%d samples=%d output=%s",
        len(expr),
        expr.shape[1],
        args.output,
    )


if __name__ == "__main__":
    main()
