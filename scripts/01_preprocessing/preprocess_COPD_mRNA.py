"""
Preprocess COPD mRNA microarray expression data from GSE38974 / GPL4133.

The script performs probe-to-symbol collapse, optional log2 transformation,
quantile normalization, and explicit low-expression/low-variance filtering.
"""

from __future__ import annotations

from pathlib import Path
import sys
sys.path.append(str(Path(__file__).resolve().parents[1]))

import argparse

from _preprocessing_utils import (
    filter_features,
    load_feature_matrix,
    validate_final_feature_count,
    write_expression,
)
from _utils import (
    LOGGER,
    collapse_by_symbol,
    log2_transform,
    quantile_normalize,
    read_table,
    write_table,
)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Preprocess COPD mRNA microarray expression data."
    )
    parser.add_argument("--input", required=True)
    parser.add_argument("--annotation", required=True)
    parser.add_argument("--probe-col", default="probe_id")
    parser.add_argument("--symbol-col", default="symbol")
    parser.add_argument("--index-col", type=int, default=0)
    parser.add_argument(
        "--input-scale",
        choices=["raw", "log2"],
        default="raw",
        help="Use 'log2' only when the supplied expression values are already log2-transformed.",
    )
    parser.add_argument(
        "--skip-quantile",
        action="store_true",
        help="Skip quantile normalization only when the supplied matrix is already quantile-normalized.",
    )
    parser.add_argument("--min-expression", type=float, default=None)
    parser.add_argument("--min-samples-at-or-above", type=int, default=None)
    parser.add_argument("--min-variance", type=float, default=None)
    parser.add_argument(
        "--output",
        default="data/processed/COPD_mRNA_expression_normalized.csv",
    )
    parser.add_argument(
        "--audit-output",
        default="results/intermediate/preprocessing/COPD_mRNA_preprocessing_audit.csv",
    )
    parser.add_argument(
        "--validate-final-features",
        action="store_true",
        help="Require 15,641 retained mRNA-derived gene features.",
    )
    args = parser.parse_args()

    expr = load_feature_matrix(args.input, args.index_col)
    annotation = read_table(args.annotation)

    expr = collapse_by_symbol(
        expr,
        annotation,
        args.probe_col,
        args.symbol_col,
        agg="mean",
    )

    if args.input_scale == "raw":
        expr = log2_transform(expr, pseudo_count=1.0)

    if not args.skip_quantile:
        expr = quantile_normalize(expr)

    expr, audit = filter_features(
        expr,
        min_expression=args.min_expression,
        min_samples_at_or_above=args.min_samples_at_or_above,
        min_variance=args.min_variance,
    )

    audit.insert(0, "dataset", "GSE38974")
    audit.insert(1, "platform", "GPL4133")
    audit.insert(2, "modality", "mRNA")
    audit["input_scale"] = args.input_scale
    audit["quantile_normalized_by_script"] = not args.skip_quantile
    audit["collapse_multiple_probes_by"] = "mean"

    if args.validate_final_features:
        validate_final_feature_count(expr, "COPD", "mRNA")

    write_expression(expr, args.output, "gene")
    write_table(audit, args.audit_output)

    LOGGER.info(
        "COPD mRNA preprocessing complete: retained_features=%d output=%s",
        len(expr),
        args.output,
    )


if __name__ == "__main__":
    main()
