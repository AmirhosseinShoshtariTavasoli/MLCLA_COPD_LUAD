"""
Differential-expression analysis for GSE38974 COPD versus control.

Run separately for the processed miRNA and mRNA-derived gene matrices.
"""

from __future__ import annotations

from pathlib import Path
import sys
sys.path.append(str(Path(__file__).resolve().parents[1]))

import argparse

from _de_utils import run_and_write


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Run COPD versus control Welch differential-expression analysis."
    )
    parser.add_argument("--expression", required=True)
    parser.add_argument("--metadata", required=True)
    parser.add_argument(
        "--modality",
        required=True,
        choices=["miRNA", "mRNA"],
    )
    parser.add_argument("--sample-col", default="sample")
    parser.add_argument("--group-col", default="group")
    parser.add_argument("--case-label", default="COPD")
    parser.add_argument("--control-label", default="control")
    parser.add_argument("--fdr-threshold", type=float, default=0.05)
    parser.add_argument("--top-n", type=int, default=50)
    parser.add_argument(
        "--output-dir",
        default="results/differential_expression",
    )
    parser.add_argument("--output-prefix", default=None)
    parser.add_argument(
        "--require-all-metadata-samples",
        action="store_true",
        help=(
            "Fail if any phenotype sample for the requested groups is absent "
            "from the expression matrix. Otherwise unmatched samples are "
            "recorded in the alignment audit and excluded."
        ),
    )
    parser.add_argument(
        "--validate-final",
        action="store_true",
        help=(
            "Require the final S2.2 tested-feature, FDR-significant, up, "
            "and down counts."
        ),
    )
    args = parser.parse_args()

    prefix = args.output_prefix or f"COPD_{args.modality}_DE"

    run_and_write(
        disease="COPD",
        modality=args.modality,
        expression=args.expression,
        metadata=args.metadata,
        sample_col=args.sample_col,
        group_col=args.group_col,
        case_label=args.case_label,
        control_label=args.control_label,
        fdr_threshold=args.fdr_threshold,
        output_dir=args.output_dir,
        output_prefix=prefix,
        top_n=args.top_n,
        require_all_metadata_samples=args.require_all_metadata_samples,
        validate_final=args.validate_final,
    )


if __name__ == "__main__":
    main()
