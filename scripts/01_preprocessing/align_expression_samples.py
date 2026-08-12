"""
Align processed miRNA and mRNA expression matrices by sample identifier.

Optional phenotype filtering can be used to create matched primary-tumor
matrices for LUAD network reconstruction or matched COPD/control matrices.
"""

from __future__ import annotations

from pathlib import Path
import sys
sys.path.append(str(Path(__file__).resolve().parents[1]))

import argparse

import pandas as pd

from _preprocessing_utils import load_feature_matrix, write_expression
from _utils import LOGGER, read_table, write_table


def main():
    parser = argparse.ArgumentParser(
        description="Align processed miRNA and mRNA matrices by sample."
    )
    parser.add_argument("--mirna", required=True)
    parser.add_argument("--mrna", required=True)
    parser.add_argument("--metadata", default=None)
    parser.add_argument("--sample-col", default="sample")
    parser.add_argument("--group-col", default="group")
    parser.add_argument(
        "--keep-group",
        action="append",
        default=[],
        help="Optional repeatable phenotype value to retain.",
    )
    parser.add_argument(
        "--mirna-output",
        required=True,
    )
    parser.add_argument(
        "--mrna-output",
        required=True,
    )
    parser.add_argument(
        "--manifest-output",
        default="results/intermediate/preprocessing/sample_alignment_manifest.csv",
    )
    args = parser.parse_args()

    mirna = load_feature_matrix(args.mirna, 0)
    mrna = load_feature_matrix(args.mrna, 0)

    eligible = None

    if args.metadata:
        meta = read_table(args.metadata).copy()

        for col in (args.sample_col, args.group_col):
            if col not in meta.columns:
                raise ValueError(
                    f"Metadata column {col!r} not found; "
                    f"available={list(meta.columns)}"
                )

        meta[args.sample_col] = meta[args.sample_col].astype(str).str.strip()
        meta[args.group_col] = meta[args.group_col].astype(str)

        if meta[args.sample_col].duplicated().any():
            raise ValueError("Metadata contains duplicate sample identifiers.")

        if args.keep_group:
            meta = meta.loc[
                meta[args.group_col].isin(args.keep_group)
            ]

        eligible = set(meta[args.sample_col])

    shared = [
        sample
        for sample in mirna.columns.astype(str)
        if sample in set(mrna.columns.astype(str))
    ]

    if eligible is not None:
        shared = [sample for sample in shared if sample in eligible]

    if len(shared) < 3:
        raise ValueError(
            f"Only {len(shared)} matched samples remain after alignment/filtering."
        )

    mirna = mirna.loc[:, shared]
    mrna = mrna.loc[:, shared]

    manifest = pd.DataFrame({
        "sample": shared,
        "retained_for_matched_analysis": "Yes",
    })

    write_expression(mirna, args.mirna_output, "miRNA")
    write_expression(mrna, args.mrna_output, "gene")
    write_table(manifest, args.manifest_output)

    LOGGER.info(
        "Matched miRNA/mRNA matrices saved: samples=%d",
        len(shared),
    )


if __name__ == "__main__":
    main()
