"""
Combine the four disease/modality differential-expression summary files.
"""

from __future__ import annotations

from pathlib import Path
import sys
sys.path.append(str(Path(__file__).resolve().parents[1]))

import argparse
import pandas as pd

from _utils import LOGGER, read_table, write_table


FINAL_ROWS = {
    ("COPD", "miRNA"): (378, 112, 58, 54),
    ("COPD", "mRNA"): (15641, 1847, 975, 872),
    ("LUAD", "miRNA"): (1046, 245, 132, 113),
    ("LUAD", "mRNA"): (19203, 3972, 2050, 1922),
}


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Combine COPD/LUAD miRNA/mRNA DE summaries."
    )
    parser.add_argument(
        "--summary",
        action="append",
        required=True,
        help="Repeat for each *_summary.csv file.",
    )
    parser.add_argument(
        "--output",
        default="results/differential_expression/differential_expression_summary.csv",
    )
    parser.add_argument(
        "--validate-final",
        action="store_true",
    )
    args = parser.parse_args()

    frames = [read_table(path) for path in args.summary]
    out = pd.concat(frames, ignore_index=True)

    required = {
        "disease",
        "modality",
        "tested_features",
        "FDR_threshold",
        "FDR_significant",
        "up",
        "down",
    }
    missing = required - set(out.columns)
    if missing:
        raise ValueError(
            f"Summary inputs lack columns {sorted(missing)}."
        )

    if out[["disease", "modality"]].duplicated().any():
        raise ValueError("Duplicate disease/modality summary rows supplied.")

    if args.validate_final:
        if set(map(tuple, out[["disease", "modality"]].to_numpy())) != set(FINAL_ROWS):
            raise ValueError(
                "Final validation requires exactly COPD/LUAD x miRNA/mRNA."
            )

        errors = []
        for (disease, modality), expected in FINAL_ROWS.items():
            row = out.loc[
                (out["disease"] == disease)
                & (out["modality"] == modality)
            ].iloc[0]

            observed = (
                int(row["tested_features"]),
                int(row["FDR_significant"]),
                int(row["up"]),
                int(row["down"]),
            )
            if observed != expected:
                errors.append(
                    f"{disease} {modality}: observed={observed}, expected={expected}"
                )

            if abs(float(row["FDR_threshold"]) - 0.05) > 1e-12:
                errors.append(
                    f"{disease} {modality}: FDR threshold is not 0.05."
                )

        if errors:
            raise ValueError(
                "Final differential-expression summary validation failed:\n  "
                + "\n  ".join(errors)
            )

    order = pd.Categorical(
        out["disease"] + "_" + out["modality"],
        categories=[
            "COPD_miRNA",
            "COPD_mRNA",
            "LUAD_miRNA",
            "LUAD_mRNA",
        ],
        ordered=True,
    )
    out = (
        out.assign(_order=order)
        .sort_values("_order")
        .drop(columns="_order")
        .reset_index(drop=True)
    )

    write_table(out, args.output)
    LOGGER.info(
        "Saved combined differential-expression summary: %s",
        args.output,
    )


if __name__ == "__main__":
    main()
