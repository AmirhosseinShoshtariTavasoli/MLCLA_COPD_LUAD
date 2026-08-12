"""
Generate Figure 6: sensitivity of MLCLA-Net to interlayer coupling λ.

Average intralayer modularity and interlayer alignment are shown separately.
Global objective values are intentionally not compared visually across λ
because λ directly contributes to the objective.
"""

from __future__ import annotations

from pathlib import Path
import sys
sys.path.append(str(Path(__file__).resolve().parents[1]))

import argparse
import math
import pandas as pd
import matplotlib.pyplot as plt

from _figure_utils import load_table, save_figure


EXPECTED = {
    0.10: (0.5266, 0.0178, 0),
    0.25: (0.5266, 0.1200, 0),
    0.50: (0.3583, 0.4467, 0),
    1.00: (0.2074, 1.0000, 0),
}


def main():
    parser = argparse.ArgumentParser(description="Generate Figure 6 lambda sensitivity.")
    parser.add_argument("--input", required=True)
    parser.add_argument("--validate-final", action="store_true")
    parser.add_argument(
        "--output",
        default="results/figures/Figure6_lambda_sensitivity.png",
    )
    args = parser.parse_args()

    df = load_table(args.input).copy()
    aliases = {
        "lambda": ["lambda", "interlayer_lambda", "λ"],
        "mod": ["average_intralayer_modularity", "avg_intralayer_modularity"],
        "align": ["interlayer_alignment", "internal_alignment"],
        "qual": ["qualifying_communities"],
    }

    cols = {}
    for key, candidates in aliases.items():
        for c in candidates:
            if c in df.columns:
                cols[key] = c
                break
        if key not in cols:
            raise ValueError(f"Missing column for {key}; tried {candidates}")

    df[cols["lambda"]] = pd.to_numeric(df[cols["lambda"]])
    df = df.sort_values(cols["lambda"])

    if args.validate_final:
        errors = []
        for lam, (mod, align, qual) in EXPECTED.items():
            row = df.loc[df[cols["lambda"]].round(6) == round(lam, 6)]
            if len(row) != 1:
                errors.append(f"λ={lam}: expected exactly one row")
                continue
            row = row.iloc[0]
            if not math.isclose(float(row[cols["mod"]]), mod, abs_tol=5e-4, rel_tol=0):
                errors.append(f"λ={lam}: modularity mismatch")
            if not math.isclose(float(row[cols["align"]]), align, abs_tol=5e-4, rel_tol=0):
                errors.append(f"λ={lam}: alignment mismatch")
            if int(row[cols["qual"]]) != qual:
                errors.append(f"λ={lam}: qualifying-community count mismatch")
        if errors:
            raise ValueError("Final sensitivity validation failed:\n  " + "\n  ".join(errors))

    fig, ax = plt.subplots(figsize=(7.8, 5.0))
    ax.plot(
        df[cols["lambda"]],
        df[cols["mod"]],
        marker="o",
        linewidth=2,
        label="Average intralayer modularity",
    )
    ax.plot(
        df[cols["lambda"]],
        df[cols["align"]],
        marker="s",
        linewidth=2,
        label="Interlayer alignment",
    )
    ax.set_xlabel("Interlayer coupling λ")
    ax.set_ylabel("Metric value")
    ax.set_xticks(df[cols["lambda"]])
    ax.set_ylim(bottom=0)
    ax.grid(axis="y", linestyle="--", alpha=0.3)
    ax.legend()
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.set_title(
        "Sensitivity of MLCLA-Net to interlayer coupling",
        loc="left",
        fontweight="bold",
    )
    ax.text(
        0.02, 0.02,
        "No tested λ produced a qualifying community.",
        transform=ax.transAxes,
        fontsize=8.5,
        va="bottom",
    )

    save_figure(fig, args.output)


if __name__ == "__main__":
    main()
