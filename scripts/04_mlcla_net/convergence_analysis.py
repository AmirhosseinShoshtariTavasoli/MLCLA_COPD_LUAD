"""
Generate the MLCLA-Net convergence profile from optimization history.

The best iteration is derived from the maximum recorded global objective unless
an explicit iteration is supplied. Optional validation can be used for the
final primary manuscript run.
"""

from __future__ import annotations

from pathlib import Path
import sys
sys.path.append(str(Path(__file__).resolve().parents[1]))

import argparse
import math

import matplotlib.pyplot as plt
import pandas as pd

from _utils import LOGGER, read_table


PRIMARY_EXPECTED = {
    "best_iteration": 92,
    "termination_iteration": 132,
    "objective": 0.5284,
    "average_intralayer_modularity": 0.5266,
    "interlayer_alignment": 0.0178,
}


def numeric_series(df: pd.DataFrame, col: str) -> pd.Series:
    if col not in df.columns:
        raise ValueError(f"Required history column not found: {col}")
    x = pd.to_numeric(df[col], errors="coerce")
    if x.isna().all():
        raise ValueError(f"History column contains no numeric values: {col}")
    return x


def close_enough(a: float, b: float, tol: float = 5e-5) -> bool:
    return math.isclose(float(a), float(b), rel_tol=0.0, abs_tol=tol)


def main() -> None:
    parser = argparse.ArgumentParser(description="Plot MLCLA-Net convergence profile.")
    parser.add_argument("--history", required=True)
    parser.add_argument("--iteration-col", default="iteration")
    parser.add_argument("--objective-col", default="objective")
    parser.add_argument("--modularity-col", default="average_intralayer_modularity")
    parser.add_argument("--alignment-col", default="interlayer_alignment")
    parser.add_argument("--best-iteration", type=int)
    parser.add_argument(
        "--output",
        default="results/figures/Figure5_MLCLA_convergence_profile.png",
    )
    parser.add_argument(
        "--validate-primary",
        action="store_true",
        help="Require the final primary-run checkpoints (92/132/0.5284/0.5266/0.0178).",
    )
    args = parser.parse_args()

    hist = read_table(args.history).copy()
    if hist.empty:
        raise ValueError("Optimization-history file is empty.")

    iterations = numeric_series(hist, args.iteration_col)
    objectives = numeric_series(hist, args.objective_col)

    valid = iterations.notna() & objectives.notna()
    hist = hist.loc[valid].copy()
    hist[args.iteration_col] = iterations.loc[valid].astype(int)
    hist[args.objective_col] = objectives.loc[valid].astype(float)
    hist = hist.sort_values(args.iteration_col).drop_duplicates(args.iteration_col, keep="last")

    if args.best_iteration is None:
        best_idx = hist[args.objective_col].idxmax()
    else:
        matches = hist.index[hist[args.iteration_col] == args.best_iteration]
        if len(matches) != 1:
            raise ValueError(f"Best iteration {args.best_iteration} is not uniquely present in history.")
        best_idx = matches[0]

    best = hist.loc[best_idx]
    best_iteration = int(best[args.iteration_col])
    best_objective = float(best[args.objective_col])
    termination_iteration = int(hist[args.iteration_col].max())

    modularity = None
    alignment = None
    if args.modularity_col in hist.columns:
        value = pd.to_numeric(pd.Series([best[args.modularity_col]]), errors="coerce").iloc[0]
        if pd.notna(value):
            modularity = float(value)
    if args.alignment_col in hist.columns:
        value = pd.to_numeric(pd.Series([best[args.alignment_col]]), errors="coerce").iloc[0]
        if pd.notna(value):
            alignment = float(value)

    if args.validate_primary:
        errors = []
        if best_iteration != PRIMARY_EXPECTED["best_iteration"]:
            errors.append(f"best iteration {best_iteration} != 92")
        if termination_iteration != PRIMARY_EXPECTED["termination_iteration"]:
            errors.append(f"termination iteration {termination_iteration} != 132")
        if not close_enough(best_objective, PRIMARY_EXPECTED["objective"]):
            errors.append(f"best objective {best_objective:.6f} != 0.5284")
        if modularity is None or not close_enough(modularity, PRIMARY_EXPECTED["average_intralayer_modularity"]):
            errors.append(f"best average intralayer modularity {modularity!r} != 0.5266")
        if alignment is None or not close_enough(alignment, PRIMARY_EXPECTED["interlayer_alignment"]):
            errors.append(f"best interlayer alignment {alignment!r} != 0.0178")
        if errors:
            raise ValueError("Primary convergence validation failed:\n  " + "\n  ".join(errors))

    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(figsize=(7.2, 4.6))
    ax.plot(hist[args.iteration_col], hist[args.objective_col], linewidth=2)
    ax.axvline(best_iteration, linestyle="--", linewidth=1.4)
    ax.scatter([best_iteration], [best_objective], s=65, zorder=5)

    ax.set_xlabel("Iteration")
    ax.set_ylabel("Global objective score")
    ax.set_title("MLCLA-Net convergence profile", loc="left", fontweight="bold")
    ax.grid(axis="y", linestyle="--", alpha=0.35)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    annotation = [
        f"Best iteration = {best_iteration}",
        f"Best objective = {best_objective:.4f}",
    ]
    if modularity is not None:
        annotation.append(f"Avg. modularity = {modularity:.4f}")
    if alignment is not None:
        annotation.append(f"Interlayer alignment = {alignment:.4f}")
    annotation.append(f"Termination = {termination_iteration}")

    ax.annotate(
        "\n".join(annotation),
        xy=(best_iteration, best_objective),
        xytext=(12, -15),
        textcoords="offset points",
        va="top",
        fontsize=9,
    )

    fig.savefig(args.output, dpi=600, bbox_inches="tight")
    plt.close(fig)

    LOGGER.info(
        "Saved convergence figure: %s | best_iteration=%d | termination=%d | objective=%.4f",
        args.output,
        best_iteration,
        termination_iteration,
        best_objective,
    )


if __name__ == "__main__":
    main()
