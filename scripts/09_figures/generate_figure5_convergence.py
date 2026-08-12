"""
Generate Figure 5: MLCLA-Net convergence profile for the primary λ=0.10 run.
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
    "best_iteration": 92,
    "termination": 132,
    "objective": 0.5284,
    "modularity": 0.5266,
    "alignment": 0.0178,
}


def main():
    parser = argparse.ArgumentParser(description="Generate Figure 5 convergence profile.")
    parser.add_argument("--history", required=True)
    parser.add_argument("--validate-final", action="store_true")
    parser.add_argument(
        "--output",
        default="results/figures/Figure5_MLCLA_convergence_profile.png",
    )
    args = parser.parse_args()

    hist = load_table(args.history)
    required = {
        "iteration",
        "objective",
        "average_intralayer_modularity",
        "interlayer_alignment",
    }
    missing = required - set(hist.columns)
    if missing:
        raise ValueError(f"History table lacks columns {sorted(missing)}.")

    hist = hist.sort_values("iteration").reset_index(drop=True)
    best_idx = hist["objective"].astype(float).idxmax()
    best = hist.loc[best_idx]

    best_iteration = int(best["iteration"])
    termination = int(hist["iteration"].max())
    objective = float(best["objective"])
    modularity = float(best["average_intralayer_modularity"])
    alignment = float(best["interlayer_alignment"])

    if args.validate_final:
        errors = []
        checks = [
            (best_iteration, EXPECTED["best_iteration"], "best iteration", 0),
            (termination, EXPECTED["termination"], "termination", 0),
        ]
        for obs, exp, label, _ in checks:
            if obs != exp:
                errors.append(f"{label}={obs}, expected={exp}")

        for obs, key, label in [
            (objective, "objective", "objective"),
            (modularity, "modularity", "average intralayer modularity"),
            (alignment, "alignment", "interlayer alignment"),
        ]:
            if not math.isclose(obs, EXPECTED[key], abs_tol=5e-4, rel_tol=0):
                errors.append(f"{label}={obs:.6f}, expected={EXPECTED[key]:.4f}")

        if errors:
            raise ValueError("Final convergence validation failed:\n  " + "\n  ".join(errors))

    fig, ax = plt.subplots(figsize=(8.0, 5.0))
    ax.plot(hist["iteration"], hist["objective"], linewidth=2)
    ax.axvline(best_iteration, linestyle="--", linewidth=1.2)
    ax.scatter([best_iteration], [objective], s=55, zorder=5)

    ax.set_xlabel("Iteration")
    ax.set_ylabel("Global objective score")
    ax.set_title("MLCLA-Net convergence profile", loc="left", fontweight="bold")
    ax.grid(axis="y", linestyle="--", alpha=0.3)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax.annotate(
        f"Best iteration = {best_iteration}\n"
        f"Objective = {objective:.4f}\n"
        f"Avg. intralayer modularity = {modularity:.4f}\n"
        f"Interlayer alignment = {alignment:.4f}\n"
        f"Termination = {termination}",
        xy=(best_iteration, objective),
        xytext=(12, -12),
        textcoords="offset points",
        va="top",
        fontsize=8.5,
    )

    save_figure(fig, args.output)


if __name__ == "__main__":
    main()
