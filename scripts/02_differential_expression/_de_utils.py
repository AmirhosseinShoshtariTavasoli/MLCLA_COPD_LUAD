"""
Shared differential-expression helpers for the MLCLA-Net discovery datasets.

Statistical design:
  - Welch's two-sample t-test
  - effect = mean(case) - mean(control) on the supplied normalized log2 scale
  - Benjamini-Hochberg adjustment across all successfully tested features
  - FDR significance threshold = 0.05 by default
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import ttest_ind

from _utils import LOGGER, benjamini_hochberg, read_table, write_table


FINAL_EXPECTED = {
    ("COPD", "miRNA"): {
        "tested_features": 378,
        "significant": 112,
        "up": 58,
        "down": 54,
    },
    ("COPD", "mRNA"): {
        "tested_features": 15641,
        "significant": 1847,
        "up": 975,
        "down": 872,
    },
    ("LUAD", "miRNA"): {
        "tested_features": 1046,
        "significant": 245,
        "up": 132,
        "down": 113,
    },
    ("LUAD", "mRNA"): {
        "tested_features": 19203,
        "significant": 3972,
        "up": 2050,
        "down": 1922,
    },
}


def load_expression(path: str | Path) -> pd.DataFrame:
    table = read_table(path).copy()

    if table.empty:
        raise ValueError(f"Expression table is empty: {path}")

    feature_col = table.columns[0]
    table[feature_col] = table[feature_col].astype(str).str.strip()

    if (table[feature_col] == "").any():
        raise ValueError("Expression matrix contains empty feature identifiers.")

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
            "Differential-expression input must contain one row per feature. "
            f"Duplicate examples: {examples}"
        )

    expr = table.set_index(feature_col)
    expr = expr.apply(pd.to_numeric, errors="coerce")
    expr.index.name = "feature"
    return expr


def select_groups(
    expr: pd.DataFrame,
    metadata: pd.DataFrame,
    sample_col: str,
    group_col: str,
    case_label: str,
    control_label: str,
    require_all_metadata_samples: bool = False,
):
    for col in (sample_col, group_col):
        if col not in metadata.columns:
            raise ValueError(
                f"Metadata column {col!r} not found; "
                f"available={list(metadata.columns)}"
            )

    meta = metadata[[sample_col, group_col]].copy()
    meta[sample_col] = meta[sample_col].astype(str).str.strip()
    meta[group_col] = meta[group_col].astype(str)

    if meta[sample_col].duplicated().any():
        raise ValueError("Metadata contains duplicate sample identifiers.")

    case_requested = meta.loc[
        meta[group_col] == case_label,
        sample_col,
    ].tolist()
    control_requested = meta.loc[
        meta[group_col] == control_label,
        sample_col,
    ].tolist()

    if not case_requested:
        raise ValueError(
            f"No metadata samples have case label {case_label!r}."
        )
    if not control_requested:
        raise ValueError(
            f"No metadata samples have control label {control_label!r}."
        )

    expression_samples = set(map(str, expr.columns))
    case_samples = [s for s in case_requested if s in expression_samples]
    control_samples = [s for s in control_requested if s in expression_samples]

    missing_case = sorted(set(case_requested) - expression_samples)
    missing_control = sorted(set(control_requested) - expression_samples)

    if require_all_metadata_samples and (missing_case or missing_control):
        raise ValueError(
            "Metadata references phenotype samples absent from the expression "
            f"matrix (missing case={len(missing_case)}, "
            f"missing control={len(missing_control)})."
        )

    if set(case_samples) & set(control_samples):
        raise ValueError("Case and control sample sets overlap.")

    if len(case_samples) < 2 or len(control_samples) < 2:
        raise ValueError(
            "Welch's t-test requires at least two retained samples per group."
        )

    audit = pd.DataFrame([{
        "case_label": case_label,
        "control_label": control_label,
        "case_requested": len(case_requested),
        "control_requested": len(control_requested),
        "case_retained": len(case_samples),
        "control_retained": len(control_samples),
        "case_missing_from_expression": len(missing_case),
        "control_missing_from_expression": len(missing_control),
        "missing_case_samples": ";".join(missing_case),
        "missing_control_samples": ";".join(missing_control),
    }])

    return case_samples, control_samples, audit


def run_welch_de(
    expr: pd.DataFrame,
    case_samples: list[str],
    control_samples: list[str],
    fdr_threshold: float = 0.05,
) -> pd.DataFrame:
    """
    Test every feature with enough non-missing data in both groups.

    BH adjustment is applied once, across the complete set of successfully
    tested features.
    """
    rows = []

    for feature, values in expr.iterrows():
        case = (
            pd.to_numeric(values[case_samples], errors="coerce")
            .dropna()
            .to_numpy(dtype=float)
        )
        control = (
            pd.to_numeric(values[control_samples], errors="coerce")
            .dropna()
            .to_numpy(dtype=float)
        )

        if len(case) < 2 or len(control) < 2:
            continue

        statistic, p_value = ttest_ind(
            case,
            control,
            equal_var=False,
            nan_policy="omit",
        )

        if not np.isfinite(p_value):
            continue

        case_mean = float(np.mean(case))
        control_mean = float(np.mean(control))
        effect = case_mean - control_mean

        rows.append({
            "feature": str(feature),
            "case_n": len(case),
            "control_n": len(control),
            "case_mean": case_mean,
            "control_mean": control_mean,
            "log2FC": effect,
            "t_statistic": float(statistic),
            "p_value": float(p_value),
        })

    out = pd.DataFrame(rows)

    if out.empty:
        raise ValueError("No features produced valid Welch tests.")

    out["FDR"] = benjamini_hochberg(out["p_value"])

    out["significant"] = out["FDR"].le(fdr_threshold)
    out["direction"] = np.where(
        out["log2FC"] > 0,
        "Up",
        np.where(out["log2FC"] < 0, "Down", "No_change"),
    )

    # Direction labels are reported for all features; significance is separate.
    out["DE_status"] = np.where(
        out["significant"] & out["log2FC"].gt(0),
        "Up",
        np.where(
            out["significant"] & out["log2FC"].lt(0),
            "Down",
            "Not_significant",
        ),
    )

    return out.sort_values(
        ["FDR", "p_value", "feature"]
    ).reset_index(drop=True)


def build_summary(
    results: pd.DataFrame,
    disease: str,
    modality: str,
    case_label: str,
    control_label: str,
    fdr_threshold: float,
) -> pd.DataFrame:
    significant = results["significant"]

    return pd.DataFrame([{
        "disease": disease,
        "modality": modality,
        "comparison": f"{case_label} vs {control_label}",
        "tested_features": len(results),
        "FDR_threshold": fdr_threshold,
        "FDR_significant": int(significant.sum()),
        "up": int((results["DE_status"] == "Up").sum()),
        "down": int((results["DE_status"] == "Down").sum()),
        "not_significant": int((results["DE_status"] == "Not_significant").sum()),
    }])


def validate_final_summary(
    summary: pd.DataFrame,
    disease: str,
    modality: str,
) -> None:
    key = (disease, modality)

    if key not in FINAL_EXPECTED:
        raise ValueError(
            f"No final checkpoint is defined for {disease} {modality}."
        )

    expected = FINAL_EXPECTED[key]
    row = summary.iloc[0]

    observed = {
        "tested_features": int(row["tested_features"]),
        "significant": int(row["FDR_significant"]),
        "up": int(row["up"]),
        "down": int(row["down"]),
    }

    errors = [
        f"{metric}={observed[metric]}, expected={target}"
        for metric, target in expected.items()
        if observed[metric] != target
    ]

    if errors:
        raise ValueError(
            f"{disease} {modality} final DE validation failed:\n  "
            + "\n  ".join(errors)
        )


def run_and_write(
    *,
    disease: str,
    modality: str,
    expression: str,
    metadata: str,
    sample_col: str,
    group_col: str,
    case_label: str,
    control_label: str,
    fdr_threshold: float,
    output_dir: str,
    output_prefix: str,
    top_n: int,
    require_all_metadata_samples: bool,
    validate_final: bool,
) -> None:
    if not 0.0 < fdr_threshold <= 1.0:
        raise ValueError("FDR threshold must be in (0, 1].")
    if top_n <= 0:
        raise ValueError("top_n must be positive.")

    expr = load_expression(expression)
    meta = read_table(metadata)

    case_samples, control_samples, alignment_audit = select_groups(
        expr,
        meta,
        sample_col,
        group_col,
        case_label,
        control_label,
        require_all_metadata_samples=require_all_metadata_samples,
    )

    results = run_welch_de(
        expr,
        case_samples,
        control_samples,
        fdr_threshold=fdr_threshold,
    )

    summary = build_summary(
        results,
        disease,
        modality,
        case_label,
        control_label,
        fdr_threshold,
    )

    alignment_audit.insert(0, "disease", disease)
    alignment_audit.insert(1, "modality", modality)

    if validate_final:
        if not np.isclose(fdr_threshold, 0.05):
            raise ValueError(
                "--validate-final requires --fdr-threshold 0.05."
            )
        validate_final_summary(
            summary,
            disease,
            modality,
        )

    significant = (
        results.loc[results["significant"]]
        .copy()
        .reset_index(drop=True)
    )

    top = (
        results.head(min(top_n, len(results)))
        .copy()
        .reset_index(drop=True)
    )

    output_dir_path = Path(output_dir)
    output_dir_path.mkdir(parents=True, exist_ok=True)

    write_table(
        results,
        output_dir_path / f"{output_prefix}_all_features.csv",
    )
    write_table(
        significant,
        output_dir_path / f"{output_prefix}_FDR_significant.csv",
    )
    write_table(
        top,
        output_dir_path / f"{output_prefix}_top{top_n}_by_FDR.csv",
    )
    write_table(
        summary,
        output_dir_path / f"{output_prefix}_summary.csv",
    )
    write_table(
        alignment_audit,
        output_dir_path / f"{output_prefix}_sample_alignment_audit.csv",
    )

    LOGGER.info(
        "%s %s DE complete: tested=%d FDR<=%g=%d up=%d down=%d",
        disease,
        modality,
        int(summary.iloc[0]["tested_features"]),
        fdr_threshold,
        int(summary.iloc[0]["FDR_significant"]),
        int(summary.iloc[0]["up"]),
        int(summary.iloc[0]["down"]),
    )
