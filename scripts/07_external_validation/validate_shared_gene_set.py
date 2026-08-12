"""
Gene-level external validation of the frozen 150-gene shared set.

Welch's two-sample t-test is run across ALL genes available in the processed
external dataset. Benjamini-Hochberg correction is then applied across all
genes tested. Only after this dataset-wide correction is the frozen 150-gene
shared set extracted for reporting.

This ordering is required for the final harmonized analysis.
"""

from __future__ import annotations

from pathlib import Path
import sys
sys.path.append(str(Path(__file__).resolve().parents[1]))

import argparse
import math

import numpy as np
import pandas as pd
from scipy.stats import ttest_ind

from _utils import (
    LOGGER,
    benjamini_hochberg,
    read_table,
    write_table,
)


FINAL_DATASETS = {
    "GSE32863": {
        "disease": "LUAD",
        "case": 58,
        "control": 58,
        "matched": 147,
        "fdr_supported": 119,
        "nominal": 2,
        "not_supported": 29,
        "up": 56,
        "down": 91,
    },
    "GSE19804": {
        "disease": "LUAD",
        "case": 60,
        "control": 60,
        "matched": 144,
        "fdr_supported": 105,
        "nominal": 7,
        "not_supported": 38,
        "up": 71,
        "down": 73,
    },
    "GSE57148": {
        "disease": "COPD",
        "case": 98,
        "control": 91,
        "matched": 142,
        "fdr_supported": 82,
        "nominal": 9,
        "not_supported": 59,
        "up": 56,
        "down": 86,
    },
    "GSE76925": {
        "disease": "COPD",
        "case": 111,
        "control": 40,
        "matched": 144,
        "fdr_supported": 39,
        "nominal": 13,
        "not_supported": 98,
        "up": 93,
        "down": 51,
    },
}


def load_expression(path: str) -> pd.DataFrame:
    table = read_table(path)

    if table.empty:
        raise ValueError("Expression table is empty.")

    gene_col = table.columns[0]
    table[gene_col] = table[gene_col].astype(str).str.strip()

    if table[gene_col].duplicated().any():
        examples = (
            table.loc[
                table[gene_col].duplicated(keep=False),
                gene_col,
            ]
            .head(10)
            .tolist()
        )
        raise ValueError(
            "Processed expression matrix must contain one row per gene. "
            f"Duplicate examples: {examples}"
        )

    expr = table.set_index(gene_col)
    expr = expr.apply(pd.to_numeric, errors="coerce")
    expr.index.name = "gene"
    return expr


def load_frozen_genes(path: str, gene_col: str) -> list[str]:
    table = read_table(path)

    if gene_col not in table.columns:
        raise ValueError(
            f"Gene column {gene_col!r} not found in frozen gene file; "
            f"available={list(table.columns)}"
        )

    genes = (
        table[gene_col]
        .dropna()
        .astype(str)
        .str.strip()
    )
    genes = [g for g in genes if g]

    seen = set()
    unique = []
    for gene in genes:
        if gene not in seen:
            unique.append(gene)
            seen.add(gene)

    if len(unique) != 150:
        raise ValueError(
            f"Frozen shared-gene set contains {len(unique)} unique genes; expected 150."
        )

    return unique


def select_samples(
    expr: pd.DataFrame,
    metadata: pd.DataFrame,
    sample_col: str,
    group_col: str,
    case_label: str,
    control_label: str,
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

    case_samples = meta.loc[
        meta[group_col] == case_label,
        sample_col,
    ].tolist()
    control_samples = meta.loc[
        meta[group_col] == control_label,
        sample_col,
    ].tolist()

    missing_case = sorted(set(case_samples) - set(expr.columns))
    missing_control = sorted(set(control_samples) - set(expr.columns))

    if missing_case or missing_control:
        raise ValueError(
            "Phenotype metadata references samples absent from the expression "
            f"matrix (missing case={len(missing_case)}, "
            f"missing control={len(missing_control)})."
        )

    if set(case_samples) & set(control_samples):
        raise ValueError("Case and control sample sets overlap.")

    if len(case_samples) < 2 or len(control_samples) < 2:
        raise ValueError(
            "Welch's t-test requires at least two case and two control samples."
        )

    return case_samples, control_samples


def test_all_genes(
    expr: pd.DataFrame,
    case_samples: list[str],
    control_samples: list[str],
) -> pd.DataFrame:
    rows = []

    for gene, row in expr.iterrows():
        case_values = (
            pd.to_numeric(row[case_samples], errors="coerce")
            .dropna()
            .to_numpy(dtype=float)
        )
        control_values = (
            pd.to_numeric(row[control_samples], errors="coerce")
            .dropna()
            .to_numpy(dtype=float)
        )

        if len(case_values) < 2 or len(control_values) < 2:
            continue

        statistic, p_value = ttest_ind(
            case_values,
            control_values,
            equal_var=False,
            nan_policy="omit",
        )

        if not np.isfinite(p_value):
            continue

        case_mean = float(np.mean(case_values))
        control_mean = float(np.mean(control_values))
        log2fc = case_mean - control_mean

        rows.append({
            "gene": str(gene),
            "case_mean": case_mean,
            "control_mean": control_mean,
            "log2FC": log2fc,
            "t_statistic": float(statistic),
            "p_value": float(p_value),
        })

    out = pd.DataFrame(rows)

    if out.empty:
        raise ValueError("No genes produced valid Welch t-tests.")

    # CRITICAL: correction is across all genes tested in the external dataset.
    out["FDR"] = benjamini_hochberg(out["p_value"])

    out["direction"] = np.where(
        out["log2FC"] > 0,
        "Up",
        np.where(out["log2FC"] < 0, "Down", "No_change"),
    )

    return out.sort_values(["FDR", "p_value", "gene"]).reset_index(drop=True)


def extract_frozen_set(
    all_gene_results: pd.DataFrame,
    frozen_genes: list[str],
    dataset: str,
    disease: str,
) -> pd.DataFrame:
    indexed = all_gene_results.set_index("gene")

    rows = []
    for gene in frozen_genes:
        if gene not in indexed.index:
            rows.append({
                "dataset": dataset,
                "disease": disease,
                "gene": gene,
                "case_mean": np.nan,
                "control_mean": np.nan,
                "log2FC": np.nan,
                "t_statistic": np.nan,
                "p_value": np.nan,
                "FDR": np.nan,
                "direction": "",
                "matched": "No",
                "support": "Not_supported",
            })
            continue

        result = indexed.loc[gene]

        fdr = float(result["FDR"])
        p_value = float(result["p_value"])

        if fdr < 0.05:
            support = "FDR-supported"
        elif p_value < 0.05:
            support = "Nominal"
        else:
            support = "Not_supported"

        rows.append({
            "dataset": dataset,
            "disease": disease,
            "gene": gene,
            "case_mean": float(result["case_mean"]),
            "control_mean": float(result["control_mean"]),
            "log2FC": float(result["log2FC"]),
            "t_statistic": float(result["t_statistic"]),
            "p_value": p_value,
            "FDR": fdr,
            "direction": str(result["direction"]),
            "matched": "Yes",
            "support": support,
        })

    return pd.DataFrame(rows)


def dataset_summary(
    frozen_results: pd.DataFrame,
    dataset: str,
    disease: str,
) -> pd.DataFrame:
    matched = frozen_results["matched"].eq("Yes")
    matched_rows = frozen_results.loc[matched]

    row = {
        "dataset": dataset,
        "disease": disease,
        "shared_genes_total": len(frozen_results),
        "matched": int(matched.sum()),
        "FDR_supported": int(
            frozen_results["support"].eq("FDR-supported").sum()
        ),
        "nominal": int(
            frozen_results["support"].eq("Nominal").sum()
        ),
        "not_supported": int(
            frozen_results["support"].eq("Not_supported").sum()
        ),
        "up": int(matched_rows["direction"].eq("Up").sum()),
        "down": int(matched_rows["direction"].eq("Down").sum()),
    }

    return pd.DataFrame([row])


def validate_final(
    dataset: str,
    disease: str,
    case_samples: list[str],
    control_samples: list[str],
    summary: pd.DataFrame,
) -> None:
    if dataset not in FINAL_DATASETS:
        raise ValueError(
            f"No final checkpoint configuration is defined for {dataset!r}."
        )

    expected = FINAL_DATASETS[dataset]
    observed = summary.iloc[0]

    errors = []

    if disease != expected["disease"]:
        errors.append(
            f"disease={disease}, expected={expected['disease']}"
        )
    if len(case_samples) != expected["case"]:
        errors.append(
            f"case samples={len(case_samples)}, expected={expected['case']}"
        )
    if len(control_samples) != expected["control"]:
        errors.append(
            f"control samples={len(control_samples)}, "
            f"expected={expected['control']}"
        )

    checks = {
        "matched": "matched",
        "fdr_supported": "FDR_supported",
        "nominal": "nominal",
        "not_supported": "not_supported",
        "up": "up",
        "down": "down",
    }

    for expected_key, observed_key in checks.items():
        actual = int(observed[observed_key])
        target = int(expected[expected_key])
        if actual != target:
            errors.append(
                f"{observed_key}={actual}, expected={target}"
            )

    if errors:
        raise ValueError(
            f"{dataset} final validation failed:\n  "
            + "\n  ".join(errors)
        )


def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Validate the frozen 150-gene shared set in one independent "
            "external expression dataset."
        )
    )
    parser.add_argument("--dataset", required=True)
    parser.add_argument("--disease", required=True)
    parser.add_argument("--expression", required=True)
    parser.add_argument("--metadata", required=True)
    parser.add_argument("--shared-genes", required=True)
    parser.add_argument("--gene-col", default="gene")
    parser.add_argument("--sample-col", default="sample")
    parser.add_argument("--group-col", default="group")
    parser.add_argument("--case-label", required=True)
    parser.add_argument("--control-label", required=True)
    parser.add_argument(
        "--output-dir",
        default="results/external_validation",
    )
    parser.add_argument(
        "--validate-final-dataset",
        action="store_true",
        help="Require the final sample and shared-gene validation checkpoints.",
    )
    args = parser.parse_args()

    expr = load_expression(args.expression)
    metadata = read_table(args.metadata)
    frozen_genes = load_frozen_genes(
        args.shared_genes,
        args.gene_col,
    )

    case_samples, control_samples = select_samples(
        expr,
        metadata,
        args.sample_col,
        args.group_col,
        args.case_label,
        args.control_label,
    )

    all_gene_results = test_all_genes(
        expr,
        case_samples,
        control_samples,
    )

    frozen_results = extract_frozen_set(
        all_gene_results,
        frozen_genes,
        args.dataset,
        args.disease,
    )

    summary = dataset_summary(
        frozen_results,
        args.dataset,
        args.disease,
    )

    if args.validate_final_dataset:
        validate_final(
            args.dataset,
            args.disease,
            case_samples,
            control_samples,
            summary,
        )

    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    all_gene_path = (
        output_dir
        / f"{args.dataset}_all_gene_welch_BH_results.csv"
    )
    frozen_path = (
        output_dir
        / f"{args.dataset}_shared150_validation.csv"
    )
    summary_path = (
        output_dir
        / f"{args.dataset}_validation_summary.csv"
    )

    write_table(all_gene_results, all_gene_path)
    write_table(frozen_results, frozen_path)
    write_table(summary, summary_path)

    LOGGER.info(
        "%s validation complete: all_genes_tested=%d matched_shared=%d "
        "FDR_supported=%d nominal=%d output=%s",
        args.dataset,
        len(all_gene_results),
        int(summary.iloc[0]["matched"]),
        int(summary.iloc[0]["FDR_supported"]),
        int(summary.iloc[0]["nominal"]),
        frozen_path,
    )


if __name__ == "__main__":
    main()
