"""
Summarize external validation across the four independent GEO cohorts.

Outputs include:
  - dataset-level support counts;
  - repeated support for each frozen shared gene;
  - cross-disease support;
  - all-four-dataset FDR-supported genes;
  - within-disease directional concordance.
"""

from __future__ import annotations

from pathlib import Path
import sys
sys.path.append(str(Path(__file__).resolve().parents[1]))

import argparse
import math

import numpy as np
import pandas as pd

from _utils import LOGGER, read_table, write_table


FINAL_DATASET_ORDER = [
    "GSE32863",
    "GSE19804",
    "GSE57148",
    "GSE76925",
]

DATASET_DISEASE = {
    "GSE32863": "LUAD",
    "GSE19804": "LUAD",
    "GSE57148": "COPD",
    "GSE76925": "COPD",
}

FINAL_DATASET_COUNTS = {
    "GSE32863": {
        "matched": 147,
        "FDR_supported": 119,
        "nominal": 2,
        "not_supported": 29,
        "up": 56,
        "down": 91,
    },
    "GSE19804": {
        "matched": 144,
        "FDR_supported": 105,
        "nominal": 7,
        "not_supported": 38,
        "up": 71,
        "down": 73,
    },
    "GSE57148": {
        "matched": 142,
        "FDR_supported": 82,
        "nominal": 9,
        "not_supported": 59,
        "up": 56,
        "down": 86,
    },
    "GSE76925": {
        "matched": 144,
        "FDR_supported": 39,
        "nominal": 13,
        "not_supported": 98,
        "up": 93,
        "down": 51,
    },
}

FINAL_DIRECTIONAL = {
    "LUAD": {
        "dataset_a": "GSE19804",
        "dataset_b": "GSE32863",
        "genes_compared": 141,
        "concordant": 116,
        "percent": 82.27,
    },
    "COPD": {
        "dataset_a": "GSE57148",
        "dataset_b": "GSE76925",
        "genes_compared": 137,
        "concordant": 66,
        "percent": 48.18,
    },
}

FINAL_ALL_FOUR_GENES = {
    "CXCL12",
    "CLIC4",
    "ZEB2",
    "EPS8",
    "LMNB2",
    "PSMD4",
    "RPL12",
    "MRPS26",
    "RPL18",
    "FAM189B",
    "TALDO1",
    "RPS14",
    "SOD1",
}


def parse_results(values: list[str]) -> dict[str, str]:
    result = {}

    for value in values:
        if "=" not in value:
            raise ValueError(
                "--result must use DATASET=PATH syntax."
            )
        dataset, path = value.split("=", 1)
        dataset = dataset.strip()
        path = path.strip()

        if dataset in result:
            raise ValueError(
                f"Duplicate result supplied for {dataset}."
            )

        result[dataset] = path

    return result


def load_result(
    dataset: str,
    path: str,
    frozen_genes: list[str],
) -> pd.DataFrame:
    table = read_table(path).copy()

    required = {
        "dataset",
        "disease",
        "gene",
        "log2FC",
        "FDR",
        "direction",
        "matched",
        "support",
    }
    missing = required - set(table.columns)
    if missing:
        raise ValueError(
            f"{dataset}: result file lacks columns {sorted(missing)}"
        )

    if set(table["dataset"].astype(str)) != {dataset}:
        raise ValueError(
            f"{dataset}: internal dataset column does not match filename mapping."
        )

    if len(table) != len(frozen_genes):
        raise ValueError(
            f"{dataset}: expected {len(frozen_genes)} frozen-gene rows; "
            f"observed {len(table)}."
        )

    if table["gene"].duplicated().any():
        raise ValueError(
            f"{dataset}: duplicate gene rows found."
        )

    if set(table["gene"].astype(str)) != set(frozen_genes):
        raise ValueError(
            f"{dataset}: result genes do not exactly match the frozen set."
        )

    return table


def dataset_summary(
    dataset: str,
    table: pd.DataFrame,
) -> dict:
    matched = table["matched"].eq("Yes")
    matched_rows = table.loc[matched]

    return {
        "dataset": dataset,
        "disease": DATASET_DISEASE[dataset],
        "shared_genes_total": len(table),
        "matched": int(matched.sum()),
        "FDR_supported": int(
            table["support"].eq("FDR-supported").sum()
        ),
        "nominal": int(
            table["support"].eq("Nominal").sum()
        ),
        "not_supported": int(
            table["support"].eq("Not_supported").sum()
        ),
        "up": int(matched_rows["direction"].eq("Up").sum()),
        "down": int(matched_rows["direction"].eq("Down").sum()),
    }


def directional_concordance(
    disease: str,
    dataset_a: str,
    dataset_b: str,
    a: pd.DataFrame,
    b: pd.DataFrame,
) -> dict:
    left = (
        a.loc[
            a["matched"].eq("Yes"),
            ["gene", "log2FC"],
        ]
        .rename(columns={"log2FC": "log2FC_A"})
    )
    right = (
        b.loc[
            b["matched"].eq("Yes"),
            ["gene", "log2FC"],
        ]
        .rename(columns={"log2FC": "log2FC_B"})
    )

    merged = left.merge(
        right,
        on="gene",
        how="inner",
        validate="one_to_one",
    )

    # Zero effects do not have a positive/negative direction.
    merged = merged.loc[
        merged["log2FC_A"].ne(0)
        & merged["log2FC_B"].ne(0)
    ].copy()

    concordant = (
        np.sign(merged["log2FC_A"])
        == np.sign(merged["log2FC_B"])
    )

    n = len(merged)
    c = int(concordant.sum())
    pct = (100.0 * c / n) if n else np.nan

    return {
        "disease": disease,
        "dataset_A": dataset_a,
        "dataset_B": dataset_b,
        "genes_compared": n,
        "concordant_genes": c,
        "concordance_percent": pct,
    }


def repeated_support(
    frozen_genes: list[str],
    results: dict[str, pd.DataFrame],
) -> pd.DataFrame:
    rows = []

    for gene in frozen_genes:
        matched_datasets = []
        fdr_datasets = []
        abs_effects = []

        per_dataset = {}

        for dataset in FINAL_DATASET_ORDER:
            row = (
                results[dataset]
                .set_index("gene")
                .loc[gene]
            )

            matched = row["matched"] == "Yes"
            fdr_supported = row["support"] == "FDR-supported"

            if matched:
                matched_datasets.append(dataset)
                if pd.notna(row["log2FC"]):
                    abs_effects.append(abs(float(row["log2FC"])))

            if fdr_supported:
                fdr_datasets.append(dataset)

            per_dataset[f"{dataset}_matched"] = "Yes" if matched else "No"
            per_dataset[f"{dataset}_FDR_supported"] = (
                "Yes" if fdr_supported else "No"
            )
            per_dataset[f"{dataset}_log2FC"] = (
                float(row["log2FC"])
                if pd.notna(row["log2FC"])
                else np.nan
            )

        luad_fdr = any(
            dataset in fdr_datasets
            for dataset in ("GSE32863", "GSE19804")
        )
        copd_fdr = any(
            dataset in fdr_datasets
            for dataset in ("GSE57148", "GSE76925")
        )

        rows.append({
            "gene": gene,
            "matched_datasets_N": len(matched_datasets),
            "matched_datasets": ";".join(matched_datasets),
            "FDR_datasets_N": len(fdr_datasets),
            "FDR_supported_datasets": ";".join(fdr_datasets),
            "at_least_1_LUAD_FDR": "Yes" if luad_fdr else "No",
            "at_least_1_COPD_FDR": "Yes" if copd_fdr else "No",
            "cross_disease_FDR_support": (
                "Yes" if luad_fdr and copd_fdr else "No"
            ),
            "FDR_in_all_4": (
                "Yes" if len(fdr_datasets) == 4 else "No"
            ),
            "mean_abs_log2FC": (
                float(np.mean(abs_effects))
                if abs_effects
                else np.nan
            ),
            **per_dataset,
        })

    return pd.DataFrame(rows)


def validate_final(
    dataset_summary_table: pd.DataFrame,
    directional: pd.DataFrame,
    repeated: pd.DataFrame,
) -> None:
    errors = []

    for dataset, expected in FINAL_DATASET_COUNTS.items():
        row = dataset_summary_table.loc[
            dataset_summary_table["dataset"] == dataset
        ]
        if len(row) != 1:
            errors.append(
                f"{dataset}: expected one dataset-summary row."
            )
            continue

        row = row.iloc[0]

        for metric, target in expected.items():
            actual = int(row[metric])
            if actual != target:
                errors.append(
                    f"{dataset} {metric}={actual}, expected={target}"
                )

    for disease, expected in FINAL_DIRECTIONAL.items():
        row = directional.loc[
            directional["disease"] == disease
        ]
        if len(row) != 1:
            errors.append(
                f"{disease}: expected one directional-concordance row."
            )
            continue

        row = row.iloc[0]

        if int(row["genes_compared"]) != expected["genes_compared"]:
            errors.append(
                f"{disease} genes_compared={int(row['genes_compared'])}, "
                f"expected={expected['genes_compared']}"
            )
        if int(row["concordant_genes"]) != expected["concordant"]:
            errors.append(
                f"{disease} concordant={int(row['concordant_genes'])}, "
                f"expected={expected['concordant']}"
            )
        if not math.isclose(
            float(row["concordance_percent"]),
            expected["percent"],
            rel_tol=0.0,
            abs_tol=0.01,
        ):
            errors.append(
                f"{disease} concordance="
                f"{float(row['concordance_percent']):.4f}, "
                f"expected={expected['percent']:.2f}"
            )

    cross_disease_n = int(
        repeated["cross_disease_FDR_support"]
        .eq("Yes")
        .sum()
    )
    if cross_disease_n != 82:
        errors.append(
            f"cross-disease FDR-supported genes={cross_disease_n}, expected=82"
        )

    all_four = set(
        repeated.loc[
            repeated["FDR_in_all_4"].eq("Yes"),
            "gene",
        ]
    )
    if all_four != FINAL_ALL_FOUR_GENES:
        errors.append(
            "all-four FDR-supported gene set differs from the expected "
            f"13-gene set (observed={len(all_four)})."
        )

    if errors:
        raise ValueError(
            "Final external-validation summary check failed:\n  "
            + "\n  ".join(errors)
        )


def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Summarize the four external validation datasets for the "
            "frozen 150-gene shared set."
        )
    )
    parser.add_argument(
        "--shared-genes",
        required=True,
    )
    parser.add_argument(
        "--gene-col",
        default="gene",
    )
    parser.add_argument(
        "--result",
        action="append",
        required=True,
        help="Repeat as DATASET=shared150_validation.csv",
    )
    parser.add_argument(
        "--output-dir",
        default="results/external_validation",
    )
    parser.add_argument(
        "--validate-final",
        action="store_true",
        help="Require the final harmonized validation checkpoints.",
    )
    args = parser.parse_args()

    shared_table = read_table(args.shared_genes)

    if args.gene_col not in shared_table.columns:
        raise ValueError(
            f"Gene column {args.gene_col!r} not found in shared-gene file."
        )

    frozen_genes = (
        shared_table[args.gene_col]
        .dropna()
        .astype(str)
        .str.strip()
        .tolist()
    )

    frozen_genes = list(dict.fromkeys(
        gene for gene in frozen_genes if gene
    ))

    if len(frozen_genes) != 150:
        raise ValueError(
            f"Frozen gene set contains {len(frozen_genes)} unique genes; expected 150."
        )

    paths = parse_results(args.result)

    if set(paths) != set(FINAL_DATASET_ORDER):
        raise ValueError(
            "Exactly the four final validation datasets are required: "
            + ", ".join(FINAL_DATASET_ORDER)
        )

    results = {
        dataset: load_result(
            dataset,
            paths[dataset],
            frozen_genes,
        )
        for dataset in FINAL_DATASET_ORDER
    }

    dataset_summary_table = pd.DataFrame([
        dataset_summary(dataset, results[dataset])
        for dataset in FINAL_DATASET_ORDER
    ])

    directional = pd.DataFrame([
        directional_concordance(
            "LUAD",
            "GSE19804",
            "GSE32863",
            results["GSE19804"],
            results["GSE32863"],
        ),
        directional_concordance(
            "COPD",
            "GSE57148",
            "GSE76925",
            results["GSE57148"],
            results["GSE76925"],
        ),
    ])

    repeated = repeated_support(
        frozen_genes,
        results,
    )

    all_four = repeated.loc[
        repeated["FDR_in_all_4"].eq("Yes")
    ].copy()

    cross_summary = pd.DataFrame([{
        "frozen_shared_genes": len(frozen_genes),
        "cross_disease_FDR_supported": int(
            repeated["cross_disease_FDR_support"]
            .eq("Yes")
            .sum()
        ),
        "FDR_supported_in_all_four": int(
            repeated["FDR_in_all_4"]
            .eq("Yes")
            .sum()
        ),
    }])

    if args.validate_final:
        validate_final(
            dataset_summary_table,
            directional,
            repeated,
        )

    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    write_table(
        dataset_summary_table,
        output_dir / "dataset_level_validation_summary.csv",
    )
    write_table(
        repeated,
        output_dir / "cross_dataset_gene_support.csv",
    )
    write_table(
        directional,
        output_dir / "directional_concordance.csv",
    )
    write_table(
        all_four,
        output_dir / "all_four_fdr_supported_genes.csv",
    )
    write_table(
        cross_summary,
        output_dir / "cross_disease_support_summary.csv",
    )

    LOGGER.info(
        "External validation summary saved: cross_disease=%d all_four=%d",
        int(cross_summary.iloc[0]["cross_disease_FDR_supported"]),
        int(cross_summary.iloc[0]["FDR_supported_in_all_four"]),
    )


if __name__ == "__main__":
    main()
