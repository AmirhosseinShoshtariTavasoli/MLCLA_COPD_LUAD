"""
Run functional enrichment for the frozen genuine three-layer shared-gene set.

Final analysis design:
  foreground: 150 genes genuinely represented in all three harmonized layers
  preferred background: 7,084 gene-like identifiers in the harmonized network
  engine: GSEApy / Enrichr
  multiple-testing criterion: Adjusted P-value (FDR) < 0.05

The analysis is performed on the fixed shared-gene set rather than on
community-specific or baseline-method candidate sets.
"""

from __future__ import annotations

from pathlib import Path
import sys
sys.path.append(str(Path(__file__).resolve().parents[1]))

import argparse
import hashlib
import importlib.metadata
import platform

import pandas as pd

from _utils import LOGGER, read_table, write_table


DEFAULT_LIBRARIES = [
    "GO_Biological_Process_2025",
    "GO_Molecular_Function_2025",
    "GO_Cellular_Component_2025",
    "KEGG_2021_Human",
    "Reactome_2022",
    "WikiPathways_2024_Human",
]

LIBRARY_FAMILY = {
    "GO_Biological_Process_2025": "GO Biological Process",
    "GO_Molecular_Function_2025": "GO Molecular Function",
    "GO_Cellular_Component_2025": "GO Cellular Component",
    "KEGG_2021_Human": "KEGG",
    "Reactome_2022": "Reactome",
    "WikiPathways_2024_Human": "WikiPathways",
}

FINAL_FOREGROUND_N = 150
FINAL_BACKGROUND_N = 7084
FINAL_FDR_SIGNIFICANT_N = 78


def sha256_file(path: str | Path) -> str:
    h = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def load_gene_set(path: str | Path, gene_col: str | None = None) -> list[str]:
    table = read_table(path)

    if table.empty:
        raise ValueError(f"Gene-set file is empty: {path}")

    if gene_col is None:
        if "gene" in table.columns:
            gene_col = "gene"
        elif "base_identifier" in table.columns:
            gene_col = "base_identifier"
        else:
            gene_col = str(table.columns[0])

    if gene_col not in table.columns:
        raise ValueError(
            f"Gene column {gene_col!r} not found in {path}; "
            f"available columns={list(table.columns)}"
        )

    genes = (
        table[gene_col]
        .dropna()
        .astype(str)
        .str.strip()
    )
    genes = [g for g in genes if g]

    # Preserve input order while removing exact duplicates.
    seen = set()
    unique = []
    for gene in genes:
        if gene not in seen:
            unique.append(gene)
            seen.add(gene)

    if not unique:
        raise ValueError(f"No usable gene identifiers were found in {path}")

    return unique


def normalize_result_columns(
    result: pd.DataFrame,
    library: str,
) -> pd.DataFrame:
    """
    Normalize GSEApy/Enrichr output names without altering statistical values.
    """
    if result is None or len(result) == 0:
        return pd.DataFrame()

    out = result.copy()

    # GSEApy commonly returns "Gene_set"; retain it if present but also add
    # explicit reproducibility columns.
    out.insert(0, "library_family", LIBRARY_FAMILY.get(library, library))
    out.insert(1, "library", library)

    return out


def validate_design(
    foreground: list[str],
    background: list[str],
) -> None:
    errors = []

    if len(foreground) != FINAL_FOREGROUND_N:
        errors.append(
            f"foreground genes={len(foreground)}, expected={FINAL_FOREGROUND_N}"
        )

    if len(background) != FINAL_BACKGROUND_N:
        errors.append(
            f"background genes={len(background)}, expected={FINAL_BACKGROUND_N}"
        )

    missing_from_background = sorted(set(foreground) - set(background))
    if missing_from_background:
        errors.append(
            f"{len(missing_from_background)} foreground genes are absent from "
            "the background; examples="
            + ",".join(missing_from_background[:10])
        )

    if errors:
        raise ValueError(
            "Final enrichment-design validation failed:\n  "
            + "\n  ".join(errors)
        )


def find_fdr_column(df: pd.DataFrame) -> str:
    candidates = [
        "Adjusted P-value",
        "Adjusted P-value ",
        "FDR",
        "adjusted_p_value",
        "adj_p",
    ]
    for col in candidates:
        if col in df.columns:
            return col

    lower = {str(c).strip().lower(): c for c in df.columns}
    for key in ("adjusted p-value", "fdr", "adjusted_p_value"):
        if key in lower:
            return lower[key]

    raise ValueError(
        "Could not identify an adjusted-P/FDR column in enrichment results. "
        f"Available columns={list(df.columns)}"
    )


def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Run GSEApy/Enrichr enrichment for the frozen 150-gene "
            "genuine three-layer shared set."
        )
    )
    parser.add_argument(
        "--foreground",
        required=True,
        help="Frozen genuine three-layer shared-gene table.",
    )
    parser.add_argument(
        "--background",
        required=True,
        help="Harmonized-network gene-like background table.",
    )
    parser.add_argument("--foreground-gene-col", default=None)
    parser.add_argument("--background-gene-col", default=None)
    parser.add_argument(
        "--libraries",
        nargs="+",
        default=DEFAULT_LIBRARIES,
    )
    parser.add_argument(
        "--fdr-threshold",
        type=float,
        default=0.05,
    )
    parser.add_argument(
        "--output-dir",
        default="results/enrichment",
    )
    parser.add_argument(
        "--validate-final-design",
        action="store_true",
        help="Require 150 foreground genes and 7,084 background genes.",
    )
    parser.add_argument(
        "--validate-final-results",
        action="store_true",
        help=(
            "Require 78 FDR-significant annotations, matching the final "
            "harmonized analysis. This should be used only with the final "
            "foreground/background files and specified libraries."
        ),
    )
    args = parser.parse_args()

    if not (0.0 < args.fdr_threshold < 1.0):
        raise ValueError("--fdr-threshold must be between 0 and 1.")

    foreground = load_gene_set(
        args.foreground,
        args.foreground_gene_col,
    )
    background = load_gene_set(
        args.background,
        args.background_gene_col,
    )

    missing = sorted(set(foreground) - set(background))
    if missing:
        raise ValueError(
            "Every foreground gene must occur in the supplied background. "
            f"Missing={len(missing)}; examples={missing[:10]}"
        )

    if args.validate_final_design:
        validate_design(foreground, background)

    try:
        import gseapy as gp
    except ImportError as exc:
        raise ImportError(
            "GSEApy is required for enrichment. Install repository dependencies "
            "before running this script."
        ) from exc

    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    all_results = []
    library_status = []

    for library in args.libraries:
        LOGGER.info(
            "Running enrichment: library=%s foreground=%d background=%d",
            library,
            len(foreground),
            len(background),
        )

        try:
            enr = gp.enrichr(
                gene_list=foreground,
                gene_sets=library,
                organism="Human",
                background=background,
                outdir=None,
                no_plot=True,
                verbose=False,
            )
            result = normalize_result_columns(enr.results, library)

            if result.empty:
                library_status.append({
                    "library": library,
                    "status": "NO_RESULTS",
                    "rows": 0,
                    "error": "",
                })
                continue

            all_results.append(result)
            library_status.append({
                "library": library,
                "status": "PASS",
                "rows": len(result),
                "error": "",
            })

        except Exception as exc:
            library_status.append({
                "library": library,
                "status": "FAIL",
                "rows": 0,
                "error": f"{type(exc).__name__}: {exc}",
            })

    status = pd.DataFrame(library_status)
    write_table(status, output_dir / "enrichment_library_status.csv")

    failed = status.loc[status["status"] == "FAIL"]
    if len(failed):
        raise RuntimeError(
            "One or more enrichment libraries failed. See "
            f"{output_dir / 'enrichment_library_status.csv'}"
        )

    if not all_results:
        raise RuntimeError("No enrichment results were returned by any library.")

    full = pd.concat(all_results, ignore_index=True, sort=False)
    fdr_col = find_fdr_column(full)

    full[fdr_col] = pd.to_numeric(full[fdr_col], errors="coerce")
    if full[fdr_col].isna().any():
        raise ValueError(
            f"Non-numeric values were found in the FDR column {fdr_col!r}."
        )

    significant = full.loc[full[fdr_col] < args.fdr_threshold].copy()
    significant = significant.sort_values(
        [fdr_col, "library", "Term"]
        if "Term" in significant.columns
        else [fdr_col, "library"]
    ).reset_index(drop=True)

    if args.validate_final_results and len(significant) != FINAL_FDR_SIGNIFICANT_N:
        raise ValueError(
            "Final enrichment-result validation failed: "
            f"observed {len(significant)} FDR-significant annotations; "
            f"expected {FINAL_FDR_SIGNIFICANT_N}."
        )

    write_table(full, output_dir / "enrichment_full_results.csv")
    write_table(
        significant,
        output_dir / "enrichment_fdr_significant_results.csv",
    )

    design_rows = [
        ("foreground_file", str(Path(args.foreground))),
        ("foreground_sha256", sha256_file(args.foreground)),
        ("foreground_genes", len(foreground)),
        ("background_file", str(Path(args.background))),
        ("background_sha256", sha256_file(args.background)),
        ("background_genes", len(background)),
        ("engine", "GSEApy / Enrichr"),
        ("gseapy_version", importlib.metadata.version("gseapy")),
        ("python_version", platform.python_version()),
        ("organism", "Human"),
        ("libraries", ";".join(args.libraries)),
        ("fdr_threshold", args.fdr_threshold),
        ("fdr_significant_annotations", len(significant)),
    ]
    write_table(
        pd.DataFrame(design_rows, columns=["parameter", "value"]),
        output_dir / "enrichment_run_metadata.csv",
    )

    LOGGER.info(
        "Saved enrichment outputs: total_rows=%d FDR<%g=%d",
        len(full),
        args.fdr_threshold,
        len(significant),
    )


if __name__ == "__main__":
    main()
