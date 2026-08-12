"""
Generate Figure 9: functional enrichment and external support of the
150 genuine three-layer shared genes.

Panels:
A. representative FDR-supported terms
B. count of FDR-significant annotations by enrichment resource
C. external support among genes contributing to representative terms
"""

from __future__ import annotations

from pathlib import Path
import sys
sys.path.append(str(Path(__file__).resolve().parents[1]))

import argparse
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from _figure_utils import load_table, panel_label, parse_gene_list, save_figure


def find_fdr(df):
    for col in ["Adjusted P-value", "FDR", "adjusted_p_value", "adj_p"]:
        if col in df.columns:
            return col
    raise ValueError(f"No adjusted-P/FDR column found; available={list(df.columns)}")


def main():
    parser = argparse.ArgumentParser(description="Generate Figure 9 enrichment summary.")
    parser.add_argument("--enrichment", required=True)
    parser.add_argument("--cross-gene-support", required=True)
    parser.add_argument("--top-terms", type=int, default=12)
    parser.add_argument(
        "--output",
        default="results/figures/Figure9_enrichment_external_support.png",
    )
    args = parser.parse_args()

    enrich = load_table(args.enrichment).copy()
    support = load_table(args.cross_gene_support).copy()

    if "library" not in enrich.columns:
        if "Gene_set" in enrich.columns:
            enrich["library"] = enrich["Gene_set"].astype(str)
        else:
            raise ValueError("Enrichment table requires 'library' or 'Gene_set'.")

    if "Term" not in enrich.columns:
        raise ValueError("Enrichment table requires 'Term'.")

    fdr_col = find_fdr(enrich)
    enrich[fdr_col] = pd.to_numeric(enrich[fdr_col], errors="coerce")
    sig = enrich.loc[enrich[fdr_col] < 0.05].copy()
    if sig.empty:
        raise ValueError("No FDR-significant enrichment rows found.")

    sig = sig.sort_values(fdr_col).reset_index(drop=True)
    representative = sig.head(args.top_terms).copy()

    gene_col = None
    for candidate in ["Genes", "genes", "Overlap_genes"]:
        if candidate in representative.columns:
            gene_col = candidate
            break

    if gene_col:
        representative["overlap_n"] = representative[gene_col].map(
            lambda x: len(parse_gene_list(x))
        )
    else:
        representative["overlap_n"] = 1

    fig, axes = plt.subplots(
        1, 3,
        figsize=(17, 6.5),
        gridspec_kw={"width_ratios": [1.6, 1.0, 1.3]},
    )

    # A: dot plot
    rep = representative.iloc[::-1].copy()
    y = np.arange(len(rep))
    sizes = 25 + 18 * np.sqrt(rep["overlap_n"].astype(float))
    score = -np.log10(np.maximum(rep[fdr_col].astype(float), np.finfo(float).tiny))
    scatter = axes[0].scatter(
        score,
        y,
        s=sizes,
        c=score,
    )
    axes[0].set_yticks(y)
    axes[0].set_yticklabels(rep["Term"], fontsize=7)
    axes[0].set_xlabel("-log10(FDR)")
    axes[0].set_title("Representative FDR-supported terms", fontsize=10)
    plt.colorbar(scatter, ax=axes[0], fraction=0.035, pad=0.02, label="-log10(FDR)")

    # B: counts by resource
    counts = (
        sig.groupby("library")
        .size()
        .sort_values(ascending=True)
    )
    axes[1].barh(counts.index, counts.values)
    axes[1].set_xlabel("FDR-significant annotations")
    axes[1].set_title("Significant annotations by resource", fontsize=10)
    for i, value in enumerate(counts.values):
        axes[1].text(value, i, str(int(value)), va="center", ha="left", fontsize=7)

    # C: descriptive gene-level external support
    support_index = support.set_index("gene")
    rows = []
    for _, row in representative.iterrows():
        genes = parse_gene_list(row[gene_col]) if gene_col else []
        genes = [g for g in genes if g in support_index.index]
        cross_n = sum(
            support_index.loc[g, "cross_disease_FDR_support"] == "Yes"
            for g in genes
        )
        four_n = sum(
            support_index.loc[g, "FDR_in_all_4"] == "Yes"
            for g in genes
        )
        rows.append({
            "Term": row["Term"],
            "contributing_genes": len(genes),
            "cross_disease": cross_n,
            "all_four": four_n,
        })

    ext = pd.DataFrame(rows).iloc[::-1]
    yy = np.arange(len(ext))
    axes[2].barh(
        yy,
        ext["cross_disease"],
        label="≥1 LUAD + ≥1 COPD",
    )
    axes[2].barh(
        yy,
        ext["all_four"],
        label="All four cohorts",
    )
    axes[2].set_yticks(yy)
    axes[2].set_yticklabels(ext["Term"], fontsize=7)
    axes[2].set_xlabel("Term-contributing genes")
    axes[2].set_title("Descriptive external gene support", fontsize=10)
    axes[2].legend(fontsize=8)

    for label, ax in zip("ABC", axes):
        panel_label(ax, label)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    fig.suptitle(
        "Functional enrichment and external support of the genuine shared-gene set",
        fontsize=14,
        fontweight="bold",
    )
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    save_figure(fig, args.output)


if __name__ == "__main__":
    main()
