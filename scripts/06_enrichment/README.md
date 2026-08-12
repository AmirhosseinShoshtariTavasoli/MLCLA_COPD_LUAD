# Functional Enrichment

This directory contains the final functional-enrichment workflow for the harmonized MLCLA-Net analysis.

## Analysis set

Enrichment is performed on the **frozen 150 genes genuinely represented across all three biological layers**.

The preferred statistical background contains **7,084 gene-like identifiers represented in the harmonized network**.

Because the primary MLCLA run produced no community satisfying the prespecified all-three-layers plus at least five genuine shared-gene criterion, the enrichment input is the fixed 150-gene shared set rather than an MLCLA community-specific candidate list.

## Enrichment engine and libraries

The workflow uses GSEApy / Enrichr with the following libraries:

```text
GO_Biological_Process_2025
GO_Molecular_Function_2025
GO_Cellular_Component_2025
KEGG_2021_Human
Reactome_2022
WikiPathways_2024_Human
```

The statistical significance criterion is:

```text
Adjusted P-value (FDR) < 0.05
```

The final harmonized analysis contains **78 FDR-significant annotations** across these resources.

## Files

### `run_enrichment.py`

Runs enrichment using:

- the frozen shared-gene foreground;
- the harmonized-network background;
- the six prespecified enrichment libraries.

The script writes:

```text
enrichment_full_results.csv
enrichment_fdr_significant_results.csv
enrichment_library_status.csv
enrichment_run_metadata.csv
```

The foreground and background SHA-256 hashes are recorded in the run metadata.

### `summarize_enrichment.py`

Creates deterministic machine-readable summaries:

```text
enrichment_fdr_significant_results.csv
enrichment_library_summary.csv
enrichment_top_fdr_terms_by_library.csv
```

`enrichment_top_fdr_terms_by_library.csv` is a mechanical lowest-FDR ranking. It should not be interpreted as a replacement for the biologically curated representative terms used in the manuscript figure and narrative.

## Running the final analysis

From the repository root:

```bash
python scripts/06_enrichment/run_enrichment.py \
  --foreground results/selected_mlcla_outputs/genuine_three_layer_shared_genes_150.csv \
  --background PATH_TO_HARMONIZED_7084_GENE_BACKGROUND.csv \
  --validate-final-design \
  --validate-final-results
```

Then summarize the complete output:

```bash
python scripts/06_enrichment/summarize_enrichment.py \
  --input results/enrichment/enrichment_full_results.csv \
  --validate-final
```

## Interpretation

Overlapping annotations across Gene Ontology, KEGG, Reactome, and WikiPathways should be interpreted as convergent biological themes rather than as independent pathway discoveries.

The enrichment workflow is intentionally independent of the structural baseline ranking. Baseline-method enrichment and cross-method biological enrichment scoring are not part of the final harmonized benchmark.
