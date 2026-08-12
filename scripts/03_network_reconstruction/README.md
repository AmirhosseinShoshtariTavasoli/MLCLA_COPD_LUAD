# Disease-Specific Network Reconstruction

This directory contains the disease-specific correlation-network reconstruction scripts used in the MLCLA-Net workflow.

## Scope

Four disease-specific networks are reconstructed before multilayer integration:

1. COPD miRNA–mRNA association network
2. COPD gene co-expression network
3. LUAD miRNA–mRNA association network
4. LUAD gene co-expression network

The miRNA–mRNA networks are **expression-association networks**. Correlation does not establish direct miRNA targeting.

Negative miRNA–mRNA correlations are prioritized for biological interpretation because they are compatible with canonical miRNA-mediated repression, but the main network topology can retain both positive and negative associations when they satisfy the specified statistical filters.

## Scripts

### `build_COPD_miRNA_mRNA_network.py`

Aligns normalized GSE38974 miRNA and mRNA matrices by exact sample identifier, computes Spearman correlations, applies Benjamini–Hochberg correction, and writes a bipartite association edge table.

The COPD analysis requires the FDR cutoff to be supplied explicitly with `--fdr`. The final harmonized manuscript documents statistically supported BH-adjusted associations but does not preserve a unique numerical COPD miRNA–mRNA cutoff; the repository therefore does not silently invent one.

An optional negative-correlation subset can be written separately for interpretive/visualization use.

### `build_COPD_gene_coexpression_network.py`

Computes non-redundant pairwise Spearman correlations among COPD gene-expression features.

Default correlation threshold:

```text
|Spearman rho| >= 0.60
```

Benjamini–Hochberg-adjusted P values are reported. The final retained COPD gene-layer edges had a maximum FDR of 0.0052.

The optional `--validate-final-layer` gate checks the final harmonized active-layer counts:

```text
active nodes = 5,076
edges        = 138,838
```

### `build_LUAD_miRNA_mRNA_network.py`

Reconstructs the LUAD miRNA–mRNA association network from matched TCGA-LUAD primary-tumor miRNA and mRNA expression profiles.

Default final filtering:

```text
|Spearman rho| >= 0.40
FDR <= 0.10
```

Optional feature-list files can be supplied when a prespecified ranked subset is used.

### `build_LUAD_gene_coexpression_network.py`

Constructs the non-redundant LUAD gene co-expression network using:

```text
|Spearman rho| >= 0.60
```

The optional `--validate-final-layer` gate checks:

```text
active nodes = 2,474
edges        = 42,629
```

## Disease-specific association-network summaries

The final Supplementary Materials report:

| Network | miRNAs | mRNA-derived gene features | Retained associations |
|---|---:|---:|---:|
| COPD | 364 | 14,912 | ~52,000 |
| LUAD | 938 | 18,756 | ~220,000 |

These disease-specific association graphs are broader than the final harmonized MLCLA cross-regulatory layer.

## Important multilayer-input distinction

The final MLCLA supra-network uses three executable layers:

- COPD gene co-expression layer
- miRNA-associated cross-regulatory layer
- LUAD gene co-expression layer

The harmonized cross-regulatory layer contains:

```text
1,996 active node-layer objects
3,886 intralayer edges
```

The exact final 3,886-edge cross-regulatory table is therefore a distinct harmonized intermediate used by `scripts/04_mlcla_net/build_supra_network.py`.

This directory does **not** fabricate that 3,886-edge table by arbitrarily merging the much larger COPD and LUAD disease-specific miRNA–mRNA association graphs. The final harmonized cross-regulatory edge table should be supplied from the audited final intermediate or regenerated only when its exact derivation is available.

## Computational note

Full pairwise Spearman reconstruction can be computationally expensive for large expression matrices. The scripts are intentionally explicit and transparent. For large-scale reruns, a chunked/vectorized implementation may be preferable provided that it preserves the same statistical definitions and filtering rules.

## Output location

By default, network tables are written beneath:

```text
results/intermediate/networks/
```

The harmonized executable supra-network is assembled subsequently in `scripts/04_mlcla_net/`.
