# Example Data

This folder contains small synthetic files that demonstrate the expected input and network-file formats used by the MLCLA-Net repository.

These files are provided only for format inspection, parser testing, and lightweight smoke tests. They are **not** derived from the COPD, LUAD, TCGA, GEO, enrichment, validation, or MLCLA results reported in the manuscript, and they must not be used to reproduce or interpret the biological findings.

## Files

- `toy_expression_miRNA.csv` — synthetic miRNA expression matrix
- `toy_expression_mRNA.csv` — synthetic mRNA-derived gene-expression matrix
- `toy_metadata.csv` — synthetic sample metadata with case/control labels
- `toy_supra_edges.csv` — synthetic executable three-layer supra-network edge list

## Expression-matrix format

Both expression matrices use:

- the first column for the feature identifier;
- one column per sample thereafter;
- matching sample identifiers across expression matrices and metadata;
- numeric expression values.

The values in the toy matrices are arbitrary synthetic values included only to demonstrate file structure.

Example mRNA format:

```text
gene,S01_Control,S02_Control,S03_Case,S04_Case,S05_Case
TP53,6.10,6.05,7.35,7.20,7.45
```

Example miRNA format:

```text
miRNA,S01_Control,S02_Control,S03_Case,S04_Case,S05_Case
hsa-miR-21-5p,5.10,5.25,7.30,7.10,7.55
```

## Metadata format

`toy_metadata.csv` contains:

- `sample` — sample identifier;
- `group` — case/control label;
- `disease_context` — descriptive context for the example.

Every sample identifier in the metadata must match the corresponding expression-matrix column name exactly.

The toy dataset contains only five samples and is **not suitable for inferential statistical analysis**. It is intentionally small so that repository input handling can be inspected quickly.

## Supra-network edge-list format

`toy_supra_edges.csv` contains:

- `source`
- `target`
- `weight`
- `layer`
- `edge_type`

The final harmonized MLCLA-Net executable supra-network is **unweighted**. Therefore, every retained executable edge in this toy supra-network has:

```text
weight = 1.0
```

The `weight` column is retained for compatibility with the network input schema; it must not be interpreted as the original correlation coefficient or other evidence score.

### Layer labels

The toy edge list uses the final layer names:

- `COPD_gene_coexpression`
- `miRNA_associated_cross_regulatory`
- `LUAD_gene_coexpression`
- `interlayer`

### Edge types

- `intralayer` — an edge whose endpoints belong to the same biological layer;
- `same_identifier` — an interlayer identity link joining node-layer objects that represent the same harmonized biological identifier.

### Node labels

Layer-specific node labels follow:

```text
LayerPrefix::BaseIdentifier
```

Examples:

```text
COPD_gene::TP53
miRNA_cross::TP53
LUAD_gene::TP53
miRNA_cross::hsa-miR-21-5p
```

A gene genuinely represented in all three layers appears as three distinct node-layer objects. The toy edge list demonstrates pairwise same-identifier links among the three `TP53` node-layer objects.

miRNA nodes appear only in the miRNA-associated cross-regulatory layer unless the workflow explicitly defines another valid representation.

## Important interpretation note

The toy expression matrices and toy supra-network are illustrative examples. They are not intended to reproduce the exact preprocessing, correlation filtering, identifier harmonization, differential-expression results, or multilayer topology reported in the manuscript.

For the real analysis, obtain the public datasets described in `data_availability.md`, configure local paths in `config/config.yaml`, and use the audited workflow scripts and final configuration files.

The manuscript analysis uses the final harmonized network and the frozen set of 150 genuine three-layer shared genes; no biological conclusions should be drawn from the toy files in this folder.
