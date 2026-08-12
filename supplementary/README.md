# Supplementary Materials

This directory contains the supplementary materials accompanying the MLCLA-Net COPD–LUAD manuscript.

## Directory structure

```text
supplementary/
├── README.md
├── Supplementary_Tables_MLCLA-Net_Final_Harmonized.docx
├── Supplementary_Figures_MLCLA-Net_Final_Harmonized.docx
├── Supplementary_Figures/
└── Supplementary_Archive_S1/
```

## Supplementary tables

`Supplementary_Tables_MLCLA-Net_Final_Harmonized.docx` contains the final supplementary tables supporting the harmonized analysis.

The document includes detailed information on:

- preprocessing and retained feature counts;
- differential-expression results;
- disease-specific network characteristics;
- harmonized supra-network construction;
- MLCLA-Net parameters and convergence;
- interlayer-coupling sensitivity;
- the frozen 150-gene genuine three-layer shared set;
- functional-enrichment results;
- structural benchmark comparisons;
- external-validation results;
- Supplementary Archive S1 contents and provenance.

## Supplementary figures

`Supplementary_Figures_MLCLA-Net_Final_Harmonized.docx` contains the final supplementary figure collection.

The corresponding individual figure files are stored in:

```text
Supplementary_Figures/
```

The final supplementary figure set contains:

```text
Figure S1  COPD miRNA–mRNA association network
Figure S2  COPD gene co-expression network
Figure S3  LUAD miRNA–mRNA association network
Figure S4  LUAD gene co-expression network
Figure S5  COPD–LUAD disease-specific network comparison
```

No survival-analysis supplementary figure is part of the final harmonized manuscript.

## Supplementary Archive S1

`Supplementary_Archive_S1/` contains the machine-readable structural benchmark and reproducibility files supporting the final community-detection comparison.

The archive should include the final benchmark outputs, including:

```text
README.md
structural_benchmark_summary.csv
community_detail.csv
shared_gene_alignment_detail.csv
qualifying_communities.csv
benchmark_configuration.csv
genuine_three_layer_shared_genes_150.csv
```

It should also contain the final community-assignment files used for the structural comparison:

```text
MLCLA
Louvain
Leiden
Label Propagation
Greedy Modularity
Connected Components
```

Connected Components is retained as a broad structural control.

The benchmark is structural only. Cross-method enrichment scores, survival scores, candidate-yield scores, and composite biological-ranking scores are not part of the final archive.

## Final shared-gene reference set

The supplementary materials use the frozen set of 150 genes genuinely represented across all three harmonized biological layers.

This set is used consistently for:

- cross-layer structural evaluation;
- functional enrichment;
- independent external validation.

It is distinct from the definition of strict three-layer community alignment.

## Reproducibility

Machine-readable outputs included in this directory should correspond to the final harmonized analysis and to the values reported in the manuscript and supplementary tables.

The public supplementary package should not contain:

- survival-analysis outputs;
- module-level Fisher external-validation results;
- baseline-method enrichment results;
- superseded network-count summaries;
- schematic or placeholder figure outputs;
- private or protected patient-level data.

Where practical, machine-readable CSV files are provided alongside the submission-oriented DOCX supplementary documents.

## Repository relationship

Executable analysis code is maintained under:

```text
scripts/
```

Primary and intermediate analysis outputs used by the code are maintained under:

```text
results/
```

This `supplementary/` directory contains the submission-facing supplementary documents and the compact reproducibility archive intended to accompany the manuscript.
