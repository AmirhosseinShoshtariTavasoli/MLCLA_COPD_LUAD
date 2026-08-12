# MLCLA-Net Analysis Scripts

This directory contains the reproducibility scripts for the MLCLA-Net COPD–LUAD multilayer transcriptomic analysis.

The workflow is organized by analysis stage. Each subdirectory contains the scripts and local README needed for that stage.

## Directory structure

```text
scripts/
├── 01_preprocessing/
├── 02_differential_expression/
├── 03_network_reconstruction/
├── 04_mlcla_net/
├── 05_baseline_comparison/
├── 06_enrichment/
├── 07_external_validation/
├── 09_figures/
└── _utils.py
```

`08_survival/` is intentionally absent because survival analysis is not part of the final harmonized manuscript workflow.

`09_figures/` retains its original numbering to avoid unnecessary path changes across the repository.

## Workflow overview

### 01_preprocessing

Prepares the COPD GSE38974 and TCGA-LUAD discovery expression matrices.

Main tasks include:

- probe-to-symbol or identifier-to-symbol harmonization;
- log2 transformation where required;
- quantile normalization for COPD microarray data;
- explicit low-expression / low-variance filtering;
- TCGA sample-barcode harmonization;
- sample-level PCA and hierarchical-clustering QC;
- matched miRNA–mRNA sample alignment.

Final retained feature checkpoints:

```text
COPD miRNA                  378
COPD mRNA-derived genes  15,641
LUAD miRNA                1,046
LUAD mRNA-derived genes 19,203
```

### 02_differential_expression

Runs disease-specific differential-expression analysis separately for miRNAs and mRNA-derived gene features.

Statistical design:

```text
test              Welch's two-sample t-test
effect            mean(case) - mean(control)
multiple testing  Benjamini-Hochberg
significance      FDR <= 0.05
```

Final discovery checkpoints:

```text
COPD miRNA   112 significant
COPD mRNA  1,847 significant
LUAD miRNA   245 significant
LUAD mRNA  3,972 significant
```

### 03_network_reconstruction

Reconstructs disease-specific correlation networks used upstream of multilayer integration.

Final executable gene-layer checkpoints:

```text
COPD gene layer
  active node-layer objects  5,076
  intralayer edges         138,838

LUAD gene layer
  active node-layer objects  2,474
  intralayer edges          42,629
```

The final harmonized miRNA-associated cross-regulatory layer contains:

```text
active node-layer objects  1,996
intralayer edges           3,886
```

The exact harmonized 3,886-edge cross-regulatory intermediate should be treated as an audited workflow input rather than reconstructed by an arbitrary merge of broader disease-specific association networks.

### 04_mlcla_net

Builds the harmonized supra-network and runs MLCLA-Net.

Final supra-network:

```text
COPD gene layer                         5,076 nodes
miRNA-associated cross-regulatory       1,996 nodes
LUAD gene layer                         2,474 nodes

total node-layer objects                9,546
unique intralayer edges               185,353
pairwise interlayer identity links      2,319
total supra-network edges             187,672
genuine three-layer shared genes          150
```

All executable edges are unweighted:

```text
weight = 1.0
```

Primary MLCLA parameters:

```text
lambda                0.10
reward rate           0.25
penalty rate          0.05
maximum iterations    1000
early-stop patience   40
seed                   42
```

Primary-run checkpoints:

```text
best iteration                    92
termination iteration            132
global objective              0.5284
average intralayer modularity 0.5266
interlayer alignment          0.0178
```

Sensitivity runs use:

```text
lambda = 0.10, 0.25, 0.50, 1.00
```

No tested lambda produced a qualifying MLCLA community.

### 05_baseline_comparison

Benchmarks MLCLA-Net against structural community-detection baselines on the same harmonized unweighted supra-network.

Methods:

- MLCLA-Net
- Louvain
- Leiden
- Label Propagation
- Greedy Modularity
- Connected Components

Connected Components is treated as a broad structural control.

The benchmark is structural only and does not include enrichment, survival, candidate-yield, or composite biological scores.

### 06_enrichment

Runs functional enrichment for the frozen genuine three-layer shared-gene set.

Analysis design:

```text
foreground     150 genuine three-layer genes
background   7,084 harmonized-network gene-like identifiers
engine       GSEApy / Enrichr
criterion    adjusted P-value (FDR) < 0.05
```

Libraries:

```text
GO_Biological_Process_2025
GO_Molecular_Function_2025
GO_Cellular_Component_2025
KEGG_2021_Human
Reactome_2022
WikiPathways_2024_Human
```

Final result:

```text
78 FDR-significant annotations
```

Community-specific and baseline-method enrichment are not part of the final harmonized workflow.

### 07_external_validation

Validates the frozen 150-gene shared set in four independent GEO cohorts:

```text
GSE32863  LUAD
GSE19804  LUAD
GSE57148  COPD
GSE76925  COPD
```

For each dataset:

1. Welch's t-test is performed across all available genes;
2. Benjamini-Hochberg correction is applied across all genes tested;
3. the frozen 150-gene set is extracted only after dataset-wide correction.

Final repeated-support checkpoints:

```text
82 / 150 genes
FDR-supported in >=1 LUAD cohort
and >=1 COPD cohort

13 genes
FDR-supported in all four cohorts
```

No module-level Fisher exact test is part of the final workflow.

### 09_figures

Generates the nine main manuscript figures from finalized upstream outputs.

```text
Figure 1  MLCLA-Net workflow
Figure 2  COPD transcriptomic/network overview
Figure 3  LUAD transcriptomic/network overview
Figure 4  harmonized three-layer supra-network architecture
Figure 5  MLCLA convergence profile
Figure 6  lambda-sensitivity trade-off
Figure 7  structural baseline benchmark
Figure 8  external validation
Figure 9  functional enrichment and external support
```

Supplementary Figures S1–S5 are maintained separately in the supplementary-material package.

## Shared utility module

`scripts/_utils.py` provides common:

- table I/O;
- YAML loading;
- logging;
- log2 transformation;
- quantile normalization;
- probe-to-symbol collapse;
- Benjamini-Hochberg correction.

## Reproducibility notes

Run scripts from the repository root so relative paths resolve consistently.

The public workflow should use only the final harmonized inputs and outputs. Raw or protected patient-level data should not be committed to the repository.

Where the final manuscript does not uniquely preserve a numerical preprocessing or filtering threshold, the scripts require that parameter explicitly rather than embedding an undocumented constant.

Validation flags throughout the repository are designed to verify reported manuscript checkpoints. They do not force or manufacture those results.
