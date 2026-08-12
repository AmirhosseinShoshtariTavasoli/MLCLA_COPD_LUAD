# Data Availability

The transcriptomic datasets analyzed in this study are publicly available from the Gene Expression Omnibus (GEO) and the NCI Genomic Data Commons (GDC).

## Discovery datasets

### COPD

- Dataset: **GSE38974**
- Repository: Gene Expression Omnibus
- miRNA platform: **GPL7723**
- mRNA platform: **GPL4133**
- Biological material: lung tissue from COPD and control samples
- Uses in this study:
  - miRNA differential-expression analysis
  - mRNA differential-expression analysis
  - COPD miRNA–mRNA association-network reconstruction
  - COPD gene co-expression-network reconstruction

### Lung adenocarcinoma

- Dataset: **TCGA-LUAD**
- Repository: NCI Genomic Data Commons
- Data types:
  - miRNA-seq expression
  - mRNA RNA-seq expression
- Uses in this study:
  - miRNA differential-expression analysis
  - mRNA differential-expression analysis
  - LUAD miRNA–mRNA association-network reconstruction
  - LUAD gene co-expression-network reconstruction

Tumor and normal samples are used for differential-expression analysis. Matched primary-tumor expression profiles are used for the LUAD correlation-network analyses.

## Independent external-validation datasets

Gene-level external validation uses four independent GEO datasets:

| Dataset | Disease comparison | Platform |
|---|---|---|
| GSE32863 | LUAD tumor vs normal | GPL6884 |
| GSE19804 | LUAD tumor vs normal | GPL570 |
| GSE57148 | COPD vs control | GPL11154 |
| GSE76925 | COPD vs control | GPL10558 |

The validation workflow evaluates the frozen 150-gene genuine three-layer shared set.

## Data redistribution

Source GEO and TCGA/GDC datasets are not redistributed in this repository. Users should obtain source expression data and platform annotations directly from GEO and the GDC using the accession identifiers listed above and then process them with the scripts provided in this repository.

No protected patient-level data are included in the public repository.

## Repository-provided processed outputs

Selected machine-readable outputs supporting the manuscript are provided under `results/` and `supplementary/`, including:

- harmonized MLCLA-Net outputs;
- structural benchmark summaries and community assignments;
- the frozen 150-gene genuine three-layer shared set;
- functional-enrichment summaries;
- external-validation summaries;
- manuscript and supplementary figure source outputs;
- Supplementary Archive S1.

The public repository does not contain survival-analysis outputs or module-level survival-support analyses because those analyses are not part of the final harmonized workflow.

## Reproducibility

The repository provides code, configuration files, example inputs, selected processed outputs, provenance information, and machine-readable supplementary material intended to support reproduction of the final analysis after the public source datasets have been obtained.
