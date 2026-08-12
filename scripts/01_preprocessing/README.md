# Discovery-Dataset Preprocessing

This directory contains preprocessing and sample-alignment utilities for the COPD GSE38974 and TCGA-LUAD discovery datasets used by MLCLA-Net.

## Final preprocessing design

### COPD: GSE38974

Data types:

```text
miRNA microarray : GPL7723
mRNA microarray  : GPL4133
```

The manuscript preprocessing workflow includes:

- probe-to-symbol mapping using platform annotations/curated mappings;
- mean collapse of multiple probes mapping to the same symbol;
- log2 transformation;
- quantile normalization;
- removal of low-expression/low-variance or insufficiently annotated features;
- sample-level PCA and hierarchical-clustering assessment;
- miRNA/mRNA sample alignment before cross-molecular correlation analysis.

Final retained feature counts:

```text
miRNAs                  378
mRNA-derived gene features 15,641
```

### LUAD: TCGA-LUAD

The final workflow uses separate miRNA-seq and mRNA-seq matrices and includes:

- conversion to log2-normalized abundance;
- low-expression filtering;
- gene-symbol harmonization where mapping is available;
- TCGA sample-barcode harmonization/alignment;
- tumor and normal samples for differential-expression analysis;
- primary tumor samples for LUAD network reconstruction.

Final retained feature counts:

```text
miRNAs                   1,046
mRNA-derived gene features 19,203
```

## Important threshold policy

The final manuscript documents low-expression and low-variance filtering but does not define a single numerical threshold applicable to every source representation.

The public scripts therefore **do not embed undocumented filtering constants**. When filtering is required, supply the analysis-specific values explicitly with:

```text
--min-expression
--min-samples-at-or-above
--min-variance
```

The `--validate-final-features` option checks whether the resulting matrix matches the reported final retained-feature count. It is a validation gate, not a filtering rule.

## Files

### `preprocess_COPD_miRNA.py`

Processes GPL7723 miRNA microarray expression.

### `preprocess_COPD_mRNA.py`

Processes GPL4133 mRNA microarray expression.

For COPD, the default assumption is that input values require log2 transformation and quantile normalization. Use:

```text
--input-scale log2
```

only when the source matrix is already log2-transformed, and:

```text
--skip-quantile
```

only when it is already quantile-normalized.

### `preprocess_LUAD_miRNA.py`

Accepts:

```text
counts
rpm
normalized
normalized_log2
```

Counts are converted to reads per million before log2(x + 1).

### `preprocess_LUAD_mRNA.py`

Accepts:

```text
counts
cpm
fpkm
normalized
normalized_log2
```

Counts are converted to counts per million before log2(x + 1). FPKM/CPM or other normalized non-log abundance values are transformed with log2(x + 1).

The input scale is mandatory so that the script cannot silently double-normalize or double-log-transform the data.

### `assess_sample_qc.py`

Produces:

```text
sample_pca_coordinates.csv
hierarchical_clustering_linkage.csv
explicit_sample_exclusions.csv
```

No universal automatic outlier rule is imposed. If a final exclusion list is available, provide it explicitly with `--exclude-samples-file`.

### `align_expression_samples.py`

Creates matched miRNA and mRNA matrices. When metadata are supplied, the script can restrict matching to specified phenotype/sample-type groups.

For LUAD network reconstruction, this can be used to retain primary tumor samples before the correlation-based network scripts are run.

## Retained-feature validation

The four preprocessing scripts can check the final manuscript counts using:

```text
--validate-final-features
```

Expected values:

| Dataset | Modality | Retained features |
|---|---|---:|
| COPD | miRNA | 378 |
| COPD | mRNA-derived genes | 15,641 |
| LUAD | miRNA | 1,046 |
| LUAD | mRNA-derived genes | 19,203 |

## Recommended workflow

1. preprocess each expression matrix;
2. run sample-level QC;
3. apply only explicitly documented sample exclusions;
4. align miRNA and mRNA matrices by sample;
5. pass the matched matrices to differential-expression and network-reconstruction scripts.

Raw GEO/TCGA files and protected/private patient data should not be committed to the repository.
