# External Validation

This directory contains the final gene-level external-validation workflow for the frozen 150-gene genuine three-layer shared set.

## Independent validation cohorts

| Dataset | Disease | Comparison | Platform | Genes | Samples | Case | Control | Script-side log2 |
|---|---|---|---|---:|---:|---:|---:|---|
| GSE32863 | LUAD | Tumor vs normal | GPL6884 | 19,421 | 116 | 58 | 58 | No |
| GSE19804 | LUAD | Tumor vs normal | GPL570 | 21,755 | 120 | 60 | 60 | No |
| GSE57148 | COPD | COPD vs control | GPL11154 | 16,739 | 189 | 98 | 91 | Yes |
| GSE76925 | COPD | COPD vs control | GPL10558 | 17,004 | 151 | 111 | 40 | No |

Validation is restricted to gene-level expression.

## Final statistical workflow

For each external dataset:

1. probe-based expression is mapped to gene symbols using the corresponding GEO platform annotation;
2. multiple probes mapping to the same gene are collapsed by mean expression;
3. expression is log2-transformed only when required by the input scale;
4. case and control samples are assigned from dataset-specific phenotype metadata;
5. Welch's two-sample t-test is applied to **all genes available in the processed dataset**;
6. Benjamini-Hochberg correction is applied across **all genes tested in that dataset**;
7. only after this dataset-wide correction is the frozen 150-gene shared set extracted.

Support categories are:

```text
FDR-supported : FDR < 0.05
Nominal       : P < 0.05 and FDR >= 0.05
Not_supported : otherwise
```

The reported log2 fold change is:

```text
case mean - control mean
```

## Files

### `preprocess_external_geo.py`

Prepares a gene-level expression matrix.

The script does not automatically log2-transform every dataset. Use:

```text
--log2-transform
```

only when the input scale requires it. In the final analysis this applies to GSE57148.

The optional:

```text
--validate-final-dataset
```

checks the final expected gene count, sample count, and transformation setting.

### `validate_shared_gene_set.py`

Runs the full dataset-wide Welch/BH analysis and then extracts the frozen 150-gene set.

For each dataset it writes:

```text
<DATASET>_all_gene_welch_BH_results.csv
<DATASET>_shared150_validation.csv
<DATASET>_validation_summary.csv
```

`<DATASET>_all_gene_welch_BH_results.csv` is important because it demonstrates that FDR correction was performed before subsetting the 150-gene set.

### `summarize_external_validation.py`

Combines the four shared-set result files and writes:

```text
dataset_level_validation_summary.csv
cross_dataset_gene_support.csv
directional_concordance.csv
all_four_fdr_supported_genes.csv
cross_disease_support_summary.csv
```

Cross-disease FDR support requires significance in at least one LUAD cohort and at least one COPD cohort.

Directional concordance is evaluated separately within LUAD and COPD by comparing the sign of case-versus-control log2FC between the two independent cohorts.

## Final validation checkpoints

Dataset-level results:

```text
GSE32863 : matched 147 | FDR 119 | nominal  2 | not supported 29 | up 56 | down 91
GSE19804 : matched 144 | FDR 105 | nominal  7 | not supported 38 | up 71 | down 73
GSE57148 : matched 142 | FDR  82 | nominal  9 | not supported 59 | up 56 | down 86
GSE76925 : matched 144 | FDR  39 | nominal 13 | not supported 98 | up 93 | down 51
```

Repeated support:

```text
82 / 150 genes are FDR-supported in >=1 LUAD cohort and >=1 COPD cohort.
13 genes are FDR-supported in all four external datasets.
```

Directional concordance:

```text
LUAD : 116 / 141 = 82.27%
COPD :  66 / 137 = 48.18%
```

The 13 all-four FDR-supported genes are:

```text
CXCL12
CLIC4
ZEB2
EPS8
LMNB2
PSMD4
RPL12
MRPS26
RPL18
FAM189B
TALDO1
RPS14
SOD1
```

## Module-level testing

No Fisher exact test for MLCLA community-level external validation is part of the final workflow because the corrected primary MLCLA partition produced no community satisfying the prespecified qualifying criterion.

## Example validation command

For one processed dataset:

```bash
python scripts/07_external_validation/validate_shared_gene_set.py \
  --dataset GSE32863 \
  --disease LUAD \
  --expression PATH_TO_GSE32863_GENE_MATRIX.csv \
  --metadata PATH_TO_GSE32863_METADATA.csv \
  --shared-genes results/selected_mlcla_outputs/genuine_three_layer_shared_genes_150.csv \
  --case-label Tumor \
  --control-label Normal \
  --validate-final-dataset
```

After all four datasets have been validated:

```bash
python scripts/07_external_validation/summarize_external_validation.py \
  --shared-genes results/selected_mlcla_outputs/genuine_three_layer_shared_genes_150.csv \
  --result GSE32863=results/external_validation/GSE32863_shared150_validation.csv \
  --result GSE19804=results/external_validation/GSE19804_shared150_validation.csv \
  --result GSE57148=results/external_validation/GSE57148_shared150_validation.csv \
  --result GSE76925=results/external_validation/GSE76925_shared150_validation.csv \
  --validate-final
```
