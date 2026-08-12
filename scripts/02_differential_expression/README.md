# Differential-Expression Analysis

This directory contains the final Welch differential-expression workflow for the COPD GSE38974 and TCGA-LUAD discovery datasets.

## Statistical design

Differential-expression analysis is performed separately for miRNAs and mRNA-derived gene features in each disease.

The final workflow uses:

```text
test              Welch's two-sample t-test
COPD comparison   COPD vs control
LUAD comparison   tumor vs normal
effect            mean(case) - mean(control)
multiple testing  Benjamini-Hochberg FDR
significance      FDR <= 0.05
```

The supplied expression matrices must already be processed on the normalized log2 scale described in `scripts/01_preprocessing/`.

For LUAD, use the tumor-plus-normal phenotype-aligned matrices for differential expression. Primary-tumor-only matrices are reserved for network reconstruction.

## Files

### `_de_utils.py`

Shared validated implementation of:

- expression loading;
- phenotype/sample matching;
- Welch testing;
- BH correction;
- direction/status assignment;
- output and final-checkpoint validation.

Benjamini-Hochberg correction is applied across the complete set of successfully tested features within each disease/modality analysis.

### `differential_expression_COPD.py`

Run separately for:

```text
--modality miRNA
--modality mRNA
```

### `differential_expression_LUAD.py`

Run separately for:

```text
--modality miRNA
--modality mRNA
```

### `summarize_differential_expression.py`

Combines the four disease/modality summary files into one compact table corresponding to Supplementary Table S2.2.

## Outputs from each analysis

For an output prefix such as `COPD_miRNA_DE`, the runner writes:

```text
COPD_miRNA_DE_all_features.csv
COPD_miRNA_DE_FDR_significant.csv
COPD_miRNA_DE_top50_by_FDR.csv
COPD_miRNA_DE_summary.csv
COPD_miRNA_DE_sample_alignment_audit.csv
```

The full tested-feature table is retained so the FDR testing family is explicit.

The top-50 table is a mechanical FDR ranking intended as a reproducible input for heatmap/figure generation. It is not a separate statistical test.

## Final S2.2 checkpoints

At FDR <= 0.05:

| Dataset | Modality | Tested | DE | Up | Down |
|---|---|---:|---:|---:|---:|
| COPD | miRNA | 378 | 112 | 58 | 54 |
| COPD | mRNA | 15,641 | 1,847 | 975 | 872 |
| LUAD | miRNA | 1,046 | 245 | 132 | 113 |
| LUAD | mRNA | 19,203 | 3,972 | 2,050 | 1,922 |

Use:

```text
--validate-final
```

to require those exact counts. The validation gate checks the calculated result; it does not alter or force the result.

## Sample alignment

By default, only phenotype samples present in the supplied expression matrix are analyzed, and any missing phenotype samples are recorded in:

```text
*_sample_alignment_audit.csv
```

For a stricter rerun, add:

```text
--require-all-metadata-samples
```

to fail if any requested case/control metadata sample is absent from the expression matrix.

## Example

COPD miRNA:

```bash
python scripts/02_differential_expression/differential_expression_COPD.py \
  --expression data/processed/COPD_miRNA_expression_normalized.csv \
  --metadata PATH_TO_COPD_PHENOTYPE.csv \
  --modality miRNA \
  --validate-final
```

LUAD mRNA:

```bash
python scripts/02_differential_expression/differential_expression_LUAD.py \
  --expression PATH_TO_LUAD_TUMOR_NORMAL_MRNA_MATRIX.csv \
  --metadata PATH_TO_LUAD_PHENOTYPE.csv \
  --modality mRNA \
  --validate-final
```

After all four runs:

```bash
python scripts/02_differential_expression/summarize_differential_expression.py \
  --summary results/differential_expression/COPD_miRNA_DE_summary.csv \
  --summary results/differential_expression/COPD_mRNA_DE_summary.csv \
  --summary results/differential_expression/LUAD_miRNA_DE_summary.csv \
  --summary results/differential_expression/LUAD_mRNA_DE_summary.csv \
  --validate-final
```
