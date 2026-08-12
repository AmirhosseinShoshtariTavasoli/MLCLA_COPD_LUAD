# External Validation Results

This folder contains selected machine-readable outputs from the **final harmonized external-validation analysis** of MLCLA-Net.

## Final validation target

External validation was performed on the frozen set of **150 genes genuinely represented across all three layers** of the harmonized COPD–miRNA-associated–LUAD supra-network.

The validation cohorts contain mRNA/gene-expression measurements; therefore, the corrected workflow evaluates the gene-level shared set rather than historical miRNA-like anchors or historical MLCLA community labels.

## Validation cohorts

Two independent LUAD tumor-versus-normal cohorts:

- GSE32863
- GSE19804

Two independent COPD-versus-control cohorts:

- GSE57148
- GSE76925

Expected phenotype counts were checked before analysis.

## Statistical procedure

For each external dataset:

1. probes were mapped to gene symbols using the corresponding platform annotation;
2. multiple probes mapping to the same gene were collapsed by mean expression;
3. expression values were log2-transformed where required;
4. case and control groups were compared using Welch's two-sample t-test;
5. Benjamini-Hochberg correction was applied across **all genes tested in that external dataset**;
6. results for the frozen 150-gene set were then extracted.

Validation categories:

- **FDR-supported**: FDR < 0.05
- **Nominal**: P < 0.05 and FDR >= 0.05
- **Not supported**: otherwise

Cross-disease FDR support requires FDR < 0.05 in at least one LUAD cohort and at least one COPD cohort.

## Files

- `validation_dataset_characteristics.csv`  
  Dataset, platform, sample counts, gene counts, transformation status, and preflight status.

- `validation_method_summary.csv`  
  Final statistical and correction procedure.

- `dataset_level_validation_summary.csv`  
  Matched, FDR-supported, nominal, unsupported, upregulated, and downregulated counts for the frozen 150-gene set.

- `cross_disease_support_summary.csv`  
  Final repeated-support counts across LUAD and COPD validation cohorts.

- `directional_concordance.csv`  
  Directional concordance between the two independent LUAD cohorts and between the two independent COPD cohorts.

- `all_four_fdr_supported_genes.csv`  
  Signed log2 fold changes for the 13 genes FDR-supported in all four external datasets.

## Final summary

Most of the frozen 150-gene set was measurable in each external dataset.

- GSE32863: 147 matched; 119 FDR-supported
- GSE19804: 144 matched; 105 FDR-supported
- GSE57148: 142 matched; 82 FDR-supported
- GSE76925: 144 matched; 39 FDR-supported

Across all validation datasets:

- **82 genes** were FDR-supported in at least one LUAD cohort and at least one COPD cohort.
- **13 genes** were FDR-supported in all four external datasets.

Directional concordance was:

- LUAD: 116/141 = **82.27%**
- COPD: 66/137 = **48.18%**

CXCL12 showed reproducible disease-context-dependent directionality: downregulated in both LUAD cohorts but upregulated in both COPD cohorts.

LMNB2 was upregulated in all four cohorts and represents the clearest same-direction signal among the genes FDR-supported in every validation dataset.

## Scope and interpretation

The corrected workflow does **not** perform module-level Fisher exact tests because no corrected MLCLA community satisfied the prespecified qualifying criterion.

Historical module-level and survival-based validation results are not part of the final harmonized analysis and should not be added to this folder.

External statistical replication provides independent expression-level support for the shared-gene set. It does not establish direct miRNA-mRNA regulation, causal equivalence between COPD and LUAD, or preservation of the complete multilayer topology.
