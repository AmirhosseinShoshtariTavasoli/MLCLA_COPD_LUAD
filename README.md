# MLCLA-Net: A Multilayer Cellular Learning Automata Framework for Evaluating Cross-Disease Transcriptomic Community Structure in COPD and Lung Adenocarcinoma

This repository contains code, configuration files, selected outputs, and reproducibility materials associated with the manuscript:

**MLCLA-Net: A Multilayer Cellular Learning Automata Framework for Evaluating Cross-Disease Transcriptomic Community Structure in COPD and Lung Adenocarcinoma**

## Overview

MLCLA-Net is a multilayer transcriptomic framework designed to evaluate whether molecular signals shared between chronic obstructive pulmonary disease (COPD) and lung adenocarcinoma (LUAD) form coherent cross-disease network communities when disease-specific topology, miRNA-associated cross-regulatory information, and genuine cross-layer molecular identity are represented simultaneously.

The workflow includes:

* COPD miRNA–mRNA association-network reconstruction
* COPD gene co-expression-network reconstruction
* LUAD miRNA–mRNA association-network reconstruction
* LUAD gene co-expression-network reconstruction
* Harmonized three-layer supra-network construction
* Multilayer Cellular Learning Automata (MLCLA) optimization
* Interlayer-coupling sensitivity analysis
* Structural benchmarking against established community-detection methods
* Identification of genes genuinely represented across all three layers
* Functional enrichment analysis of the genuine three-layer shared-gene set
* External validation in independent COPD and LUAD expression datasets
* Generation of manuscript and supplementary outputs
* Reproducibility and provenance reporting

The final harmonized analysis distinguishes **shared molecular identity** from **shared community structure**. Although 150 genes were genuinely represented across all three layers, no MLCLA community satisfied the prespecified cross-disease qualifying criterion in the primary analysis. Downstream biological interpretation therefore focuses on the genuine 150-gene three-layer shared set rather than on historical retained MLCLA community labels.

## Repository structure

```text
MLCLA_COPD_LUAD/
├── README.md
├── LICENSE
├── requirements.txt
├── environment.yml
├── data_availability.md
├── code_availability.md
├── citation.cff
├── config/
├── scripts/
├── example_data/
├── results/
└── supplementary/
```

The `scripts/` directory contains the stage-specific preprocessing, differential-expression, network-reconstruction, MLCLA-Net, benchmarking, enrichment, external-validation, and figure-generation workflows.

The exact executable sequence and required inputs are documented with the corresponding audited scripts.

## Main datasets

### Discovery datasets

#### COPD

**GEO accession: GSE38974**

* miRNA platform: GPL7723
* mRNA platform: GPL4133

#### Lung adenocarcinoma

**TCGA-LUAD**

* miRNA-seq expression data
* mRNA RNA-seq expression data

### External validation datasets

Independent gene-expression datasets used for external validation were:

**LUAD tumor versus normal**

* GSE32863
* GSE19804

**COPD versus control**

* GSE57148
* GSE76925

Raw GEO and TCGA/GDC datasets are not redistributed in this repository. Instructions and accession information are provided in `data_availability.md`.

## Harmonized multilayer network

The final MLCLA-Net analysis used a three-layer supra-network consisting of:

1. **COPD gene co-expression layer**
2. **miRNA-associated cross-regulatory layer**
3. **LUAD gene co-expression layer**

The harmonized supra-network contained:

* COPD layer nodes: **5,076**
* Cross-regulatory layer nodes: **1,996**
* LUAD layer nodes: **2,474**
* Total node-layer objects: **9,546**
* Unique intralayer edges: **185,353**
* Pairwise interlayer identity links: **2,319**
* Total supra-network edges: **187,672**
* Identifiers represented in at least two layers: **2,019**
* Genuine genes represented across all three layers: **150**

The executable supra-network is unweighted, with all retained executable edges assigned a weight of 1.0.

## MLCLA-Net configuration

The primary MLCLA configuration was:

```yaml
mlcla:
  interlayer_lambda: 0.10
  sensitivity_lambdas:
    - 0.25
    - 0.50
    - 1.00
  max_iterations: 1000
  reward_rate: 0.25
  penalty_rate: 0.05
  early_stopping_patience: 40
  random_seed: 42
```

### Primary-run results

* Primary interlayer coupling, λ: **0.10**
* Best iteration: **92**
* Termination iteration: **132**
* Best global objective: **0.5284**
* Average intralayer modularity: **0.5266**
* Internal interlayer alignment: **0.0178**

The optimization objective combines average intralayer modularity with an interlayer same-identifier alignment component.

The best solution occurred at iteration 92. Optimization terminated at iteration 132 after the predefined 40-iteration early-stopping patience interval elapsed without further improvement.

## Cross-disease community criterion

A qualifying cross-disease community was prespecified as a community that:

1. contained node-layer objects from all three layers; and
2. contained at least five genes genuinely represented across all three layers.

Under this criterion:

**Qualifying MLCLA communities at λ = 0.10: 0**

No qualifying MLCLA communities were identified at the prespecified sensitivity settings λ = 0.25, 0.50, or 1.00 either.

Accordingly, the final downstream biological analyses use the **150 genuine three-layer shared genes** as the cross-disease molecular set rather than treating historical MLCLA community labels as validated cross-disease modules.

## Interlayer-coupling sensitivity

Sensitivity analysis was performed at λ values of 0.25, 0.50, and 1.00 while keeping the remaining MLCLA parameters fixed.

|    λ | Best iteration | Termination iteration | Global objective | Avg. intralayer modularity | Internal alignment | Qualifying communities |
| ---: | -------------: | --------------------: | ---------------: | -------------------------: | -----------------: | ---------------------: |
| 0.10 |             92 |                   132 |           0.5284 |                     0.5266 |             0.0178 |                      0 |
| 0.25 |            246 |                   286 |           0.5566 |                     0.5266 |             0.1200 |                      0 |
| 0.50 |            122 |                   162 |           0.5817 |                     0.3583 |             0.4467 |                      0 |
| 1.00 |            488 |                   528 |           1.2074 |                     0.2074 |             1.0000 |                      0 |

Because λ contributes directly to the MLCLA objective, objective values obtained under different λ settings should not be interpreted as directly comparable standalone measures of partition quality. Average intralayer modularity and interlayer alignment are reported separately to characterize the structural trade-off.

## Structural benchmarking

The harmonized MLCLA partition was compared with the following community-detection approaches using the same unweighted supra-network:

* Louvain
* Leiden
* Label propagation
* Greedy modularity
* Connected components

The benchmark evaluates structural characteristics including:

* number and size of communities
* average intralayer modularity
* whole-supra-network modularity
* strict three-layer alignment of the 150 genuine shared genes
* number of communities satisfying the prespecified cross-disease criterion

The benchmark is intended to characterize differences in partitioning behavior rather than to claim universal superiority of one method.

MLCLA showed the strongest preservation of average intralayer modular structure among the evaluated methods, whereas other methods showed different degrees of cross-layer aggregation.

## Functional enrichment

Functional enrichment was performed on the **150 genes genuinely represented across all three layers** of the harmonized supra-network.

The analysis included:

* Gene Ontology Biological Process
* Gene Ontology Molecular Function
* Gene Ontology Cellular Component
* KEGG
* Reactome
* WikiPathways

Enrichment was implemented using GSEApy/Enrichr, with Benjamini–Hochberg-adjusted P values used for multiple-testing control.

Overlapping annotations across databases are interpreted as convergent biological themes rather than as statistically independent pathway discoveries.

## External validation

External validation focused on the 150 genuine three-layer shared genes.

Two independent LUAD datasets and two independent COPD datasets were evaluated:

* GSE32863
* GSE19804
* GSE57148
* GSE76925

Validation was performed at the gene-expression level because the independent validation datasets contain mRNA/gene-expression measurements.

The validation analysis evaluates statistical support and directional concordance while avoiding interpretation of statistical replication as evidence of direct miRNA–mRNA regulation.

## Installation

### pip

```bash
git clone https://github.com/AmirhosseinShoshtariTavasoli/MLCLA_COPD_LUAD.git
cd MLCLA_COPD_LUAD

python -m venv .venv
```

On Linux/macOS:

```bash
source .venv/bin/activate
pip install -r requirements.txt
```

On Windows:

```powershell
.venv\Scripts\activate
pip install -r requirements.txt
```

### conda

```bash
git clone https://github.com/AmirhosseinShoshtariTavasoli/MLCLA_COPD_LUAD.git
cd MLCLA_COPD_LUAD

conda env create -f environment.yml
conda activate mlcla-net
```

## Reproducing the analysis

The analysis is organized into sequential stages covering:

1. preprocessing
2. differential-expression analysis
3. disease-specific network reconstruction
4. harmonized supra-network construction
5. MLCLA optimization and convergence analysis
6. interlayer-coupling sensitivity analysis
7. structural benchmark comparison
8. genuine three-layer shared-gene extraction
9. functional enrichment
10. external validation
11. figure and supplementary-output generation

Scripts should be executed only after the required GEO and TCGA/GDC input datasets have been obtained and prepared as described in `data_availability.md`.

Exact command-line instructions will correspond to the audited scripts contained in the final repository.

## Reproducibility notes

Key settings used in the final harmonized analysis include:

* Random seed: **42**
* Primary interlayer coupling λ: **0.10**
* Reward rate: **0.25**
* Penalty rate: **0.05**
* Maximum MLCLA iterations: **1,000**
* Early-stopping patience: **40 iterations**
* Cross-disease community criterion: **all three layers + at least five genuine three-layer shared genes**
* Gene co-expression threshold: **|Spearman ρ| ≥ 0.60**
* LUAD miRNA–mRNA association threshold: **|Spearman ρ| ≥ 0.40 and FDR ≤ 0.10**
* Multiple-testing correction: **Benjamini–Hochberg FDR**

Additional configuration values, file provenance, and analysis-specific settings are provided in the corresponding configuration and supplementary files.

## Interpretation

The final harmonized analysis supports a distinction between molecular overlap and community-level organization.

A set of 150 genes was genuinely represented across the COPD gene, cross-regulatory, and LUAD gene layers. However, these shared genes did not consolidate into an MLCLA community satisfying the predefined cross-disease criterion under any tested interlayer-coupling setting.

The results therefore support **distributed cross-disease molecular overlap** rather than a claim that COPD and LUAD are connected through a small number of strongly preserved multilayer regulatory communities.

## Data and code availability

See:

* `data_availability.md`
* `code_availability.md`

for dataset-access instructions, code availability, and reproducibility information.

## Citation

Citation information will be provided in `citation.cff`.

If you use this repository or the MLCLA-Net framework, please cite the associated manuscript after publication.

## License

This repository is released under the MIT License. See `LICENSE`.
