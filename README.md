<!-- mlcla-phase2-step09-10-extension -->
## Phase II — Steps 09–10 extension

[Current Step 09–10 reproducibility extension](phase2/extension/README.md): conventional partitions, disease–control differential coherence, donor-mapped COPD sensitivity, consensus WGCNA and matched external-coherence comparisons. The original Phase II freeze and historical Phase 1 are preserved. Inspect the aggregate numerical reports, analysis snapshots, figure-reproduction inputs and separate extension integrity verifier. The extension documents mixed comparative findings, partial donor mapping and other limitations; it does not establish overall method superiority or independent replication.

---

# Phase 2 - Revised Study

The substantially revised analysis, computational workflow,
reproducibility materials, and frozen numerical results are
available in the [Phase 2 directory](phase2/README.md).

The original Phase 1 repository is preserved under the
v1.0-phase1 version tag.

The following documentation describes the historical Phase 1 study.

---

# MLCLA-Net: A Multilayer Cellular Learning Automata Framework for Evaluating Cross-Disease Transcriptomic Community Structure in COPD and Lung Adenocarcinoma

This repository contains the code, configuration files, selected outputs, supplementary materials, and provenance information supporting the manuscript:

**MLCLA-Net: A Multilayer Cellular Learning Automata Framework for Evaluating Cross-Disease Transcriptomic Community Structure in COPD and Lung Adenocarcinoma**

## Overview

MLCLA-Net is a multilayer transcriptomic framework designed to evaluate whether molecular signals shared between chronic obstructive pulmonary disease (COPD) and lung adenocarcinoma (LUAD) form coherent cross-disease network communities when disease-specific topology, miRNA-associated cross-regulatory information, and genuine cross-layer molecular identity are represented simultaneously.

The final workflow includes:

- COPD miRNA–mRNA association-network reconstruction;
- COPD gene co-expression-network reconstruction;
- LUAD miRNA–mRNA association-network reconstruction;
- LUAD gene co-expression-network reconstruction;
- harmonized three-layer supra-network construction;
- Multilayer Cellular Learning Automata (MLCLA) optimization;
- interlayer-coupling sensitivity analysis;
- structural benchmarking against established community-detection methods;
- identification of genes genuinely represented across all three layers;
- functional enrichment of the frozen genuine three-layer shared-gene set;
- independent gene-level external validation;
- manuscript and supplementary figure generation;
- reproducibility and provenance reporting.

The final harmonized analysis distinguishes **shared molecular identity** from **shared community structure**. Although 150 genes are genuinely represented across all three layers, no MLCLA community satisfies the prespecified cross-disease qualifying criterion in the primary analysis or in the tested λ-sensitivity runs. Downstream biological interpretation therefore uses the frozen 150-gene genuine three-layer shared set.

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
│   ├── 01_preprocessing/
│   ├── 02_differential_expression/
│   ├── 03_network_reconstruction/
│   ├── 04_mlcla_net/
│   ├── 05_baseline_comparison/
│   ├── 06_enrichment/
│   ├── 07_external_validation/
│   ├── 09_figures/
│   └── _utils.py
├── example_data/
├── results/
└── supplementary/
    ├── Supplementary_Archive_S1/
    └── Supplementary_Figures/
```

`08_survival/` is intentionally absent because survival analysis is not part of the final harmonized workflow.

Stage-specific usage and input requirements are documented in the README files within the corresponding script directories.

## Discovery datasets

### COPD

**GEO accession: GSE38974**

- miRNA platform: GPL7723
- mRNA platform: GPL4133

### Lung adenocarcinoma

**TCGA-LUAD**

- miRNA-seq expression
- mRNA RNA-seq expression

Tumor and normal samples are used for differential-expression analysis, whereas matched primary-tumor profiles are used for the LUAD network-reconstruction analyses.

## External validation

Independent gene-expression validation uses:

**LUAD tumor versus normal**

- GSE32863
- GSE19804

**COPD versus control**

- GSE57148
- GSE76925

Source GEO and TCGA/GDC data are not redistributed in this repository. See `data_availability.md`.

## Harmonized multilayer network

The final three-layer supra-network contains:

1. **COPD gene co-expression layer**
2. **miRNA-associated cross-regulatory layer**
3. **LUAD gene co-expression layer**

Final network checkpoints:

| Component | Value |
|---|---:|
| COPD node-layer objects | 5,076 |
| Cross-regulatory node-layer objects | 1,996 |
| LUAD node-layer objects | 2,474 |
| Total node-layer objects | 9,546 |
| Unique intralayer edges | 185,353 |
| Pairwise interlayer identity links | 2,319 |
| Total supra-network edges | 187,672 |
| Non-ambiguous identifiers represented in at least two layers | 2,019 |
| Genuine genes represented across all three layers | 150 |

The 2,019 multi-layer identifiers are counted after exclusion of four unresolved ambiguous identifier matches.

The executable supra-network is unweighted: every retained executable edge has weight **1.0**.

## MLCLA-Net configuration

Primary parameters:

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

Primary-run checkpoints:

| Metric | Value |
|---|---:|
| Best iteration | 92 |
| Termination iteration | 132 |
| Best global objective | 0.5284 |
| Average intralayer modularity | 0.5266 |
| Interlayer alignment | 0.0178 |

The global objective combines average intralayer modularity with a same-identifier interlayer-alignment component.

## Cross-disease community criterion

A qualifying community must:

1. contain node-layer objects from all three biological layers; and
2. contain at least five genes from the independently frozen 150-gene genuine three-layer shared set.

This criterion is distinct from **strict three-layer alignment**, which requires all three layer-specific copies of a shared gene to receive the same community label.

No qualifying MLCLA community is identified at λ = 0.10, 0.25, 0.50, or 1.00.

## Interlayer-coupling sensitivity

| λ | Best iteration | Termination | Global objective | Avg. intralayer modularity | Interlayer alignment | Qualifying communities |
|---:|---:|---:|---:|---:|---:|---:|
| 0.10 | 92 | 132 | 0.5284 | 0.5266 | 0.0178 | 0 |
| 0.25 | 246 | 286 | 0.5566 | 0.5266 | 0.1200 | 0 |
| 0.50 | 122 | 162 | 0.5817 | 0.3583 | 0.4467 | 0 |
| 1.00 | 488 | 528 | 1.2074 | 0.2074 | 1.0000 | 0 |

Because λ contributes directly to the objective, objective values across different λ settings should not be interpreted as directly comparable standalone partition-quality scores.

## Structural benchmarking

The final structural benchmark compares MLCLA-Net with:

- Louvain;
- Leiden;
- Label Propagation;
- Greedy Modularity;
- Connected Components.

All methods use the same unweighted 9,546-node / 187,672-edge supra-network.

Connected Components is treated as a broad structural control.

The benchmark evaluates community structure, intralayer and supra-network modularity, strict alignment of the frozen shared genes, and the number of communities satisfying the prespecified cross-disease criterion. It is not a cross-method biological-enrichment or survival benchmark.

Machine-readable benchmark assignments and summaries are provided in:

```text
supplementary/Supplementary_Archive_S1/
```

## Functional enrichment

Functional enrichment is performed on the **frozen 150 genuine three-layer genes** using a preferred background of **7,084 harmonized-network gene-like identifiers**.

GSEApy/Enrichr libraries:

- GO_Biological_Process_2025
- GO_Molecular_Function_2025
- GO_Cellular_Component_2025
- KEGG_2021_Human
- Reactome_2022
- WikiPathways_2024_Human

Significance is defined as adjusted P value (FDR) < 0.05.

The final analysis contains **78 FDR-significant annotations** across these resources.

## External validation

The frozen 150-gene set is independently evaluated in GSE32863, GSE19804, GSE57148, and GSE76925.

Welch's two-sample t-test is applied across all genes in each validation dataset, followed by Benjamini–Hochberg correction across all genes tested. The frozen 150-gene set is extracted only after this dataset-wide correction.

Final repeated-support checkpoints:

- **82/150** genes are FDR-supported in at least one LUAD cohort and at least one COPD cohort.
- **13 genes** are FDR-supported in all four external datasets.
- LUAD directional concordance: **116/141 = 82.27%**
- COPD directional concordance: **66/137 = 48.18%**

## Installation

### pip / virtual environment

```bash
git clone https://github.com/AmirhosseinShoshtariTavasoli/MLCLA_COPD_LUAD.git
cd MLCLA_COPD_LUAD

python -m venv .venv
```

Linux/macOS:

```bash
source .venv/bin/activate
pip install -r requirements.txt
```

Windows:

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

The public workflow is organized into:

1. preprocessing;
2. differential-expression analysis;
3. disease-specific network reconstruction;
4. supra-network construction and MLCLA-Net analysis;
5. structural baseline comparison;
6. functional enrichment;
7. external validation;
8. main-figure generation.

Exact command-line usage is documented inside the corresponding `scripts/` subdirectories.

## Supplementary materials

The `supplementary/` directory contains:

- the final supplementary-table document;
- the final supplementary-figure document;
- individual Supplementary Figures S1–S5;
- Supplementary Archive S1 containing machine-readable structural benchmark assignments, summaries, provenance, and SHA-256 integrity information.

## Data and code availability

See:

- `data_availability.md`
- `code_availability.md`

## Citation

Citation metadata are provided in `citation.cff`.

If you use this repository or the MLCLA-Net framework, please cite the accompanying manuscript. A publication DOI can be added to `citation.cff` after assignment.

## License

This repository is released under the MIT License. See `LICENSE`.
