# Code Availability

The code supporting the MLCLA-Net workflow is publicly provided in this repository.

## Repository

```text
https://github.com/AmirhosseinShoshtariTavasoli/MLCLA_COPD_LUAD
```

## Included workflows

The repository contains audited scripts for:

- COPD and LUAD preprocessing;
- differential-expression analysis;
- miRNA–mRNA association-network reconstruction;
- gene co-expression-network reconstruction;
- harmonized three-layer supra-network construction;
- MLCLA-Net community detection and convergence analysis;
- interlayer-coupling sensitivity analysis;
- structural benchmarking against Louvain, Leiden, Label Propagation, Greedy Modularity, and Connected Components;
- functional enrichment of the frozen genuine three-layer shared-gene set;
- independent gene-level external validation;
- main-figure generation;
- supplementary-material and structural-benchmark reproducibility support.

Survival analysis is not part of the final harmonized workflow.

## Software environment

The Python environment can be recreated with either:

```bash
python -m venv .venv
pip install -r requirements.txt
```

or:

```bash
conda env create -f environment.yml
conda activate mlcla-net
```

The final structural benchmark provenance records the benchmark environment used for the corrected comparison, including Python 3.12.3, NetworkX 3.4.2, pandas 2.2.2, NumPy 1.26.4, and igraph 0.11.5.

## Reproducibility materials

Stage-specific usage instructions are provided in the corresponding `scripts/` subdirectory READMEs.

Additional machine-readable benchmark material is provided under:

```text
supplementary/Supplementary_Archive_S1/
```

including all six final community-assignment files, structural benchmark summaries, strict shared-gene alignment results, qualifying-community details, configuration information, provenance metadata, and SHA-256 integrity hashes.

## Data

Source GEO and TCGA/GDC expression data are not redistributed in this repository. See `data_availability.md` for accession information and data-access notes.

## Archival release

A stable GitHub release can be archived in a long-term research repository such as Zenodo. If a DOI is assigned, the DOI should also be added to `citation.cff` and the manuscript Code Availability statement.
