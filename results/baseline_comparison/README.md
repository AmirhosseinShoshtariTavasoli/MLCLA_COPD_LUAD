# Baseline Comparison

This folder contains selected machine-readable summary outputs from the **final corrected structural benchmark** reported for MLCLA-Net.

The final benchmark compares MLCLA-Net with Louvain, Leiden, asynchronous label propagation, greedy modularity, and connected components on the same harmonized **unweighted** three-layer supra-network.

## Important scope

The final manuscript benchmark is restricted to **structural partition properties**. Historical composite scores based on candidate yield, enrichment support, survival support, or previous retained MLCLA communities are not part of the corrected benchmark and are not reproduced here.

The benchmark evaluates:

- total number of communities;
- largest-community size;
- number of communities spanning all three layers;
- number of communities satisfying the prespecified qualifying rule;
- number of genuine three-layer shared genes represented in qualifying communities;
- whole-supra-network modularity;
- layer-specific modularity;
- average intralayer modularity;
- strict three-layer alignment of the frozen 150-gene set;
- runtime for baseline methods where recorded.

## Files

- `structural_benchmark_summary.csv`  
  Main method-level benchmark corresponding to Supplementary Table S4.1.

- `community_level_summary.csv`  
  Distributional community statistics corresponding to Supplementary Table S4.2.

- `strict_shared_gene_alignment.csv`  
  Strict three-layer shared-gene alignment results corresponding to Supplementary Table S4.3.

- `qualifying_communities.csv`  
  Communities satisfying the prespecified all-three-layer plus >=5-genuine-shared-gene rule, corresponding to Supplementary Table S4.4.

- `benchmark_configuration.csv`  
  Benchmark settings and methodological provenance corresponding to the non-hash portion of Supplementary Table S4.5.

## Interpretation

No single method was universally superior.

MLCLA-Net achieved the highest average intralayer modularity (0.5266), indicating strong preservation of layer-specific structure.

Louvain and Leiden achieved the highest whole-supra-network modularity (0.6339).

Strict three-layer alignment was highest for connected components, but this reflects a very large 9,115-node component and is treated as a broad-connectivity control rather than a selective multilayer community solution.

Leiden produced one qualifying community, and greedy modularity produced two. MLCLA-Net, Louvain, and label propagation produced none under the prespecified qualifying criterion.

## Missing full assignment files

This repository summary does not reconstruct full node-to-community assignment files or complete community-by-community audit tables from manuscript summary statistics.

Those files should be added only if recovered from the original corrected benchmark archive or regenerated using the audited final benchmark script and harmonized supra-network.
