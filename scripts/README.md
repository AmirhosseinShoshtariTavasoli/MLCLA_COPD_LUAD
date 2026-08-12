# Structural Baseline Comparison

This directory contains the community-detection baselines and structural comparison utilities used to benchmark MLCLA-Net on the same harmonized, unweighted three-layer supra-network.

## Methods

The final benchmark includes:

- MLCLA-Net
- Louvain
- Leiden
- Label Propagation
- Greedy Modularity
- Connected Components

Connected Components is included as a broad structural control rather than as a selective community-detection solution.

## Benchmark topology

All methods use the same executable supra-network:

```text
node-layer objects = 9,546
edges              = 187,672
weighting          = unweighted
edge weight        = 1.0 for every executable edge
```

The baseline scripts reject non-unit executable weights.

## Implementations and settings

### Louvain

```text
implementation = python-louvain best_partition
resolution     = 1.0
seed           = 42
```

### Leiden

```text
implementation = leidenalg
partition      = ModularityVertexPartition
seed           = 42
```

### Label Propagation

```text
implementation = networkx asyn_lpa_communities
seed           = 42
```

### Greedy Modularity

```text
implementation = igraph community_fastgreedy
```

### Connected Components

```text
implementation = networkx connected_components
role           = structural control
```

## Community labels

Baseline communities are relabeled deterministically after detection by:

1. decreasing community size;
2. lexicographic order of the smallest node identifier as a tie-breaker.

Labels therefore use forms such as:

```text
Leiden_00003
GreedyModularity_00002
ConnectedComponents_00000
```

## Structural metrics

`compare_methods.py` computes:

- total communities;
- largest-community size;
- number of communities spanning all three layers;
- number of qualifying communities;
- unique frozen shared genes represented in qualifying communities;
- strict three-layer shared-gene alignment;
- whole-supra-network modularity;
- COPD intralayer modularity;
- cross-regulatory intralayer modularity;
- LUAD intralayer modularity;
- average intralayer modularity;
- baseline runtime when a method run-summary file is supplied.

The benchmark is structural only. Enrichment, survival, candidate yield, and composite biological-ranking scores are not part of this comparison.

## Two distinct cross-layer definitions

### Qualifying community

A community qualifies when:

1. it contains node-layer objects from all three biological layers; and
2. it contains at least five genes from the frozen 150-gene genuine three-layer shared set.

A frozen gene can contribute to this count when it is represented in the community; its three layer-specific copies do not need to share that community label.

### Strict alignment

Strict alignment is a separate cross-method metric.

A frozen shared gene is strictly aligned only when its COPD, cross-regulatory, and LUAD layer-specific copies are all assigned to the same community.

## Running the baseline methods

From the repository root:

```bash
python scripts/05_baseline_comparison/run_louvain.py \
  --supra-edges results/selected_mlcla_outputs/supra_edges.csv

python scripts/05_baseline_comparison/run_leiden.py \
  --supra-edges results/selected_mlcla_outputs/supra_edges.csv

python scripts/05_baseline_comparison/run_label_propagation.py \
  --supra-edges results/selected_mlcla_outputs/supra_edges.csv

python scripts/05_baseline_comparison/run_greedy_modularity.py \
  --supra-edges results/selected_mlcla_outputs/supra_edges.csv

python scripts/05_baseline_comparison/run_connected_components.py \
  --supra-edges results/selected_mlcla_outputs/supra_edges.csv
```

## Comparing MLCLA-Net and baseline partitions

Example:

```bash
python scripts/05_baseline_comparison/compare_methods.py \
  --supra-edges results/selected_mlcla_outputs/supra_edges.csv \
  --shared-genes results/selected_mlcla_outputs/genuine_three_layer_shared_genes_150.csv \
  --assignment MLCLA=results/selected_mlcla_outputs/MLCLA_primary_community_assignments.csv \
  --assignment Louvain=results/baseline_comparison/louvain_assignments.csv \
  --assignment Leiden=results/baseline_comparison/leiden_assignments.csv \
  --assignment LabelPropagation=results/baseline_comparison/label_propagation_assignments.csv \
  --assignment GreedyModularity=results/baseline_comparison/greedy_modularity_assignments.csv \
  --assignment ConnectedComponents=results/baseline_comparison/connected_components_assignments.csv \
  --runtime-summary Louvain=results/baseline_comparison/louvain_run_summary.csv \
  --runtime-summary Leiden=results/baseline_comparison/leiden_run_summary.csv \
  --runtime-summary LabelPropagation=results/baseline_comparison/label_propagation_run_summary.csv \
  --runtime-summary GreedyModularity=results/baseline_comparison/greedy_modularity_run_summary.csv \
  --runtime-summary ConnectedComponents=results/baseline_comparison/connected_components_run_summary.csv
```

To verify structural outputs against the manuscript-reported benchmark, add:

```text
--validate-final
```

Runtime is intentionally excluded from this exact validation because elapsed time is hardware- and environment-dependent. The manuscript-reported baseline runtimes describe the original benchmark execution environment.

## Outputs

`compare_methods.py` writes:

```text
structural_benchmark_summary.csv
community_detail.csv
shared_gene_alignment_detail.csv
qualifying_communities.csv
benchmark_configuration.csv
```
