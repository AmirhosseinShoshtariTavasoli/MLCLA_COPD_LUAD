# Supplementary Archive S1

Supplementary Archive S1 contains the machine-readable structural benchmark
outputs for the final MLCLA-Net COPD–LUAD analysis.

## Benchmark scope

The benchmark compares six partitions of the same harmonized, unweighted
three-layer supra-network:

- MLCLA-Net
- Louvain
- Leiden
- Label Propagation
- Greedy Modularity
- Connected Components

Connected Components is included as a broad structural control.

The final supra-network contains:

```text
9,546 node-layer objects
185,353 unique intralayer edges
2,319 pairwise interlayer identity links
187,672 total supra-network edges
```

Every executable edge has weight 1.0.

## Frozen shared-gene set

`genuine_three_layer_shared_genes_150.csv` contains the frozen set of 150 genes
genuinely represented across all three biological layers.

This set is used for both qualifying-community evaluation and strict
three-layer alignment, but the two metrics are different.

A **qualifying community** must:

1. span all three biological layers; and
2. contain at least five genes from the frozen 150-gene set.

A gene is **strictly aligned** only when its COPD, cross-regulatory, and LUAD
layer-specific copies are assigned to the same community.

## Files

### Structural summaries

- `structural_benchmark_summary.csv` — method-level benchmark results.
- `community_detail.csv` — per-community size, layer coverage, and frozen shared-gene content.
- `qualifying_communities.csv` — the subset of communities satisfying the prespecified qualifying rule.
- `shared_gene_alignment_detail.csv` — strict alignment status for each of the 150 frozen genes under each method.
- `benchmark_configuration.csv` — compact benchmark configuration and source hashes.
- `benchmark_provenance.json` — software and execution provenance.
- `assignment_file_validation.csv` — assignment-file hashes and structural checkpoints.

### Frozen shared-gene set

- `genuine_three_layer_shared_genes_150.csv`

### Community assignments

- `MLCLA_assignments.csv`
- `Louvain_assignments.csv`
- `Leiden_assignments.csv`
- `LabelPropagation_assignments.csv`
- `GreedyModularity_assignments.csv`
- `ConnectedComponents_assignments.csv`

Each assignment file contains exactly 9,546 rows with:

```text
node,community
```

The node labels are preserved verbatim from the benchmark execution.

## Final structural checkpoints

```text
Method                Communities  Largest  3-layer  Qualifying  Strict aligned
MLCLA                        518     1,631        1           0          1 / 150
Louvain                      177     2,021       14           0         17 / 150
Leiden                       165     1,543       14           1         24 / 150
Label Propagation            443     4,713        8           0          5 / 150
Greedy Modularity            217     2,484        8           2         27 / 150
Connected Components         144     9,115        1           1        150 / 150
```

The qualifying-community file contains four rows in total:

- one Leiden community;
- two Greedy Modularity communities;
- one Connected Components community.

MLCLA-Net and Louvain have no qualifying community under the prespecified rule.

## Interpretation

This archive supports a structural benchmark only. It does not contain
cross-method enrichment scores, survival scores, candidate-yield scores,
module-level Fisher tests, or composite biological ranking scores.

Runtime for the primary MLCLA run was not captured in the final benchmark and
is therefore not imputed.

## Integrity

`SHA256_MANIFEST.json` contains SHA-256 hashes and byte sizes for all files in
this archive other than the manifest itself.
