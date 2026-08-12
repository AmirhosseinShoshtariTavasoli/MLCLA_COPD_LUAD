# MLCLA-Net Core Scripts

This directory contains the core multilayer-network construction, MLCLA optimization, community-qualification, and convergence utilities used by the repository.

## Files

### `build_supra_network.py`

Builds the harmonized three-layer executable supra-network from the final disease-specific network edge tables.

The script:

- preserves genuine layer membership;
- creates an unweighted executable topology;
- adds pairwise identity links only for identifiers represented in the corresponding layers;
- extracts the genuine three-layer shared-gene set;
- writes network-composition summary statistics.

### `run_mlcla.py`

Runs the MLCLA-Net learning-automata optimization.

Primary parameters:

```text
lambda = 0.10
reward rate = 0.25
penalty rate = 0.05
maximum iterations = 1000
early-stopping patience = 40
random seed = 42
```

The implementation uses:

- uniform action probabilities over the candidate actions available at iteration 0;
- candidate labels from the current label, intralayer-neighbor labels, and same-identifier counterpart labels;
- stochastic action sampling;
- a linear reward-penalty update;
- local intralayer and cross-layer agreement;
- the objective

```text
mean intralayer modularity + lambda * interlayer alignment
```

The best-observed partition is retained.

### `extract_retained_communities.py`

Applies the prespecified qualifying-community rule to an MLCLA assignment file.

A qualifying community must:

1. contain node-layer objects from all three biological layers; and
2. contain at least five genes from the frozen genuine three-layer shared-gene set.

### `convergence_analysis.py`

Generates the MLCLA convergence profile from the optimization-history output. The best iteration is derived from the recorded objective trajectory rather than hard-coded into the plot.

## Primary run

After constructing the harmonized supra-network:

```bash
python scripts/04_mlcla_net/run_mlcla.py \
  --supra-edges results/selected_mlcla_outputs/supra_edges.csv \
  --lambda-value 0.10 \
  --reward-rate 0.25 \
  --penalty-rate 0.05 \
  --max-iterations 1000 \
  --patience 40 \
  --seed 42 \
  --run-label primary
```

For an exact checkpoint against the reported primary run, add:

```text
--validate-primary
```

This validation requires the executable input and optimization trajectory to reproduce the manuscript-reported primary checkpoints.

## Coupling sensitivity

Run the same implementation with all other parameters unchanged:

```bash
python scripts/04_mlcla_net/run_mlcla.py --supra-edges results/selected_mlcla_outputs/supra_edges.csv --lambda-value 0.25 --run-label lambda_0.25
python scripts/04_mlcla_net/run_mlcla.py --supra-edges results/selected_mlcla_outputs/supra_edges.csv --lambda-value 0.50 --run-label lambda_0.50
python scripts/04_mlcla_net/run_mlcla.py --supra-edges results/selected_mlcla_outputs/supra_edges.csv --lambda-value 1.00 --run-label lambda_1.00
```

## Community qualification

For the primary partition:

```bash
python scripts/04_mlcla_net/extract_retained_communities.py \
  --assignments results/selected_mlcla_outputs/MLCLA_primary_community_assignments.csv \
  --shared-genes results/selected_mlcla_outputs/genuine_three_layer_shared_genes_150.csv \
  --min-shared 5 \
  --expect-zero
```

## Convergence figure

```bash
python scripts/04_mlcla_net/convergence_analysis.py \
  --history results/selected_mlcla_outputs/MLCLA_primary_optimization_history.csv \
  --validate-primary \
  --output results/figures/Figure5_MLCLA_convergence_profile.png
```
