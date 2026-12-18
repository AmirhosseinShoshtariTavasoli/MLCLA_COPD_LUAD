# Step06C: weighted two-layer joint optimization and adaptive ablation
18 December 2026 | design before empirical joint fits

## Primary arm and controls
Use only positive_60 and its nested positive_80 variant. Verify their
reviewed graph byte hashes and Step06B independent partition hashes,
and replay the shared-gene alignment count and weighted modularity
for both conventional baselines on seeds 42,11,0. Use the prespecified
Step06B objective and coupling grid. Primary arm is positive_60,
lambda=.10, seed42, exact-gain greedy with its same-seed matched Leiden
start. This is a conventional control optimized for the biological
joint analysis; it is not the original MLCLA learning rule. Test
whether a learning-inspired proposal rule adds value separately.
Do not optimize lambda by observed score or declare algorithmic
superiority based on the single empirical graph.

For each graph and seed, run five greedy matched-Leiden fits (lambda
0,.05,.10,.25,.50) plus greedy identity start, adaptive matched-Leiden
start and uniform matched-Leiden start at .10. Total 48 fits.
Matched Leiden initialization retains separate layer partitions with
one-to-one maximum-count shared gene alignment. The identity-only
initialization starts each shared pair together and all other objects
as singletons. Independent matched Louvain F is also replayed for
each fit at its exact lambda; comparisons only within the same graph
and coupling. Three seeds are descriptive optimization recurrence.

## Objective and gain policy
Let m_l be total undirected positive rho weight in layer l, s_i the
intralayer weighted strength, V_lc the sum of strengths in community c,
and W_lc the sum of within-community undirected edge weights.
Q_l = sum_c[W_lc/m_l - (V_lc/(2m_l))^2].
F=(Q_COPD+Q_LUAD)/2 + lambda*(coassigned exact identities/N).
Resolution 1; true node-layer membership; no sign flipping, artificial
nodes, or miRNA edges.

Exact move from old x to new y has gain
  (w_iy-w_ix)/(2m_l) + s_i*(V_lx-V_ly-s_i)/(4m_l^2)
  + lambda*(delta identity matches)/N.
Candidate labels are neighboring intralayer and identity communities
plus new singleton, excluding current label. An unconnected community
cannot outperform the singleton for this objective with nonnegative
coupling and positive within-layer weights. Greedy chooses highest
gain with deterministic smallest label tie break; accept only >1e-12.
After each randomized sequential sweep, compute all connected community
merge gains exactly and accept a sorted set of disjoint positive merges.
Nonadjacent merges have no positive gain. For two communities the gain
is normalized cross-community weight including identity reward minus
sum_l[V_lx*V_ly/(4m_l^2)]. Directly recompute the full objective each
sweep and require agreement with summed gains within 1e-9 and
nondecreasing objective. Greedy stops at no moves/merges or 30 sweeps;
report residual move and merge counts/gains even at the budget.

## Learning-inspired ablation
Reuse the Phase 2 Step03A stochastic proposal hyperparameters:
reward .25, penalty .05, uniform exploration mixing .10, weight for a
new action 1e-6. Preserve action probabilities over surviving labels,
renormalize; treat singleton as symbolic action -1. Positive exact-gain
proposal is rewarded and accepted; nonpositive is penalized and not
accepted. Uniform selects uniformly from the same candidates without
learning. All use identical initial matched Leiden, primary lambda,
seeded node-order stream, equal maximum sweeps and the same exact
positive merge policy. Record missed positive move opportunities,
objective, alignment and modularity; compare adaptive and uniform
against greedy on the same graph/seed. This is an objective-aligned
learning-inspired ablation, not the historical local-reward MLCLA
implementation. It does not establish a general performance claim.
No retuning of learning rates after empirical results.

## Module interpretation and reproducibility
Record objective before and after, Q per layer, identity alignment,
ARI versus independent Leiden for each layer, seed-pair ARI, eligible
shared modules with >=5 exactly coassigned HGNC pairs, and maximum
-log10 hypergeometric overlap ranking statistic conditional on the
shared-gene universe (same size-adjusted ranking as Step06B).
The score is descriptive because optimization directly uses identities;
neither overlap counts nor ranking scores are significance tests.
The next stage must run full-pipeline correspondence nulls with
rematching of independent starts and reoptimization under permuted
identity slots, including the primary arm's selection over modules.
Sensitivity arms may not be used to replace a nonsignificant primary
result without correcting the associated selection.

Public reports contain aggregates, trace and anonymous module indices.
All gene-level partitions and members remain local, with hashes in
the review bundle for future verification. Tests cover exact weighted
Q, all candidate move/positive merge deltas, probability updates,
monotonicity, deterministic repeats and immutable report bytes.
Real empirical execution remains to be verified locally.
