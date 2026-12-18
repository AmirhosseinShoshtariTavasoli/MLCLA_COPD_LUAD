# Step06B: independent community baselines
17 December 2026 | design frozen before fits

## Inputs
The reviewed positive_60 and nested positive_80 two-layer graph tables
from Step06A remain fixed and verified against their publicly recorded
SHA256 digests. Both layers retain genuine incident node memberships,
all components, and positive signed discovery Spearman rho as within-
layer weights. Do not cluster negative-only inventories using positive
modularity; do not promote provisional miRNA evidence.

## Methods and fit budget
Independent weighted NetworkX Louvain and igraph/leidenalg Leiden
(RBConfigurationVertexPartition), resolution gamma=1.0, using
seeds [42,0,1,...,18], 20 fits per graph/disease/method. Leiden runs until
its backend convergence condition; Louvain uses its standard threshold.
Record exact library versions. Total 160 layer fits, 80 paired
partitions. Seed 42 and primary positive_60 Leiden comparator
prespecified; report all runs, no best-seed selection. No network
changing or resampling. Verify direct weighted modularity
Q = sum_c (internal_weight_c/m - gamma*(volume_c/(2m))^2) against
the library calculation (RBConfiguration quality divided by 2m).
Discrepant values or missing assignments fail the run. Disconnected
communities counted not discarded. Measure algorithmic recurrence with
all 190 within-method seed-pair ARIs on all layer nodes and the shared
subset, not biological sample replication.

## Independent cross-layer matching
Restrict comparisons to the actual exact shared HGNC universe for each
graph. Compare label-invariant ARI and NMI between independent layer
partitions. Using the shared-gene contingency table, apply one-to-one
Hungarian maximum intersection matching; labels for unmatched communities
remain separate; zero-overlap matches do not create shared labels.
This is the maximum co-assigned identity count under one-to-one
relabelling without changing either independent layer partition.
It is a deliberately alignment-aware but non-joint comparator.
Report its fraction of all exact shared identities.

For community pairs with at least five shared genes, compute intersection
and Jaccard on shared-gene member sets. For ranking only, use
minus log10 hypergeometric upper tail given the two shared-set sizes
and the exact shared-universe size. This tail is NOT a valid
post-selection significance test. Report all qualifying pairs, maximum
score and seed-42 members. No cross-disease p-values in this step.
High degree, coverage, components, optimizer alignment and unequal
samples may explain apparent overlap.

## Proposed subsequent joint objective (frozen prior to these fits)
F = (Q_COPD+Q_LUAD)/2 + lambda * A, with raw positive rho weighted
layer modularities at gamma=1, and A = number of exact HGNC identity
pairs assigned to the same community / total identity pairs.
Equal layer normalization prevents the larger edge-volume layer from
dominating the scalar objective solely due to its edge mass.
Primary lambda=0.10, based on Phase 2 Step03C's fixed coupling, not
selected after exploring outcomes. Planned sensitivity grid
[0,0.05,0.10,0.25,0.50] with primary seed 42. Do not treat maximized F
at different lambda values as comparable model evidence. The matched
independent baseline's F at 0.10 is reported only for later like-for-like
objective comparison, and no joint method actually runs in Step06B.
Subsequent full-pipeline nulls must include selection over any tested
arms if they are used for significance claims. No adaptive optimizer
superiority assumed given earlier diagnostics.

## Outputs and reproducibility
Record all fit Q and runtime diagnostics, paired comparisons, stability
summaries, and only anonymized block labels in public overlap tables.
Labeled assignments, module-pair genes and all score details local;
public digest file pins those tables for later stages. Keep prior
artifacts unchanged. The included tests verify exact weighted Q,
matching, shared-tail scores, graph loader and pinned review integrity.
Real solver imports and a toy backend preflight run on the user's
environment; backend execution is not exercised by synthetic tests
on the packaging machine (optional solver packages not installed there).
