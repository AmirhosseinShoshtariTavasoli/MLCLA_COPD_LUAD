# Step06D: conditional primary correspondence calibration
18 December 2026 | design before null draws

## Frozen primary fit and null
The primary graph, objective, initializer, policy, seed, coupling and
sweep budget are those fixed by Step06B/C before the observed joint
results: positive_60 with weighted positive rho edges, matched Leiden
start, exact greedy joint optimization, lambda=.10 and seed42. The
observed fit must reproduce the archived assignment exactly, together
with its objective, alignment, all eligible modules and scores.
The inferential test is restricted to that one graph/arm/seed; no
retuning after the observed or null scores. All other Step06C arms are
descriptive only. No learning superiority claim.

Use 499 independent seeded correspondence permutations
(random.Random(202612180600 + draw), draw=1..499).
Preserve both complete intralayer weighted graphs, all node-layer
memberships and degree/strength values, and the set of 1596 participating
nodes in each layer. Keep COPD anchors fixed. Define within-layer
degree tertile categories using observed shared participants, with
ceil(N/3) and ceil(2N/3) order statistics as inclusive cutpoints;
tied degrees stay together, even if a bin is empty. A slot belongs
to the pair of its observed COPD and LUAD degree bins. Within each
joint-bin stratum, uniformly permute the original LUAD counterpart
nodes. Preserve all strata, including singletons; do not reject
draws with unchanged slots or ties. Record degree cutpoints, stratum
sizes, changed slots and exact mapping for every draw.
These shuffles represent hypothetical correspondence, not true
gene identities. The null preserves degree bins and participation
but not exact degree within bins, component-size distributions,
degree/strength correlations within bins or molecular annotation.

## Full procedure repeated per draw
Retain the seed42 independent weighted Leiden partitions; they are
deterministic fixed inputs independent of identity permutation.
Recompute the Hungarian maximum-intersection alignment on shuffled
identity slots, giving the new matched independent start. Reoptimize
with unchanged greedy moves, merges and audit from Step06C. Compute
each eligible module's ranking statistic from assigned identity slots:
k = both endpoints coassigned; a and b = shared-slot counts per layer
inside that community; N=1596. Require k>=5; score is negative log10
of upper hypergeometric overlap tail, given N,a,b. Ranking tail itself
is not an inferential p-value. Take maximum over eligible modules,
or zero if none. This explicitly accounts for search over modules,
matching and full coupling optimization. Record independent matched
alignment and independent maximum pair score as descriptive controls,
not separate inferential tests.

## Calibration
For the observed primary maximum and each eligible observed module
score T, use (1 + number of null maxima >= T)/(499+1), counting
numerical ties conservatively within 1e-12. Apply max-null adjusted
p<=.05; no unadjusted hypergeometric p-values interpreted as tests.
The observed graph p is the max statistic's Monte Carlo p, equal
to the best eligible module adjusted p when any is eligible.
Resolution .002; no optional stopping and no excluding difficult
draws. Conditional exchangeability in degree strata is the
assumption, not patient-level or population-level validation.
The test does not establish that the biological datasets, clinical
confounding, network estimation or sample size differences are
controlled by this randomization.

Also report seed42 observed eligible module recurrence against the
previous seed11 and seed0 primary arm: choose best Jaccard on
node-layer memberships, then evaluate strict coassigned identity
Jaccard for the same match; not significance, no rematching by
strict identity Jaccard, no one-to-one module match required.
Maintain all results including failure to reject the null.

## Files and testing
Verify public Step06A/B/C reports and original graph and partition
tables. Each draw is checkpointed with config fingerprint, row number,
sha256, permuted counterparts, partition, metrics and trace. No
successful draw skipped except a digest-verified completed checkpoint
under identical config. Fresh full run 500 fits. A completed output
is never resumed. Export aggregate null metrics, max-null adjusted
module tests, degree-strata summaries, observed metrics, recurrence,
frozen config and checksums. Individual observed members, null
partitions and mappings are stored locally in CSV and compressed NPZ.
The public local_artifact_sha256 file pins the graph-ready module
tables and all-draw arrays. No patient data exported.
Tests check permutation constraints, rematching, positive objective
gain, plus-one p and ties, checkpoint integrity, deterministic runs,
module recurrence and multiprocessing spawn on a synthetic fixture.
Real null distributions and observed empirical replay still need
verification on the user's own machine.
