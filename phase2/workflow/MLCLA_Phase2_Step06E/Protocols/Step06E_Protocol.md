# Secondary component-size conditional null and fixed module inventory

The audited Step06D primary result is graph p=0.002, with four
max-null-calibrated modules (12, 28, 34, 64), 194 distinct strict
coassigned HGNC identities, and 52 eligible modules. This additional
test was designed after observing Step06D and is explicitly secondary;
it does not replace the primary test or provide an independent cohort.

## Frozen design

- Same positive_60 graph, weighted objective, seed 42, matched Leiden
  initializer, coupling 0.10, greedy optimizer, 30-sweep cap and score
  eligibility of at least five coassigned shared identities.
- Preserve the exact disease-layer graphs, all identity participating
  nodes, one-to-one pairing and original degree strata. Compute source
  connected-component sizes separately on the intralayer graphs
  without interlayer links. Refine both endpoint degree bins by the
  respective component size bins: 2–9, 10–49, 50–199, 200 or more.
  Bins fixed before this sensitivity run; do not broaden them if results
  are unfavorable. Component identities, exact degrees, exact strengths
  and exact sizes are not conditioned on within a bin.
- For each of 499 randomized draws, permute LUAD endpoint slots within
  each joint stratum and fully rematch the independent Leiden start,
  then refit. Use the same deterministic draw seed schedule as Step06D
  on the refined strata; these are not independent statistical studies.
  Singleton slots stay fixed; report number permutable and actual
  changed slots. Require observed fit/score to reproduce.
- Max-score statistic across all eligible modules; plus-one empirical p
  against 499 null maxima, at alpha 0.05. Re-evaluate the same 52
  observed modules against this max distribution, but do not promote
  new modules. Report sensitivity support for all four frozen primary
  candidates regardless of success or failure. No search over other
  null definitions or seeds.

## Module inventory

For all four primary candidates regardless of sensitivity, retain each
layer's complete community membership and within-community edges, plus
the exact same-ID core (194 genes summed across disjoint modules).
Count source connected components, internal edges, edges with both
endpoints in the strict core, and exact HGNC gene pairs retained in both
layers. All counts descriptive: graphs are edge-selected using external
replication and this does not demonstrate independent module replication.
Save shared incident HGNC universe (1,596) and respective layer-specific
incident universes for future conditional enrichment. Do not equate
any of these with a genome-wide or expression-measured background.
No gene-set enrichment, functional annotation or biological claims at
this stage. Later biological analyses will need coverage-aware,
multiplicity-controlled testing and explicit recognition of the reuse
of validation datasets used in constructing the backbone.

The review ZIP contains aggregate tables and digest manifests only.
LOCAL_ONLY contains all detailed results and complete checkpoints.
