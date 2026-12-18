# Step06A: revised two-layer graph construction
17 December 2026 | design before computation

## Decision following Step05E
Step05E recovered 17 strict contextual candidate edges across both
diseases and correlation signs at 12/20 stability, of which 11 are
incident on a positive mRNA backbone. It found no shared strict-evidence
mature/precursor locus pair at either threshold. The archived database
release is unverified. Therefore do not add miRNA-mRNA edges, precursor
identity links or artificial copies into the confirmatory network.
Retain all prior exploratory outputs unchanged and report the negative
finding. This is a material change from the original three-layer
manuscript, not a cosmetic reformatting.

## Frozen graph family
Reconcile the exact reviewed Step05C evidence NPZ arrays against the
Step05A/B discovery and stability arrays and Step04F expression-eligible
HGNC IDs. Reproduce Step05D all eight sign/stability topology summaries
and both positive shared-gene counts. Pin Step05E's uploaded report
manifest and all five report hashes, independent of the inaccessible
uploaded ZIP. This run does not repeat the target database audit.
The four graph variants are:
- positive_60 (primary): BY-supported positive edges, >=12/20 discovery
  selection frequency, external effect and joint evidence as in Step05C.
  COPD requires both external COPD cohorts; LUAD requires the verified
  GSE32863 cohort. This asymmetry and sample-size/coverage differences
  limit direct biological interpretation.
- positive_80: nested >=16/20 sensitivity of the same family and
  replication decisions, not a new multiple-testing family.
- negative_60 and negative_80: analogous negative sign edge inventories,
  diagnostic only. Negative rho is never flipped to positive.

For each graph, define node-layer objects as (disease, exact approved
HGNC identifier), present only if incident on a retained edge within
that same disease. Include every component. No node replication, largest
component trimming, degree filter, DE filter, or new significance test.
Use deterministic lexical HGNC ordering in COPD then LUAD. Node indices
are zero-based and graph-specific; never reuse node indices across
variants. Store each undirected intralayer pair once, with discovery
signed rho, minimum external direction-adjusted rho, stability frequency
count, joint p, BY q and parent edge provenance. Positive raw rho is
available as within-layer weight. No normalization or optimization
objective is applied in this step. Each unique exact shared HGNC ID
gets one identity record linking its two existing node-layer copies.
No identity weight or strength is assigned yet; identity is a separate
relation, not an expression-derived or causal edge.

## Outputs
For each variant, three LOCAL_ONLY CSV tables hold nodes, intralayer
edges and exact identity links. Node tables include observed degree,
signed weighted strength, and identity participation. Intralayer edges
contain sufficient provenance to recover their discovery source.
Public graph_artifact_sha256.json pins all twelve graph tables for later
stages. Public graph_summary.csv gives both layer sizes, total
node-layer objects, union and shared HGNC counts, exclusive genes, edge
counts with both endpoints in the shared-gene universe, exact common
gene pairs, conditional edge Jaccard, and supra connectivity with and
without identity relations (unweighted connectivity diagnostic only).
The conditional Jaccard denominator is the union of retained edges
whose endpoints are in the graph's shared HGNC universe; this is not
a statistical test or evidence of equivalent biological mechanisms.
Public summary and config explicitly record that no community detection,
coupling optimization, validated miRNA or causal inference was performed.

## Follow-on
Only after review, freeze the positive-graph objective and baseline
comparison protocol, then fit independent layer partition baselines and
coupling controls and calibrate full-pipeline correspondence nulls.
No claim of adaptive-optimizer superiority, no tuning for significance,
and no claim of clinical prediction. No negative-only graph is passed
to a positive-modularity optimizer. The proposed primary two-layer
approach must be honestly described as such; any future exploratory
miRNA analysis is distinct from the confirmatory graph.
