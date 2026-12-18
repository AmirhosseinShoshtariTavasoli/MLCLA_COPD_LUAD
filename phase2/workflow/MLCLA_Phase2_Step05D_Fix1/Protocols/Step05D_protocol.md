# Step05D: evidence-stratified backbone and target annotation readiness

## Inputs and assurance

Use the exact reviewed Step04F, Step05A/B/C archives and public reports.
Recheck all local manifests, independently pin expression, candidate,
stability and replication NPZ files to reviewed SHA-256 values, reconstruct
the fixed discovery family, and recompute the joint p/BH/BY decision
from recorded per-cohort exceedance counts, flags and p-values.
Do not rerun or retune selection or permutation tests. Fix 1 resolves the
Step04A directory through Step04E's verified local source provenance,
rather than the Step04F overlap-loop field overwritten with LUAD_mRNA.
Earlier output files and all pinned review digests stay unchanged. Match the retained
BY decision counts to the reviewed Step05C report.

## Replication-supported mRNA backbone

Primary candidate backbone: positive primary-rule edges, >=12/20
selection frequency, Step05C joint support under BY q<=0.05 (both
COPD external cohorts; one LUAD external cohort). Expected positive
edge counts 2465 COPD and 9502 LUAD. Negative sign sensitivity: 777 COPD,
1062 LUAD. They are stored as negative signed associations, not merged
by absolute correlation. Nested >=16/20 variants are inherited (no new
FDR testing). Report connected components and degree summaries on
true incident genes, no isolate replication or largest-component
discarding. Preserve discovery signed rho and minimum external signed
directional rho; no choice of cross-layer normalization or interlayer
coupling yet. The identity-candidate table includes exact HGNC IDs
incident in both positive backbone layers, with layer-specific
memberships and stability tier. The mRNA backbone is supported by
external association tests, not proven direct regulation or causality.

## Provisional archive audit, not an external validation

Phase 1 Step04A source catalog contains one file with candidate ID
C320ef936438c9eaa, filename miRTarBase_MTI.csv, size 393095667 bytes.
Use the exact reviewed Step04A archive/catalog, resolve the candidate
via the local private index under the original Phase 1 root, and check
the inventoried size. Verify a new SHA256 before and after scanning.
No modification, copy, redistribution or claim that this is a specific
official miRTarBase release. The prior inventory did not hash this file
or establish download release provenance. A matching filename and size
cannot fill that gap. Official release-specific downloads exist
(https://awi.cuhk.edu.cn/miRTarBase/downloads/); an official version
must be established before relying on archive hits in the final study.

Read UTF-8 CSV using a unique recognized schema for MTI ID, mature
miRNA identifier/name, both species fields, target symbol, target Entrez
ID, experiments, support type, and PMID references. Missing/unrecognized
schema, source disappearance/size change or parse failure is a review
status, not evidence that no interactions exist. Count malformed rows
and retain source/schema metadata for review. Human-human records only.
Reference files are exact prior Step04E HGNC complete set and miRBase
v21/v22 human genome annotation releases, checked against the pinned
reference manifest. Use the same Step04E parsers. Require a unique
Entrez-to-approved-protein-coding-HGNC mapping with a consistent unique
approved/previous/alias symbol; conflicts/missing fields excluded.
Require mature accession present with unambiguous v22 name; a known
source name must map to exactly one accession across the two references
or directly specify a valid mature accession. LUAD matching uses only a
stable singleton parent locus in both releases with no unresolved parent.
Never assume hairpin-annotated counts measure a mature miRNA arm.

The family audited is all primary-rule crossmodal edges (both signs)
reselected in >=12/20 subsamples; >=16/20 is nested. COPD requires
mature accession plus target HGNC. LUAD requires mature-accession target
whose stable unique precursor locus equals the LUAD feature, plus target
HGNC. Deduplicate identical matched record summaries, preserve the
source name, MTI IDs, experiments, support type and PMID fields locally.

Provisional tiers: any compatible archived human-human matching record;
strict contextual tier requires explicit normalized reporter/luciferase
assay token, exact Functional MTI support and at least one well-formed
PMID. Other experiments/labels retained and summarized, not promoted
to strict tier by assumption. Human species, identifiers, exposure
context and source release cannot be inferred merely from a PMID.
Positive correlation is retained as a separate sign sensitivity and
not interpreted as activation; negative correlation is not proof of
repression. The strict archived tier is not an independently replicated
paired-assay interaction. No causal inference or significance test for
target overlap is performed. No regulatory primary edge is accepted
from this audit alone.

## Readiness summaries

For each disease and sign, report stable and nested-stable candidate
edges, genes incident in the positive backbone, matched archived evidence
and strict evidence counts, plus intersection with the backbone.
Check the previously eligible mature-to-precursor locus correspondence
table and report pairs actually incident on both disease candidate sets,
at stable-negative, provisional strict-evidence, and strict+backbone-gene
tiers. These are locus correspondences, not mature-to-precursor identity.
No multilayer graph coupling or community detection in this step.

Reference: miRTarBase 2025: updates to the collection of experimentally
validated microRNA-target interactions. Nucleic Acids Res. 2025.
DOI:10.1093/nar/gkae1072. Citation describes the resource; not evidence
that the archived file is that release. Confirm the snapshot independently.

Only aggregate reports and hashes in review ZIP. Individual candidate
edges, local paths and matched records stay LOCAL_ONLY. No Phase 1
modification. Synthetic tests verify schema, tied locus mapping,
recomputed evidence, graph topology, filtering and missing-source
behavior; they cannot establish actual external database provenance.
