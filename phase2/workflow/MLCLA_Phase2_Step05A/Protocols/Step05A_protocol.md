# Step05A: freeze sparse, signed association candidate construction

## Input gate
The Step04F review archive and public reports are checked against the exact
reviewed bytes. All local artifacts are checked against their local manifest,
and all seven expression matrix digests are independently checked against
the reviewed public report. The four discovery matrices are loaded with
allow_pickle=False. Canonical row IDs, masks, sample counts and paired
within-disease alias order are checked. Local non-matrix digests are
consistency checks, not independent evidence of biological validity.

## Candidate generation (frozen before inspecting graph outcomes)
Use primary expression eligibility and disease-group samples only:
17 COPD cases; 117 primary LUAD tumor subjects. No control pooling, no
cross-disease expression correlations, no DE selection, no random seed
search. Gene-gene coexpression and miRNA-gene cross-modal association use
Spearman correlation (Pearson correlation of average ranks). Correlation is
rounded to 12 decimals for sorting; ties are broken by lexicographically
sorted canonical target ID. Remove self loops. Each sign is ranked
independently. The following reciprocal conditions are conjunctive:

| Type | Setting | Minimum absolute rho | Top-k source | Top-k target |
|---|---|---:|---:|---:|
| Gene-gene | lenient | 0.30 | 40 | 40 |
| Gene-gene | primary | 0.40 | 20 | 20 |
| Gene-gene | strict | 0.50 | 10 | 10 |
| miRNA-gene | lenient | 0.30 | 100 | 10 |
| miRNA-gene | primary | 0.40 | 50 | 5 |
| miRNA-gene | strict | 0.50 | 25 | 3 |

The cross-modal source is miRNA and target is mRNA. Reciprocal top-k is a
sparsification heuristic, not a significance threshold; source and target
caps differ because their candidate universes differ greatly in size.
Primary candidate graphs: positive gene-gene and negative miRNA-gene,
separately for COPD and LUAD. Positive cross-modal and negative gene-gene
graphs are separate sign sensitivity candidates, never mixed by absolute
weight into the primary graph. Negative cross-modal correlation is not
proof of regulation, direct targeting, directionality, or causality.
The thresholds are operational starting choices, not validated optima.
Do not tune them against downstream module results.

## Output semantics
Eight compressed NPZ files (two diseases x two relation types x two signs).
Each has complete eligible source and target ID arrays, integer endpoint
indices, signed correlations, reciprocal ranks, and nested Boolean masks.
Gene-gene edges are stored once with src_idx < dst_idx. Cross-modal edges
are stored once with miRNA as source (this ordering is not causal).
Eligible isolates in gene universes remain identifiable; incident nodes
are reported separately. For the later association layer, membership must
be based on supported incident edges, not merely eligibility. No cross-disease
or interlayer edges are constructed now.

Exact eligible shared HGNC IDs are local identity candidates. Eligible
mature-to-precursor locus correspondences are recorded separately, preserving
many-to-one links as locus relationships, not expression equivalence. Later
coupling must explicitly respect graph membership and relation semantics.

## Next gate
Review candidate densities and coverage. Subject-resampling stability,
null calibration and external-cohort validation are planned before
community analysis and interpretation. COPD n=17 and high dimensionality
make chance correlations likely. Step05A neither computes p-values nor
controls multiplicity; it must not be used to call significant interactions.
Normalization/probe-concordance sensitivities remain follow-up analyses.
The included tests are synthetic and verify software behavior, not the
actual biological results. Review ZIP contains aggregate summaries and hashes
only; molecular edge artifacts and subject-level source data remain local.
