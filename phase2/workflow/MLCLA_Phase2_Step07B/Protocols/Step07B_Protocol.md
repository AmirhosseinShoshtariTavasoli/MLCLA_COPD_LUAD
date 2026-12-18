# Held-out GEO cohort audit and freeze of prospective validation rule

## Cohort nomination

Cohorts not used for Phase 2 edge discovery, external edge selection or
functional annotation are nominated for validation before inspecting their
expression association with the four fixed modules.

- COPD: GSE103174, GPL13667. GEO reports 53 analyzed lung-tissue arrays,
  from a Spanish REPOC mild/moderate COPD study; whole study recruitment
  numbers (44 cases and 21 controls) do not equal analyzed array numbers.
  Do not assume case counts before exact metadata review.
  https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE103174
- LUAD: GSE31210, GPL570. GEO describes 226 stage I–II primary lung
  adenocarcinomas from National Cancer Center Japan and 246 arrays in
  the GEO record. Verify tumor/normal labels and one sample per donor.
  https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE31210

These are distinct study accessions and geographically different from
known source studies, but donor-level nonoverlap is not proven. Review
primary-study provenance and sample-level metadata before validation.
The COPD study has previously reported matrix/immune associations; it is
not an unbiased literature discovery of those themes. Cohort choice is
post-enrichment and must be disclosed. The planned numerical validation
tests all four frozen modules rather than selecting the enriched two.
If a cohort fails coverage, group or donor checks, retain that outcome;
do not replace cohorts in response to unfavorable validation results.

## Audit

Verify pinned Step07A review and 3 local files; the core and shared
background definitions are unchanged. Acquire exact GEO matrices and
platform annotations, freeze file hashes and acquisition mode. Use only a
single valid, unambiguous platform Entrez ID mapped to approved HGNC in
the original fixed HGNC snapshot, rejecting conflicting approved symbols.
No alias-forcing or best-correlation probe selection. On the submitted
processed matrix retain complete finite values, median collapse across
eligible probes and exclude constant canonical genes across all arrays.
No differential expression, class labels, correlations or validation
statistics computed yet. Preserve full local metadata, report only
aggregate categorical fields and gene-coverage counts in review archive.

## Freeze proposed validation criteria (implemented only after audit)

- Disease subjects only, one sample per verified donor, without pooling
  controls or normal adjacent tissue. At least 25 disease subjects.
- Require at least 80% of each frozen core to be measurable and
  nonconstant within disease subjects; no imputation or module redefinition.
- Mean signed pairwise Spearman correlation among all unique pairs of
  covered strict-core genes, evaluated on the fixed set in each held-out
  cohort; do not select edges based on held-out correlation.
- Match random comparison core sets by the same joint degree and
  component-size strata, within the shared background that passes each
  held-out cohort's independent coverage requirements. Preserve module
  stratum counts in each comparison; report null mobility.
- 9,999 random sets per module per cohort; use upper-tail plus-one p.
  Test conjunction of positive within-module coexpression in both
  cohorts using max(p_COPD,p_LUAD), corrected by Holm across the four
  original modules. If a module/cohort cannot be tested, set its
  conjunction p to 1 for the fixed four-module family, report why.
  No outcomes will be examined before this rule is finalized in Step07C.
- This is held-out bulk-tissue coexpression support, not causal evidence,
  differential expression, clinical prediction, or proof of patient
  overlap absence. Cell composition and covariates may explain signal.

The review ZIP is aggregate-only. LOCAL_ONLY and References must remain
available for the next stage.
