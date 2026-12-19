# Step09B: disease-control source and coverage audit

## Objective
Determine if the four previously frozen cores (M12=50, M28=66, M34=39,
M64=39; 194 unique HGNC identities) can be tested for disease-related
coherence differences in additional lung cohorts. The frozen background
is 1,596 mapped shared identities. No new modules will be fitted.

## Candidate sources selected before inspecting expression effects
- GSE47460, GPL14550 and GPL6480 separately: LTRC whole-lung material.
  Official record describes 582 subjects, 220 COPD, 108 controls,
  254 ILD and use of randomly selected technical replicates across batches.
  https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE47460
  GEO title codes are tissue labels, not a validated donor crosswalk.
  Example explicit metadata: disease state "Chronic Obstructive Lung
  Disease", "Control", and tissue source "Flash frozen whole lung".
  https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1149991
  https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1150017
  GPL14550 is the prespecified primary candidate because reported sample
  counts are larger in both disease and non-disease groups. GPL6480
  remains a separate candidate for descriptive sensitivity if eligible.
  Never pool platforms. Exclude ILD from disease-control contrasts.
- GSE10072, GPL96: smoking-characterized lung adenocarcinoma and
  non-involved tissue (EAGLE). Study-level histology and sample/pair
  identity must be reconciled with GEO/source metadata before analysis.
  https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE10072
  Candidate pairs require exact matching GT title code, concordant tissue
  label, exactly one case plus one comparator per code, and no
  disagreement in available donor age, sex, smoking or explicit donor ID.
  A title-derived pair is not an independently validated subject crosswalk.
  Non-involved tissue is not equivalent to healthy unrelated lung.

## Locked audit
1. Verify reviewed Step09A, Step07A and HGNC; verify prior metadata
   consistent with review/local manifests. Step04C local manifest is
   not independently anchored; Step07B local metadata hashes are pinned.
2. Download original series matrices and platform annotations via
   HTTPS; record exact byte hashes, source, provenance and timestamps.
   Use platform-only SOFT if GEO annotation is unavailable (not the
   family SOFT). Reuse verified cached downloads; manual files require
   author verification. Parse and validate series, platform, organism,
   dimensions, sample order and table boundaries.
3. Map probes only via a unique explicit Entrez identifier and unchanged
   approved HGNC mapping; reject conflicting approved symbols. Collapse
   complete finite probes by within-array median; no imputation.
4. Reconcile exact metadata disease-state/tissue/title evidence. No
   group labels inferred from expression. Repeated COPD code groups
   and unclear/conflicting labels are flagged and not treated as
   separate independent observations. A patient crosswalk or confirmed
   source design must support inferential units at the later review.
5. Tabulate covariate availability and broad sex/smoking categories,
   exact GSM overlap against earlier local GEO cohorts, and LTRC
   tissue-code overlap between platforms. Exact accession nonoverlap
   is not proof of no donor/site overlap. No primary cohort selected
   automatically; prior TCGA tissue overlap cannot be determined by GSM.
6. Determine common measurable genes using nonconstant expression in
   both potential groups after metadata filtering. Gate: each group
   has at least 25 candidate observations (pairs for LUAD), each core
   retains >=80% of original genes, expected platform-specific array
   count matches, no exact prior GSM overlap and official source
   acquisition. This gate alone does not establish donor independence,
   comparability, confounder overlap, histology or statistical power.
7. Save public aggregate reports and hashes; keep raw expression,
   participant codes, exact clinical metadata, source files and paired
   membership in LOCAL_ONLY and References. No effect size, group
   correlation, significance test, pathway search or coefficient fitted.

## Decision and next step
Review source completeness and labels; if blocked, repair provenance
or select a scientifically justified replacement before testing. Freeze
the final audit evidence, analysis sets, group-specific coverage,
statistical method, covariate handling, multiplicity, and resample
count before Step09C. The disease-control contrast is exploratory
follow-up motivated by prior observations, not an entirely independent
hypothesis-generation/confirmation pipeline. New cohorts may replicate,
contradict or be inconclusive. The comparison must preserve all four
module results and both disease contexts; do not claim causation,
COPD-to-LUAD progression, or algorithm superiority.
