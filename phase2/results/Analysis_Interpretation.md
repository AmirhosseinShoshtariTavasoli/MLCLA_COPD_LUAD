# Author review: frozen Phase 2 interpretation

## Recommended manuscript framing

Evidence-calibrated comparative transcriptomic network analysis of
COPD and LUAD. Treat the two-layer positive mRNA backbone and the
conditional correspondence-null analysis as the primary revised method.
Do not present the original three-layer formulation or adaptive learning
as validated superiority. A title/abstract that claims disease-specific
regulation or adaptive optimization superiority requires revision.

## Findings and boundaries (retain unfavorable results)

1. Historical three-layer result: archive replay and calibration found
   no calibrated modules in the empirical primary comparison (joint
   graph p=0.57). This motivated rebuilding the biological network,
   not claiming the original result was reproduced as significant.
2. Matched objective/policy comparison did not support adaptive
   superiority. Greedy joint optimization was retained for the
   primary positive mRNA backbone, with independent weighted Leiden
   and Louvain benchmarks. All six real matched-initializer adaptive
   objective differences versus greedy were negative. The synthetic
   calibration is informative about the null design, not proof of
   general algorithmic superiority.
3. Reconcile source labels and expression by actual specimen/donor
   codes; primary discovery disease samples are 17 COPD cases and
   117 historical TCGA primary tumors. No independent cross-study
   donor matching or same-aliquot claim. Use expression-eligible
   protein-coding genes (17,394 COPD, 14,445 LUAD); not a differential-
   expression-selected graph. GSE19804 was excluded because LUAD
   histology was not verified. The expanded TCGA matrix was not selected
   because file-to-matrix construction lineage was not verified.
4. COPD discovery association candidates had no clear edge-count
   excess in the coarse permutation pilot (positive mRNA p=1.0,
   negative crossmodal p=0.5). Require independent external
   disease-only edge support and retain negative pilot results.
   Primary positive association backbone: COPD 2,465 edges supported
   in both GSE76925 and GSE57148 and LUAD 9,502 edges supported in
   GSE32863 (BY primary; conditional on valid p-values). Negative
   mRNA edges are diagnostic only. External edge-selection cohorts
   are not held-out module-replication cohorts.
5. The archived miRTarBase release could not be verified and strict
   reporter-context evidence was sparse even after the PMID parser
   correction. Mature and precursor miRNA loci are not equivalent
   expression measures. No miRNA layer or primary regulatory claims.
6. Primary positive_60 network: 9,177 node-layer objects, 11,967
   intralayer edges, 1,596 identity links, 7,581 distinct HGNC genes;
   only 68 exact shared intralayer gene pairs (conditional Jaccard
   0.03827). The denser overlap of module membership is not
   identical edge conservation. The stricter positive_80 variant
   is a nested stability sensitivity, not a fully independent graph.
7. At lambda=0.10 the primary greedy fit has mean Q=0.950648 and
   alignment 0.754386 (1,204/1,596), compared with uncoupled independent
   weighted Leiden Q=0.964574 and matched alignment 0.232456.
   High Q values are partly conditioned by the sparse fragmented graph.
   Coupling promotes alignment; calibration rather than alignment alone
   is the inferential result. Degree-stratified correspondence-null
   refitting (499 random draws) gave graph p=0.002, 4/52 qualified modules
   with max-null adjusted p<=0.05; refined degree/component-size null
   gave graph p=0.002 and all four retained. Both tests are conditional
   on the frozen graph, not uncertainty over the full reconstruction.
8. Four disjoint strict cores (12:50, 28:66, 34:39, 64:39; total 194)
   retained. Exploratory Hallmark+Reactome annotation, 1,212 tests,
   18 BY-significant terms: 13 in Module 28 (EMT/ECM/collagen) and
   5 in Module 34 (adaptive immune signaling); zero in Modules 12
   and 64. No pathway activity, causal or novelty claim from enrichment.
9. Held-out expression validation uses GSE103174 (37 COPD cases)
   and GSE31210 (226 LUAD tumors). Cohorts nominated after enrichment
   but before their module coherence results. All 4 fixed cores passed
   conjunction Holm p=0.0004 against degree/component-size matched
   random gene sets, both before and after the secondary covariate
   adjustment (age, sex, smoking; LUAD plus stage). 9,999 random
   gene sets per comparison; p=0.0001 is the Monte Carlo floor.
10. All four cores also showed coexpression beyond matched nulls
    in the 16 non-COPD controls and 20 normal lung arrays. Module 28
    showed higher descriptive coherence in COPD; Module 34 in LUAD;
    Module 64 higher in both non-disease comparison groups. These
    data support preserved molecular organization, not disease-
    specific network rewiring; equal-n disease subsample quantiles
    are descriptive, not confidence intervals or group-difference
    tests. Normal lung tissue may be paired to tumors and not
    healthy independent people; cross-study donor overlap cannot
    be ruled out from study codes. Cell composition and unrecorded
    covariates remain possible explanations.

## Publication limits

No clinical prediction, therapeutic target, causal regulatory,
disease-specificity, individual patient linkage or algorithm
superiority claims. The work is a calibrated, cross-disease molecular
network investigation rather than a novel disease mechanism paper.
Any manuscript text must distinguish graph-null inference, enrichment,
independent-cohort edge selection and held-out module coherence.

Stage 08A exports gene-level derived network objects only, not subject
expression or metadata. The frozen audit is a manuscript preparation
tool, not a release authorization. Authors should review output,
dataset/reference licenses, identifiers and release documentation
before a public GitHub update. No earlier files are modified.
