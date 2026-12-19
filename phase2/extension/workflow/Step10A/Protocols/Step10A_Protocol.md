# MLCLA Phase II — Step 10A: independent sampling-unit audit
Frozen before inspecting any additional biological outcome. Step09A–D and their
illustrated manuscript remain intact. Step10A does not compute gene expression,
correlations, coherence, P values, enrichment, new modules, or new cohorts.
This is retrospective follow-up of already known Step09C findings, not a
preregistered study or independent biological confirmation.

## Objective and frozen inputs
Audit identity integrity for GSE47460 GPL14550 (144 COPD + 91 controls; candidate
specimens), GSE43458 GPL6244 (30 tumor–normal candidate pairs), and separately the
descriptive GSE47460 GPL6480 platform (75 COPD + 17 controls). No pooling.
Verify public Step09B Fix1, 09C and 09D archive SHA-256 and manifest contents.
Check 09C's pinned Step09B dependency, 194 frozen core sizes and cohort design.
Read only hash-pinned local metadata, candidate and selected lists, and pairs.
Do not open expression matrices or bootstrap draws. Compare exactly the selected
sets from the frozen review; do not promote other samples or change coverage.
The prior discovery, edge-selection and held-out cohorts stay unchanged.

## Independent COPD crosswalk lead (new)
Official GEO GSE47460 record:
https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE47460
The GEO record describes LTRC tissue labels, surgical comparators and technical
replicate batches, not explicit unique donor IDs for each analyzed specimen.

A public Bioconductor data package supplies independently documented mapping
fields for LGRC: tissueid (sample) and newid (subject). Its documentation explicitly
states that donors may contribute more than one type of tissue. This source is
a promising crosswalk, not proof it covers the complete GEO series:
- COPDSexualDimorphism.data, version 1.48.0, Bioconductor 3.23.
  DOI 10.18129/B9.bioc.COPDSexualDimorphism.data
  https://bioconductor.posit.co/packages/3.23/data/experiment/html/COPDSexualDimorphism.data.html
- Documentation: https://www.bioconductor.org/packages/devel/data/experiment/vignettes/COPDSexualDimorphism.data/inst/doc/lgrc_data.pdf
  Published package vignette documents 254 meta rows and 229 expr.meta rows,
  field tissueid/sample_name, newid, and diagmaj. Example tissue label is exact
  across GEO and metadata. The archive contents/coverage have NOT yet been
  downloaded, parsed or tested on the actual local data during kit construction.
- Fixed archive: https://bioconductor.org/packages/3.23/data/experiment/src/contrib/COPDSexualDimorphism.data_1.48.0.tar.gz
  Official mirror fallback: https://bioconductor.posit.co/packages/3.23/data/experiment/src/contrib/COPDSexualDimorphism.data_1.48.0.tar.gz

Acquire only the exact-version source archive, record SHA-256, bytes, source
and member hashes, verify DESCRIPTION identity/version, and extract only
lgrc.meta and lgrc.expr.meta R data objects without executing R code, retaining
them privately. pyreadr is only used for metadata parsing. All actual source
and private paths remain local. If download/parse fails, retain partial audit
rather than inventing donors or importing unverifiable alternative files.
Do not reidentify subjects; use only published pseudonymous IDs.

Join full tissue identifier including lobe exactly (e.g. LT######RU), never
six-digit prefix, row order, age/sex similarity, or expression profiles.
Reconcile duplicate source entries, explicit donor codes and exact documented
diagnosis (2-COPD/Emphysema and 3-Control). Report unmatched, missing donor,
unverified diagnosis, source disagreement, and diagnosis conflict separately.
Within each selected platform calculate matched cases/controls, number of
distinct mapped donors, repeated mapped donors, and cross-group donor reuse.
Report donor overlap between selected mapped sets across platforms; no pool.
Record whether the mapped subset contains at least 25 distinct donors per group;
this is a feasibility flag only, not a new inference cohort or coverage gate.

## LUAD pair source audit
GEO GSE43458 reports 30 normal tissues paired to 30 never-smoker tumors.
https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE43458
Example tumor description explicitly includes numbered never-smoker patient:
https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1062765
Example normal description confirms paired status but gives no patient number:
https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1062805
Original study: Kabbout et al. Clin Cancer Res 2013, PMID 23659968,
DOI 10.1158/1078-0432.CCR-13-0341.
These sources support study design but do not independently establish a full
pair-by-pair mapping. Audit all 30 frozen pair codes, selected memberships,
sample descriptions and number concordance. A matching title number and
description in the same submission are not independent validation.

If the original authors or an authoritative data record supply a lawful,
documented GSM-to-pseudonymous-donor crosswalk, the optional private CSV must
contain exactly gsm,donor_id (all identifiers in the study, no personal
identifiers) plus a separate private provenance note. Do NOT manufacture the
donor column from titles, order, CEL filenames, covariate similarity, inferred
identities or gene expression. Both sides of the pair must map to the same
nonempty donor; no donor can appear across separate pairs. Report conflicts
and unmapped pairs. Automated schema/consistency validation does NOT validate
the authenticity of a supplied source. Review provenance manually.

## Decision gates, no automatic reanalysis
- Source retrieval incomplete -> PARTIAL; request source/access and preserve
  conditional interpretation. A source may be inaccessible.
- Full primary COPD crosswalk, concordant diagnoses, distinct donors -> stronger
  within-cohort donor evidence, subject to author review. Technical replication,
  between-study independence, selection and confounding remain unresolved.
- Partial COPD mapping -> keep original estimate conditional. If sufficient
  donor-mapped subset exists, separately freeze donor-level analysis protocol
  and check fixed gene coverage before estimating any effects; do not choose
  subset or deduplication rule by previously observed significance.
- Confirmed repeat donors or diagnosis/pair conflicts -> stop; inspect source,
  freeze correction/donor-level resampling policy, rerun affected Step09C/D
  comparisons (maintain test families and report old/new transparently).
- Full documented independent LUAD map -> review authenticity and membership;
  if pairing differs, correct affected analysis, never silently change pairs.
- Title-only linkage remains provisional, even if all descriptions agree.
- No status grants permission to claim causality, disease specificity, equal
  cross-disease estimands, or algorithm superiority. Same cohort follow-up is
  not independent replication. No human clinical identifiers leave the computer.

## Deliverables
New timestamped Results/Step10A/<run>/, with summary.json, source_manifest.json,
frozen_config.json (used metadata/source and script hashes), local digest record,
output_sha256.json and Step10A_review_bundle.zip. LOCAL_ONLY contains source
metadata and row-level details; References contains the source archive.
Only the aggregate review ZIP and terminal summaries may be shared.
Do not send LOCAL_ONLY, References, subject identifiers or raw expression.

## Subsequent Step 10 sequence (planned, not executed)
10B: compare consensus WGCNA and module-preservation methods on locked discovery
data, matching evaluation conditions with prior baselines; no tuning on held-out
sets. Distinguish algorithm-specific and method-independent support.
10C: outcome-blind eligibility and provenance screening for genuinely unused
cohorts, independent samples, adequate coverage and fixed estimands; test all
four frozen cores per eligible disease cohort with defined multiplicity. Avoid
cohort selection based on significance. Distinguish disease effects from cross-
disease interactions. Results may replicate, be inconclusive, or contradict.
10D: lung-atlas cell-type marker characterization and, only if eligible data
exist, donor-level pseudobulk or justified composition-sensitivity analyses.
HLCA DOI: 10.1038/s41591-023-02327-2. Marker enrichment alone is not cell-intrinsic
co-expression replication.
10E: consolidate interpretation, numerical and release audit; then update
manuscript, figures, supplement and GitHub. All earlier evidence retained.
