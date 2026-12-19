# Step10A.1 — Donor-mapped COPD sensitivity analysis (frozen analysis plan)

## Review of Step10A (19 December 2026)
The uploaded review bundle SHA-256 is
78d779c2f6fc76ff7ab3f076e2748526213e7a97510dd95967bd373e16c0f27b.
Four report digests match its output manifest. The original Step10A script
hash is 4bec13048f0fc14a9e89a8018013dbe5a3474ada3d00d5760540e5b134e43202.
The reviewed source is the officially downloaded public Bioconductor 3.23
COPDSexualDimorphism.data 1.48.0 archive, DOI
10.18129/B9.bioc.COPDSexualDimorphism.data, with recorded byte count 35,966,786
and SHA-256 528b786d3a8324a3e4911caed92a61d63fd9167433d8275fd5de181f43d9a212.
Source metadata objects had expected 254 (meta) and 229 (expr.meta) rows.
The raw crosswalk and expression matrices remain on the generating computer.

Primary GPL14550: 111/144 candidate COPD specimens (77.08%) and 56/91
candidate surgical comparators (61.54%) map to distinct pseudonymous
subjects. The 167 mapped candidate specimens (71.06%) have no repeated
mapped donor, cross-group donor reuse or source diagnosis conflict.
The remaining 68 specimens are unmatched tissue keys, not confirmed unique
donors. Crosswalk coverage is unequal/nonrandom and does not establish
representativeness. It also does not verify treatment of technical
replicate arrays or cross-study donor independence.

Secondary GPL6480: 53/75 COPD and 9/17 comparator specimens mapped;
below the original minimum of 25 donors per group. No overlap detected
among mapped selected donors across platforms, but unmatched specimens
and cross-study overlap are unresolved. Do not pool platforms or infer
independence from the mapped subset.

GSE43458: all 30 candidate pairs rely on title pairing and have no independent
crosswalk. The public review classified every case and normal description
as missing/unrecognized, so zero reported conflicts does NOT demonstrate
description concordance. Inspection of the unchanged Step07B metadata_table
helper shows that non-characteristic metadata fields retain "!Sample_".
Step10A mistakenly recognized only "sample_description"; the corrective
amendment maps exactly "!Sample_description" to "sample_description" and
reruns the original title/description rule. Preserve the old reports
and original script. No new data, no changed pair membership. If actual
number conflicts emerge, stop for review before any new effects. Neither
matching title nor concordant descriptions independently verify donors.

## Primary sensitivity target and pre-analysis decisions
This is a retrospective, same-cohort sensitivity analysis addressing
sampling-unit uncertainty after observing Step09C results. It is not
independent replication or preregistered primary inference. It adds
a separate result family; original eight-test primary family, module
selection, disease controls, and Step09C/D outputs remain untouched.

1. Recheck exact Step10A bundle, all 4 report hashes and 6 local artifact
   hashes; reparse pinned source archive and confirm both metadata member
   hashes and identity rows. Reproduce the original crosswalk without
   changing key rules, cohort membership, or diagnostic labels.
2. Hash-verify original Step07A, 09B Fix1, 09C reviewed reports and private
   inputs. Verify original Step09C outputs and local aggregate bootstrap
   summaries. Verify exact COPD full-sample effect estimates and all
   original tested gene identities before restricting the data.
3. Restrict GPL14550 solely to the pinned source-mapped, label-concordant
   111 case + 56 comparator specimens. Require 167 distinct mapped donor
   identifiers across both groups. Do not use expression, outcomes, degree,
   pathway enrichment, prior significance, or clinical values for selection.
4. Preserve all 4 frozen cores and the precise tested cohort-specific genes:
   M12 41/50, M28 56/66, M34 32/39, M64 36/39. No refitting, imputation,
   re-filtering, or alternative gene selection. If a fixed gene becomes
   constant in either subset group, the corresponding fixed-panel
   contrast is unestimable, not repaired by removing genes; keep it in
   the multiplicity family with p=1 for adjustment.
5. For each of the 4 modules, calculate mean signed pairwise Spearman
   correlation difference (COPD minus comparator) using the exact Step09C
   estimator and nonparametric independent-group donor-unit bootstrap.
   This is independent sampling within mapped groups conditional on the
   public subject mapping, not a guarantee of absolute cross-study independence.
   Use 9,999 shared draws across modules, seed 2026121910, 99% minimum valid
   bootstrap draws, 95% basic pointwise intervals (percentile diagnostic),
   approximate centered two-sided bootstrap p-values. Holm across all 4
   exploratory tests, alpha 0.05. This family does NOT replace the 8
   original primary tests; threshold crossing is descriptive robustness
   evidence only. Report effect size, CI, corrected p, direction, and
   difference from original point estimate. Do not formally test full vs
   subset difference: the samples overlap.
6. Selection diagnostic: report aggregate case/control mapped vs unmapped
   age availability, mean and SD, sex and ever-smoking counts, using
   unchanged Step09C strict parser. No missingness significance tests,
   no inferred missing covariates, and no propensity-based tuning/exclusions.
7. For mapped-cohort covariate sensitivity, use the same Step09C complete
   covariate and age-overlap gate, minimum 25 each and minimum 5 per binary
   category; if gate fails report not eligible. On the exact same restricted
   complete-covariate sample and fixed gene panels, estimate unadjusted and
   rank-residualized coherence with age, sex, ever-smoking separately in
   each group; 4,999 draws (seed 2026121911). All four modules, descriptive
   intervals only, no extra p-values. Do not claim residualization resolves
   batch, technical artifacts, selection or cellular composition.
8. Compare all results regardless of whether M12 passes the exploratory
   threshold. Similar magnitude/direction improves robustness of the
   conditional inference; non-significance may reflect sample reduction or
   altered population and cannot prove an effect is absent. Discordant
   results must remain visible. No disease-specific cross-disease interaction
   claim, no causal or clinical claim, no upgrade to independent replication.

## Output and provenance
New Results/Step10A1/<timestamp> only. Public output includes review summary,
LUAD metadata-field amendment, selection covariate aggregate counts, fixed
gene panel coverage, all four effect rows, covariate gate and sensitivity
rows if eligible, frozen configuration and SHA-256 manifests. No private
sample keys, donor IDs, raw expression or raw clinical rows are exported.
Private re-extracted source metadata and bootstrap arrays remain LOCAL_ONLY.
No source download is required; original files must be present. Record local
environment and source/archive hashes.

All 12 new synthetic tests, 9 copied original Step09C tests and 8 copied
Step09D tests passed during package construction, including simulated
end-to-end review-bundle checks. The actual source, sample matrices and
bootstrap results are not present in the assistant workspace. The user's
local execution is still required.

After reviewing: Step10B WGCNA/module-preservation comparison, followed by
independent cohort screening and biological interpretation. Do not update
GitHub or manuscript until requested after review.
