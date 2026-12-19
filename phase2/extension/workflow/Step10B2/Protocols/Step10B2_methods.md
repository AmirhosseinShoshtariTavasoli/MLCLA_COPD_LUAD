# Step 10B2: comparative external coherence and descriptive preservation

## Prespecified objective and scope

Evaluate every frozen non-grey WGCNA consensus module and the four MLCLA cores on the same external disease-only expression arrays used in Step07C. Assess within-module coherence against the original matched background, and reference-to-external edge-pattern concordance. Compare each MLCLA core with its prespecified nearest WGCNA match from B1 (by Jaccard, fixed by B1 before running B2). No refitting, reassigning, promoting or selecting modules according to external results. No new independent participant cohort is claimed: Step07C already analyzed MLCLA cores on these arrays, and cross-study donor independence is unverified.

## Frozen inputs and provenance

- Step04F original disease-group discovery expression: COPD 17 cases, LUAD 117 tumors. Reconstruct per-gene average-rank inputs in exact 1,596-gene order and compare to hashed Step10B1 inputs.
- Step07A background: 1,596 exact HGNC genes and 77 joint degree/component-size strata; four cores totaling 194 genes. Replay the pinned background and memberships.
- Step10B1 actual R WGCNA 1.74 memberships: 20 non-grey modules at signed power 12 (primary) and 17 at power 6 (sensitivity). Verify all original public and private artifact hashes, source hashes and aggregate overlaps using reconstructed sets. Grey is unassigned and excluded. Test all non-grey modules, regardless of prior overlap. Confirm all eight best matches.
- Step07B external expression and metadata: GSE103174 (37 COPD disease arrays), GSE31210 (226 LUAD disease arrays). Use the exact reviewed downloaded GEO references and metadata rules, replay Step07C sample and gene eligibility (1,427 and 1,552 eligible genes). Do not use controls or normal tissues.
- Step07C: original matched-null coherence outcomes and 9,999 draws per core/cohort. Recompute the observed core score and positive pair fraction and check original null statistics, p-values and draw counts. Original Step07C four-core inference is not replaced.

## Primary common measure

For each set, use the exact intersection with the measured and variable disease-only expression universe. Require at least 80% of original members and at least two covered genes; otherwise retain the test slot with effective p=1. No imputation, data-dependent deletion of additional genes or restriction to overlapping subset between comparator methods. Compute mean signed Spearman across unique covered-gene pairs, using average ranks. Reuse the pinned original MLCLA null draws and verified statistics. For WGCNA, run the exact same Step07C null algorithm: 9,999 random sets with uniform sampling without replacement from each frozen graph-degree/component stratum and the same number of slots. The original module is eligible for sampling; retain immobile slots. Set effective p=1 for nonpositive observed coherence, immobile nulls or failed coverage. Use the same one-sided empirical p=(1+number of null scores at least observed minus 1e-12)/(10,000). Report median, 95th percentile, excess over median, overlap diagnostics, covered genes, positive pair fraction and effect sizes.

Primary family: 4 MLCLA cores + all 20 WGCNA power12 modules, 24 conjunction hypotheses. Sensitivity family: 4 MLCLA cores + all 17 WGCNA power6 modules, 21 conjunction hypotheses. For each module, conjunction p=max(COPD effective p, LUAD effective p), requiring support in both; Holm correction within each fixed family, alpha=.05. Core results reused across families, not independent evidence. These families are exploratory because the cohorts and universe have been reviewed previously; do not compare the proportions of significant modules as a superiority test. Null strata are not genome-wide and are conditional on the MLCLA graph.

Seeds for WGCNA matched sets are 2026121913 + 100000 * cohort index + 1000 * power + numeric module label. Reused core null results retain original seeds. All null draws and bootstrap differences stored locally, not in public review.

## Module edge-pattern preservation (descriptive)

For each eligible set, use the same covered genes in disease-specific discovery and external networks, in order. Extract the unique edge vectors of the two signed Spearman correlation matrices. Report reference and external mean signed rho, external-minus-reference difference, Pearson correlation of aligned edge weights, and sign agreement (abs(rho) <= 1e-12 counts as zero). Edge-concordance is missing when either vector is effectively constant. Edges share genes and are not independent; report no edge-level p-values. This is a descriptive common density and topology diagnostic, not WGCNA's formal modulePreservation Zsummary, medianRank, or a matched modularity comparison. Conceptual reference: Langfelder P, Luo R, Oldham MC, Horvath S. Is my network module preserved and reproducible? PLoS Comput Biol. 2011;7:e1001057. doi:10.1371/journal.pcbi.1001057.

## Paired matched-module contrasts

For all 8 fixed B1 matches and each external disease-cohort, report MLCLA-minus-WGCNA raw mean rho, excess-over-null median difference, and edge concordances. Only compare tested sets. Use 1,999 array bootstrap draws with the same resampled columns for every module, recomputing average ranks with ties; same genes within each set, no sample-dependent gene deletion. When any selected gene becomes constant during a resample, that module's draw and any paired comparison involving it become invalid. At least 95% valid paired draws required to report pointwise 2.5/97.5 percentile interval for difference. These intervals are descriptive, not corrected pairwise hypothesis tests or clinical inference. Different module sizes, overlap, coverage, non-independence across studies, small COPD discovery n=17, and known external MLCLA findings limit interpretation. No extra comparison is promoted if a frozen match fails coverage.

## Outputs and interpretation

Aggregate public outputs: cohort QC, 82 module-by-cohort rows, 45 fixed-family conjunction rows (24 primary and 21 sensitivity), 16 fixed-match contrast rows, configuration and source hashes, summary, artifact hashes. Keep module-membership/ranks, source data, and new null and bootstrap arrays private. No algorithm superiority, novel mechanistic pathway, diagnosis, causal inference or patient-benefit claim is established by these comparisons. Report negative or mixed results as well as positive.

## Local validation

Python unit tests cover pinned archive and source hashes, membership report equality, aligned edge concordance, prior null replay, coverage failures, comparator null generation, both conjunction families, paired bootstrap determinism, constant-gene gates, and identical-panel zero contrast. Original patient/sample-level data were not available in the packaging environment. Actual full execution must be verified by author on the original reviewed local runs.
