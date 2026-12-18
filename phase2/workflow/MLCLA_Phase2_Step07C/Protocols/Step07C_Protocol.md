# Step 07C — Frozen strict-core held-out co-expression test

This is the numerical validation specified in Step07B, not further module
optimization. No Phase 1 or previous Phase 2 files are modified. Both
held-out study accessions were nominated after enrichment but before
inspection of their module-level correlation results.

## Input and eligibility gates

Verify the exact reviewed Step07A and Step07B ZIPs, their reports,
pinned local files, and the original four GEO download digests.
Use the same 1,596-gene shared incident background and the four disjoint
strict cores 12 (50), 28 (66), 34 (39), 64 (39), with unchanged joint
degree/component-size stratum labels. No gene membership can be changed.

GSE103174: 37 COPD cases, 16 controls from 53 analyzed arrays. Use
explicit COPD=yes and require consistency with CS/FS versus NS/S groups,
unique REPOC codes among disease samples and fresh lung tissue.
GSE31210: 226 primary stage I–II lung adenocarcinomas, 20 normals; tissue,
source, stage and stage-group metadata must agree for cases, with unique
KH study codes among primary tumors. No normal tissue included.
The two studies describe separate cohorts with study-specific codes;
these checks do not prove global donor identity or donor-level
nonoverlap with earlier studies. No cross-disease patient matching.

Use only disease subjects (at least 25). Starting from the pinned
finite median-collapsed expression, exclude genes that are constant
within the selected disease subjects. Require coverage >=80% of the
original frozen module in each study. No imputation, single-gene
screening for high correlations, or replacement of failed cohorts.
If metadata or coverage gates fail, record untestable status and p=1
for the affected comparison; integrity errors must abort.

## Test

For each cohort and each core, average signed pairwise Spearman
correlations among all distinct covered gene pairs (average ranks for
ties). This is not a test of selected edges or differential expression.
The correlation is calculated only in disease subjects.
Sample 9,999 random sets of the same size, with the same core gene count
in each frozen stratum, from all measurable nonconstant shared
background genes, including the observed core. Sampling is uniform
without replacement within strata, independently per draw. Use
PCG64 with seed 20261218 + 1000*cohort index + module ID, in sorted
stratum and gene order. Compute an upper-tail plus-one empirical p
with a 1e-12 comparison tolerance. Report null mobility, overlap,
observed mean, positive pair fraction (rho>1e-12), null median and 95th
percentile, and difference from null median. Nonpositive observed
co-expression or fully immobile null gives effective p=1.
Use max(effective COPD p, effective LUAD p) as the conjunction p,
and Holm-adjust across all four original cores at alpha 0.05.
Retain all outcomes, even if none pass.

The conclusion is held-out bulk-tissue co-expression support under
this matched background null, not proof of causal regulation,
disease-specificity, pathway activation, clinical value or independent
patient provenance. Smoking, tissue composition, sex, study design
and other covariates may contribute to co-expression. No covariate
adjustment here; this is the frozen primary analysis. The cohort choice
was made after enrichment, a limitation that must remain explicit.

Aggregate only in the review ZIP. Individual expression, sample labels
and membership remain local. The full null score table is aggregated
per gene set, with no sample values or identities.
