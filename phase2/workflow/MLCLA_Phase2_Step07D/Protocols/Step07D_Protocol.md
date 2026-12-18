# Step07D — Secondary held-out sensitivity, after Step07C

This analysis is planned after the successful primary held-out results
but before viewing sensitivity statistics. It is not a replacement for
Step07C or an independently preregistered primary analysis. Four original
cores (12, 28, 34, 64) and the frozen background/77 strata are unchanged.
Both previous cohort selections and observed scores must replay.
Verify all Step07A/B/C artifacts and the original four GEO files.

## A. Clinical covariate sensitivity (disease subjects only)

For each cohort, average ranks transform each eligible gene across its
disease subjects. Remove the column space of a design with intercept,
sex/gender and the recorded smoking category; in LUAD include pathological
stage (IA/IB/II). Include age, ranked, only when exactly one recognized
age metadata key is present and all cases have a valid variable adult
age in years (18–110). No age inference, imputation or exclusion of
patients based on age. Recognized labels are age, age (years), age
(year), age at diagnosis, age at surgery, age at sampling. Report whether
age was used. Missing/ambiguous mandatory fields make the cohort's
adjusted tests untestable, not eligible for changing case selection.
If a categorical field is constant, report observed counts but do
not add a redundant predictor. Resolve other exact collinearity by
SVD projection onto the design column space. Require >=20 residual
degrees of freedom. Remove genes with numerically zero residual
variation, using a fixed relative tolerance 1e-10. No effect-based
gene selection or module alteration.

Mean signed Pearson correlation among residual rank vectors corresponds
to a partial rank-correlation summary. Compute the same 9,999
matched-stratum random sets from the measurable residual-eligible
background. Use plus-one upper-tail p, max conjunction across cohorts,
Holm across the four cores, and the same 80% module coverage and
nonpositive/immobile test rules as Step07C. Seed = 20261318 + 1000*cohort
index + community. This secondary sensitivity is not a causal
adjustment; other factors (cell composition, medication, batch, age if
unavailable, smoking details and unrecorded factors) remain possible.

## B. Descriptive non-disease tissue comparison

GSE103174: 16 non-COPD controls; GSE31210: 20 normal lung arrays
(not necessarily healthy independent participants, may be paired to
tumors). Use only genes nonconstant in BOTH disease and non-disease
groups. Keep identical core subsets across groups, require >=80%
coverage. Compute unadjusted mean signed Spearman in each group.
Compare the non-disease group to 9,999 matching gene sets with
the same frozen stratum counts in the shared eligible intersection.
Seed = 20262318 + 1000*cohort index + community. Report separate
descriptive conjunction and Holm across four modules, not a difference
test against cases. A significant non-disease coherence result is
evidence of general preserved organization, not an adverse result to hide.

Sample disease subjects without replacement at the non-disease group
size, 999 draws, same draw indices across all cores within each cohort,
seed = 20263318 + cohort index. Preserve exact covered-core genes.
If any is constant in a draw, mark undefined (do not replace/resample
or drop genes); report the count. Report descriptive median and
2.5/97.5 percentiles only when >=900 draws are valid. These are conditional
subsample quantiles, not confidence intervals and not formal disease-vs-
control significance. No patient labels permuted, because groups can
differ in confounding and tumor-normal pairing. Do not merge this
secondary family with the primary Step07C family or claim specificity.

All outputs including negatives retained. Only aggregate outputs
are included in the review bundle. No new downloads required.
