# Phase II extension — Step09A: conventional comparison and nested-core recurrence

## Scientific question and frozen scope

We ask whether the four earlier joint cores (M12, M28, M34, M64; 194 genes)
offer additional information over direct comparisons of independently detected
communities. We also ask how much of each core remains observable and recurs
when the stability threshold is strengthened from 12/20 to 16/20.

This is a **secondary** protocol specified after the Phase II results. It
preserves the original 194 genes, primary graph, primary optimizer, and all
previous positive and negative results. It is not prospective preregistration
of the original study. It does not promote or redefine a primary module.

## Inputs and provenance

Required local results: Step06A, Step06B, Step06C, Step06E, Step07A and Step07B,
including their LOCAL_ONLY inputs; Step07B original References. The bundled
review archives are verified against pins from the earlier workflow. Step06D
and Step07C public archives support historical replay; their private
directories are not required. Copied upstream helpers retain their original
byte digests. No internet downloads, new dependency installation or edits
to Phase I/II previous results are intended. Upstream checksum mismatch
is an error, not something to suppress.

## A. Independent-partition intersection control

Use the already verified seed-42 independent weighted Leiden and Louvain
partitions of the primary positive_60 graph (same edge weights, layer
membership and resolution). For each COPD community a and LUAD community b,
count exact shared gene identities in their intersection; include every
intersection of size >=5. This all-intersections control is not restricted
to Hungarian one-to-one pairing and uses no joint optimizer. For marginal
shared counts n_a and n_b, overlap k, and 1,596 identity slots, use the same
negative log10 hypergeometric upper-tail **ranking** statistic as Phase II.

Calibrate the maximum over eligible intersections against 499 random
identity maps in the existing joint-degree null and the existing refined
degree/component-size null. The independent layer partitions are invariant
to the correspondence, so they are not refitted for each draw; intersection
scores and their maximum are recalculated. Use the same deterministic maps
as Steps06D/E. Cross-check all archived independent Leiden null maxima and
the refined random partner arrays; verify observed scores. For each
method and null report the graph-level and max-null-adjusted module-level
plus-one p-values, and report modules passing both separately. The two
methods are separate comparator arms, not a pooled method-selection test.
No claim of algorithmic superiority is permitted from counts alone.

Compare each primary core to all eligible conventional intersections and
to subsets passing both nulls using maximum-sum one-to-one Jaccard matching,
also reporting the best unrestricted match as descriptive information.

## B. Nested threshold robustness

Use the existing positive_80 joint fits at lambda 0.10, matched Leiden
initialization, seeds 42, 11, and 0. Verify their prior fit statistics.
For each frozen core report strict intersection with the 873-gene nested
shared universe (coverage). Compare to all nested candidate cores of at
least five genes by one-to-one maximum-sum conditional Jaccard. Report
original size, observable count, intersection, candidate size, full and
conditional Jaccard, original and observable recovery fractions, and best
unrestricted conditional Jaccard. An absent/zero-overlap candidate is
unmatched. An unobservable core has undefined conditional metrics. No
new inference or independent replication is implied by nested threshold
recurrence. Do not select the best seed or reassign a primary core.

## C. Comparative held-out coherence

Freeze all qualifying conventional intersections and the four original
joint cores before evaluating this stage. Reuse GSE103174 and GSE31210
with their previously audited case/tumor membership, shared-gene
background, degree/component-size strata and coverage rules. These cohorts
were already used in Phase II; this comparison is secondary, not a new
independent validation. The retained disease sample and gene counts must
match prior checks. Evaluate every eligible conventional intersection
even if structurally nonsignificant; do not filter by held-out coherence.
Same mean signed Spearman statistic, 9,999 structurally matched random
sets per module/cohort, 80% coverage, >=25 cases, and conservative effective
p=1 if untestable/nonpositive/fully immobile. Use max of the two cohort p's
and one Holm correction across all conventional and joint candidates in
this comparison. Original Phase II conjunction tests remain unchanged.
Replay the original four raw coherence values and effective p-values with
their original seeds. Candidate null draws use a new deterministic seed
sequence. Distinguish structural calibration from coherence and compare
effect sizes, coverage, core memberships and counts. A larger module or a
greater number of modules alone does not demonstrate superior biology.

## D. Review and stop conditions

Report results regardless of whether simpler methods recover the four
cores, whether nested coverage is poor, or whether the comparison favors
joint optimization. The review ZIP holds only aggregate and network/module
comparison data. Gene memberships and null arrays remain LOCAL_ONLY.
Do not publish automatically. This stage does not test case/control
differences or cell-type specificity. Do not change the manuscript until
the full review output has been checked.

## Methodological reference (candidate for revised introduction)

Langfelder P, Luo R, Oldham MC, Horvath S. Is my network module preserved
and reproducible? PLoS Comput Biol. 2011;7:e1001057.
https://doi.org/10.1371/journal.pcbi.1001057

The independent partition intersection method used here is not WGCNA and
does not reproduce its module-preservation algorithm; this reference
contextualizes alternative preservation approaches.
