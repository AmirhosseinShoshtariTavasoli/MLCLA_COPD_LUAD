# Step05B — full-reselection stability and selection-aware null pilot

## Frozen inputs and definitions

The script pins the exact Step05A and Step04F review archive digests,
checks every reviewed report, checks the local manifests, independently
pins the 8 candidate graph and 7 processed matrix digests to the public
reports, and checks discovery alias pairing, canonical row order, edge
order, sign, rank masks and reviewed edge counts. The Step05A ranking
implementation is byte-identical to the reviewed original.

Rule definitions remain exactly those fixed before Step05A. Eight signed
graphs (four primary and four sign sensitivities), each with lenient,
primary and strict masks. No outcome-dependent threshold changes.
There are no newly estimated p-values for individual edges.

## A. Full subject-resampling diagnostic

For each disease, generate 20 independent pseudorandom subsets without
replacement, each ceiling(0.8*n) subjects (COPD 14/17, LUAD 94/117).
Use the same selected columns across the two paired assay matrices in
a disease. Features remain in the same canonical universe; subset-constant
rows receive zero rank vectors and cannot qualify for any threshold.
For every subset recompute Spearman rank correlations, positive and
negative reciprocal rankings, and all three frozen masks in the full
feature universe. Count the number of times each original candidate
edge is reselected under its corresponding rule. A count of 12/20
indicates 0.60 and 16/20 indicates 0.80. Report both thresholds descriptively
and preserve counts aligned to the original candidate edges. Unavailable
subset-variable features count as nonselections. Also report edge recovery
(intersection / observed edge count) and Jaccard (intersection / union)
against the observed same-rule graph. These are selection frequency
diagnostics (not the formal stability-selection error-control method,
nor independent replication and not proof of significance).

## B. Selection-aware graph-level null pilot

For each disease, 19 independently seeded random draws. For mRNA-mRNA,
independently permute the subject column order of each gene rank vector.
This preserves each marginal distribution (including ties), destroying
inter-gene alignment/dependence. It is an independence null, not a null
matched for confounding, cell composition or technical covariance.
For miRNA-mRNA, permute all miRNA columns together relative to unchanged
mRNA columns. This retains within-modality dependencies and destroys
paired cross-modal alignment. The joint permutation requires exchangeable
subjects under the null; confounding and design structure remain limitations.
Both nulls use the same sample count, universe, rank selector and
correlation thresholds as the observed graph. Recompute the entire graph
rather than testing only observed, post-selected edges.

The pilot graph statistic is sum of absolute Spearman correlations of the
selected edges for a given sign/rule, incorporating selected edge counts
and strengths. For each graph/rule compare the observed statistic to its
19 null statistics; record the empirical p=(1+#null >= observed)/(19+1).
This is a coarse exploratory graph-level measure with minimum possible
value 0.05; no multiple-testing-corrected significance claims. It does not
test particular edges or establish biological specificity. Report null
edge count and median correlation separately so high null counts due to
reciprocal ranking saturation are visible. A comparison can be weak or
negative; retain all results, do not tune the observed rules. Confirmatory
inference would require an appropriate null, more draws, and multiplicity
control on a prespecified set of tests.

Phipson B, Smyth GK. Permutation P-values should never be zero: calculating
exact P-values when permutations are randomly drawn. Stat Appl Genet Mol
Biol. 2010;9:Article39. DOI:10.2202/1544-6115.1585.

## C. Matched-sample-size diagnostic

Run five additional random subsets of the LUAD tumor group with n=17.
Reconstruct all LUAD signed graphs
(4 signed graphs, each 3 rules). Compare n=17 LUAD summary statistics to
full LUAD and observed COPD. This illustrates sample-size effects under
the existing LUAD feature universe; it is not a controlled biological
cross-disease comparison, does not remove other cohort differences, and
does not repeat feature-eligibility selection in the subsets.

## Output and checkpointing

83 disease-level draws: 40 subsamples, 38 nulls, 5 matched-size LUAD draws.
Each draw is stored atomically in LOCAL_ONLY/draws as compressed NPZ with
the configuration fingerprint and aggregate rows; resampling draws also
store packed Boolean intersection masks. Checkpoints are self-consistency
checked for identity, mask shape, and recovery count when resumed.
Use the same package, environment, arguments and exact source paths when
resuming from the printed run directory. The script refuses to resume a
completed run. The review ZIP contains aggregate tables, configuration,
summary and hashes; molecular-level results stay local.
The stability files preserve source indices, destination indices,
correlations, membership masks, the parent graph SHA-256, and three
reselection count arrays aligned to the original candidate graph. A
failure/low stability is a result, not an instruction to tune the selector.
No community detection and no final stable graph is selected at this step.
Subsequent decisions must review dispersion, null behavior, independent
mRNA replication, cross-modal evidence limitations and genuine membership.
