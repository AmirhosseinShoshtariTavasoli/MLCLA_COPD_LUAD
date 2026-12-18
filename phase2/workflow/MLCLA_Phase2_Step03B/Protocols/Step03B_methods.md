# Step 03B — full-pipeline conditional identity-null calibration
17 December 2026

## Review and scope

The uploaded Step03A review bundle matched all nine internal file digests, including the complete assignments for 324 runs. All scientific tabular results matched the reference execution (wall-clock runtime excluded). This experiment uses 18 newly generated synthetic topologies with replicates 101–103. None reuses the topology seeds from the previous 18 graphs. Each graph contains 705 node-layer objects, unequal layer sizes, heterogeneous degrees, 64 triplicate identities and 48 pair-only identities. The group sizes, mixing values and degree propensities follow the recorded Step03A generator. The aligned, partial and negative designs have the same planted identity patterns as Step03A. Full design and seed rules are in Step03B_design.txt.

This is an additional synthetic development experiment. It does not establish a general false-positive rate or provide biological evidence. There are six independent graphs per overlap design, and the graph generator itself is shared with the development experiment.

## Objective and optimization

The Step03A exact-gain greedy node and merge control is used with the same initial identity-component rule, optimization seed 42, lambda 0.10 and maximum of 30 sweeps. This removes the adaptive probability mechanism from this calibration comparison so that the effect of representation and null correction can be evaluated independently. Every accepted change is checked against an independently recomputed objective at each sweep.

Two coupling definitions are compared.

| Arm | Objective alignment denominator |
|---|---:|
| all3_only | 192 pairs among 64 triplicate identities |
| all_explicit | 240 pairs among all explicit identities, including the 48 pair-only identities |

Both methods optimize mean intralayer modularity plus 0.10 times the fraction of the selected coupling pairs with the same community label. Their total coupling term is equally normalized. The raw objectives have different definitions across the arms; do not compare their objective values as though they optimize one shared function. Report triple-pair agreement and all-explicit agreement separately. Their eligibility rule remains identical and applies to the 64 triplicate identities only.

## Conditional correspondence null

All intralayer topology is held fixed. For each explicit identity component, record the set of represented layers as its coverage pattern. Within each coverage pattern and layer, use the empirical degree tertile values of participating nodes as bin boundaries. Tied degrees are assigned to the same bin. Anchor the lowest-index represented layer of each coverage pattern. Independently permute counterpart nodes among their non-anchor slots in each layer, coverage pattern and degree bin. This preserves the observed set of participating nodes, pattern-specific participation, the number of links, the per-slot degree-bin vector and the complete original intralayer topology. Within-bin exact degrees and cross-layer biological identity are allowed to change. Singleton strata can remain fixed. The same draw is used for both coupling arms. All 49 draws are generated independently with the seeded pseudo-random process. Repeated draws are allowed. The identity-slot and partition digests are retained.

The optimized partition is re-estimated on each null correspondence from the null identity-component initialization, using the exact same optimizer, seed, stopping rule and coupling definition as the corresponding observed fit. This accounts for the fact that selecting an optimized partition can itself induce alignment. No planted labels enter the optimization or permutation. This procedure tests the specified conditional randomization model. Actual biological data may violate exchangeability even after conditioning on coverage and coarse node degree. It does not quantify participant-level sampling uncertainty.

## Size-adjusted score and selection correction

For a candidate community with at least five strictly aligned triplicate identities, denote its three counts of triplicate copies by a, b and c, and its three-way intersection size by k. Let N=64. For ranking only, under simple uniform independent placement of identity labels, two layer sets have intersection X distributed Hypergeom(N,a,b); conditional on X=x, the third intersection is Hypergeom(N,x,c). Calculate

    score = -log10 [ sum_x P(X=x) P(Hypergeom(N,x,c) >= k) ]

The implementation uses combinatorial integer weights and divides by the product of the binomial denominators. This helps account for large groups being more likely to contain shared IDs even by chance. The simple uniform tail alone is not a valid adjusted p-value for optimized, degree-conditioned communities. It is a ranking statistic. Calibration uses the full pipeline instead.

For each null and observed fit, take the maximum score over eligible communities (zero when there is no eligible group). Compare every candidate observed score to the 49 null maximum scores to account for selection among communities. The graph-level comparison uses the observed maximum. The formula is

    p = (1 + number of null maxima >= observed value)/(49+1)

A tie tolerance of 1e-10 is used. Values at most 0.05 count as an exploratory calibrated detection. Minimum possible p is 0.02 and the next possible value is 0.04. A finding requires at most one null exceedance. Tests are per graph and per fixed arm; these results carry no additional adjustment across the two arms or multiple graphs. Selection of one arm using the development results would need independent validation. A calibrated module can be a poor match to planted truth, so we assess one-to-one Jaccard matching at 0.50 separately. A loss of true planted matches reflects the tradeoff between sensitivity and specificity.

## Results

The 1,800 optimizations comprise 36 observed fits and 1,764 null fits. Graph-level outcomes are:

| Arm | Aligned, raw | Aligned, calibrated | Partial, raw | Partial, calibrated | Negative, raw | Negative, calibrated |
|---|---:|---:|---:|---:|---:|---:|
| all3_only | 6/6 | 6/6 | 6/6 | 4/6 | 3/6 | 0/6 |
| all_explicit | 6/6 | 6/6 | 6/6 | 4/6 | 3/6 | 0/6 |

At the planted community level, both arms recovered and retained 24/24 fully aligned communities. For partially aligned networks, all3_only recovered 22/24 raw matches and retained 9/24 after calibration. All_explicit recovered 23/24 raw matches and retained 13/24 after calibration. Both arms removed all raw eligible groups from the six negative controls. This does not demonstrate a zero population false-positive rate. The higher-mixing partial design remained difficult: each arm retained only one of 12 planted communities and their detections arose in different graphs. The all-explicit variant had better calibrated partial recovery in the lower-mixing cases. The gains do not yet justify a general recommendation because the cohort of synthetic graphs is small and the comparison is developmental.

The negative graphs with higher mixing frequently showed eligibility under shuffled identities. Calibration addresses that signal rather than simply making the optimizer less effective. The 49-draw budget leaves coarse p-values, especially at the 0.05 threshold. Larger independent null experiments with more realistic topology, different identity patterns, more seeds and higher permutation counts are needed. Real data will require a representation-specific conditional null and external network validation. Do not equate null-adjusted graph detection with confirmed biological conservation.

## Files and verification

- graph_conditions.csv records generator seed, graph digest, realized mixing, degree CV and the sizes of shuffling strata. graph_truth.csv and graph_edges.csv retain every fresh topology. degree_strata.csv provides the identity-slot membership, node degree and degree bin. identity_slots.csv stores each observed or shuffled identity slot for all 900 maps.
- null_runs.csv contains every null score, number of changed identities, objective metrics, residual improvement counts and partition digest. observed_runs.csv gives graph-level p-values, raw/calibrated eligibility and truth-based recovery. observed_modules.csv gives the individual group counts, size-adjusted scores and adjusted p-values. observed_assignments.csv retains the full 36 fitted observed partitions. calibration_summary.csv reports pooled and mixing-specific outcomes for both arms.
- Three standard-library tests verify exact hypergeometric tails by exhaustive small-set enumeration, stratified permutation invariants and objective scoring under both arms. The optional independent verification reconstructs all maps, evaluates observed objective scores and module tails with SciPy, verifies all hashes, and fully reoptimizes the first and last null draw for each graph and arm (72 null fits).
- The output files and reference protocol are provided as a reproducible Phase 2 package. Neither Phase 1 nor earlier Phase 2 packages are modified.

## Next experiment

Carry this null procedure to the archived real COPD–LUAD graph with explicit identity eligibility in the optimizer and a larger Monte Carlo budget. Record output uncertainty across independent optimizer seeds without treating them as biological replication. Assess whether the corrected real groups survive the same selection-aware conditional identity test. A later robustness experiment should rebuild the biological network from the cohort samples, address different preprocessing and edge thresholds, and assess external network preservation. The methodological claim should remain conditional until the adaptive learning component demonstrates an incremental advantage on appropriate independent benchmarks.
