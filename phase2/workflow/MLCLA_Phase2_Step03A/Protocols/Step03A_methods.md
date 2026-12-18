# Step 03A — adaptive learning ablation

The Step 02 review bundle supplied by the user matched every scientific output, including the four real-network assignments and all 80 pilot runs. The nine internal output hashes matched. The earlier partial local file inventory is retained as provenance. No additional Phase 1 scan is necessary.

## Purpose

This experiment isolates probability adaptation, node-level search and whole-community merges while keeping the objective unchanged. Every method begins with the explicit identity-link connected-component partition. Every accepted move and merge must increase the Phase 1 objective. The exact move formula, merge formula and layer weighting are unchanged from Step 02. An intralayer edge contributes according to its layer's modularity normalization; a coupling edge among triplicate IDs contributes lambda/192 on these new graphs.

The 18 new graphs contain 705 node-layer objects each. They use 312, 180 and 213 nodes in their three layers, respectively. All have 64 triplicate IDs, 48 two-layer identifiers, 240 explicit identity edges, and different numbers of intralayer edges. The objective includes only the 192 pairs among triplicate IDs, as in the original definition. Identity components include the other 48 links, but the latter have zero objective weight. This controls for the same initialization and scope of the objective across all methods. It does not evaluate whether excluding partial-coverage links is preferable. That will be a separate representation experiment.

## Comparison

| Policy | Proposed node action | Accepted change |
|---|---|---|
| Greedy | Highest exact gain among current candidates | Strictly positive |
| Uniform | Uniform draw over the same candidates | Strictly positive |
| Adaptive | Draw using linear reward-penalty probabilities mixed with 10% uniform exploration | Strictly positive |

The candidate set contains all labels of intralayer and objective-coupled neighbors plus a new singleton, excluding the current label. An unlinked destination cannot dominate a singleton for a positive move under this objective. The singleton action uses the symbolic key -1, with a fresh community label allocated upon acceptance. For the adaptive policy, each node's first candidate distribution is uniform. When actions change, remaining probabilities are retained and unseen actions receive mass 1e-6 before renormalization. A proposed move is rewarded if it improves the exact objective. Otherwise it is penalized. The learning rates 0.25 and 0.05 are carried from the previous work. The probabilities are renormalized after every update. The 10% exploration mixture was chosen before this pilot to permit continued proposals of new actions. These choices remain developmental and have not undergone parameter optimization.

The policy itself differs from the original MLCLA reward. It stores a probability distribution and uses reward and penalty, but its sequential exact-gain evaluation replaces the synchronous heuristic reward of Phase 1. Calling the adaptive variant a separate test configuration avoids implying that the Phase 1 implementation behaved this way.

Each policy is evaluated with and without whole-community merges. The merge-enabled versions share the exact same disjoint positive-gain merge routine at the end of each node sweep. The pairing of methods is by graph and optimization seed. Node-order randomness uses the same seed across arms and a separate action RNG. The stochastic arms are run for all 30 sweeps. The greedy arm can terminate sooner if an entire sweep produces no positive change. All arms have the same maximum number of node visits and merge opportunities within each merge setting. The candidate-score calculation is common; the adaptive layer incurs a probability-update cost. Wall-clock time includes optimization, gain verification and terminal diagnostics and depends on the machine. No claim of global optimality follows from zero remaining profitable single-node moves and pair merges.

## Ground truth and reporting

The aligned and partial designs have four planted global communities satisfying the same rule used in Phase 1. A predicted group qualifies when five or more of the triplicate IDs each have all their copies in that group. Match qualifying predictions to planted communities one to one by maximum total Jaccard similarity over node-layer objects, then count matches at Jaccard 0.25, 0.50 and 0.75. The negative design has exactly one ID in every possible triple of the four planted groups. A relation between any three intact layer groups has fewer than five triple-aligned identifiers. It has no designated global truth partition. A qualifying group detected in a negative graph is an exploratory false-positive signal, because an optimization algorithm can make groups span multiple planted blocks. Report per-run and graph-level outcomes; do not interpret optimization seeds as independent graphs.

The graph_conditions.csv file records the generated topology and descriptive layer statistics. Realized degree CV values are in layer order 0, 1, 2. The graph_truth.csv, graph_edges.csv and assignments.csv files retain every graph and every partition. The per_run.csv file reports objective, layer-wise ARI, full ARI for positive designs, eligibility and matching counts, objective-search diagnostics, elapsed time and partition hash. The condition_summary.csv file reports all 36 combinations of overlap, mixing, policy and merges (each uses 3 graphs and 3 optimizer seeds). The paired_graph_differences.csv file reports differences of averages over the 3 seeds for each graph, with graph-wise means, medians and win/tie/loss counts. For recovery, positive graphs only contribute. The optimization_trace.csv file records the directly verified exact objective change per sweep.

The three seeds are paired optimizer runs on each graph. They are not independent biological replicates. The pilot has only three graphs per condition. Interpret differences descriptively, and use larger independent benchmark and empirical experiments to support any eventual comparative claim. The 30-sweep budget and exploration setting may influence results. Do not select or claim a final algorithm solely from this development set.

## Software checks

The direct score is recomputed after every sweep. Predicted and observed gains must agree within 1e-9, and the score must be monotone within 1e-12 tolerance. Three unit tests verify reward/penalty and action changes, graph counts and truth recovery, and positive-gain search under every policy/merge combination. An independent verifier reconstructs each partition from exported CSVs, verifies topology and partition fingerprints, recalculates the objective and computes ARI and Jaccard assignment counts separately using scikit-learn and SciPy. It is optional and requires those two packages. The primary script uses the Python standard library only.

## Development result

All 324 runs completed. On the 12 positive networks with 3 seeds each, there are 144 possible matched planted communities.

| Policy | Node-only matches | With merges matches | Negative runs with eligibility, node-only | Negative runs with eligibility, with merges |
|---|---:|---:|---:|---:|
| Greedy | 6/144 | 132/144 | 0/18 | 12/18 |
| Uniform | 1/144 | 129/144 | 0/18 | 12/18 |
| Adaptive | 0/144 | 127/144 | 0/18 | 12/18 |

Each match requires one-to-one Jaccard similarity at least 0.50. The 144 possible matches are four planted groups times 12 positive graphs times three optimizer seeds. Negative run-level counts come from six graphs times three optimizer seeds. At least one seed produced eligibility on all six negative graphs for greedy + merges and on five of six each for uniform + merges and adaptive + merges.

For the objective across 18 graphs (mean over three seeds per graph), adaptive + merges compared with greedy + merges had a median paired difference of -0.003709 and 4 wins, 2 ties and 12 losses. Compared with uniform + merges the median difference was -0.001008 and 6 wins, 1 tie and 11 losses. On positive graph-level match counts, adaptive had two wins, eight ties and two losses versus greedy; it had two wins, seven ties and three losses versus uniform. These counts do not establish population-level performance differences.

The direct community-level merge operation appears to account for most of the increased recovery in the tested configurations. The tested adaptive probabilities have not demonstrated incremental value. The negative-control results additionally show that a more effective optimizer can find communities satisfying the original criterion even in a design without conserved eligible planted groups. A five-ID cutoff alone cannot distinguish true cross-disease community organization from alignment encouraged by the objective.

Preserve these negative findings. Next examine the coupling representation and eligibility calibration under explicit stratified identity nulls and independent simulations before proposing a final optimizer. Compare all candidate methods using a matched objective, coupling definition and computational budget. If an adaptive variant repeatedly fails to outperform simple controls, revise the manuscript's methodological claims and consider using learning automata as a comparative method rather than claiming a new superior optimizer. No real-network biological inference is justified by this pilot.
