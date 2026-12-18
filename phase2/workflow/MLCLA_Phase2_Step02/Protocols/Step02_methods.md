# MLCLA-Net Phase 2 | Step 02

**Objective-function and optimizer diagnosis**  
17 December 2026  
Development analysis following the rejected Phase 1 manuscript

## 1. Scope and preserved inputs

The latest local review bundle has SHA-256 b997ea12a2675ce47e81f74e3180820d6cc503ce26477e483e6d0f75b7fb1170. All five Supplementary Table S4.5 file digests match the local archive. Thirteen of 489 selected reference members were confirmed locally. The remaining members are unconfirmed by that search, including the archived synthetic and multiseed files and corresponding source scripts. The saved source archives remain available in the Step 01 reference snapshot, with a pinned digest.

The real graph contains 9,546 node-layer objects, 185,353 intralayer edges and 2,319 explicit identity links. There are 150 all-three-layer genes. All graphs and inputs in this step are read from the pinned snapshot or generated from specified fresh pilot seeds. No Phase 1 files are changed. This step makes no biological discovery claim and does not change the manuscript.

## 2. Original objective and the diagnostic question

For an undirected, unit-weight layer (l), define (m_l) as its number of edges, (e_{lc}) as the number of edges internal to community (c), and (K_{lc}) as its sum of node degrees. The original modularity is

    Q_l = sum_c [ e_lc / m_l - (K_lc / (2*m_l))^2 ]

The original objective is

    F = (Q_0 + Q_1 + Q_2) / 3 + lambda * A
    A = (# co-assigned pairs of copies of the 150 three-layer IDs) / 450

The coupling stays at 0.10 throughout. The three pairs per shared ID have the same weight. We retain this limited original objective to isolate optimization. The 1,869 remaining explicit identity links do not contribute to the global alignment term. That is a limitation of the original objective, which will need separate investigation. Explicit identity links are used for initialization and in the controlled learning-rule implementation. The four ambiguous name matches identified in Step 01 are excluded.

The historical learning rule proposes simultaneous node-label updates. Its local reward is the fraction of intralayer neighbors having the proposed label plus lambda times the fraction of cross-layer counterparts having that label. A move receiving a strictly better local score may be rewarded even when the proposed global objective falls. New actions receive a tiny initial probability after the initial uniform action distribution. This reward differs from the exact modularity change and can leave the algorithm far from a local maximum of F. It can also struggle to move a whole community's label in one coordinated step.

The Step 02 conventional control evaluates exactly the same F as the archived graph objective. It is an independent optimizer for comparison, not a claim that the original cellular learning automata algorithm has been improved.

## 3. Exact gain calculation

For a node of degree k moving from community a to b within layer l, let n_a and n_b denote its intralayer edges to these communities. Let c_a and c_b denote the number of the node's global-objective coupling partners assigned to these communities. Let K_a and K_b denote the corresponding layer degree totals before the move, including the moving node in K_a. Let M be the number of coupling pairs (450 on the real graph). The exact objective change is

    delta_F = (n_b - n_a)/(3*m_l)
              + k*(K_a - K_b - k)/(6*m_l^2)
              + lambda*(c_b - c_a)/M

A new singleton is a candidate with zero neighbor count and zero community degree total. An existing community with neither intralayer neighbors nor coupled copies cannot give a greater gain than a new singleton, because the degree-product term is nonpositive.

For a merge of entire communities a and b, denote by e_l(a,b) the intralayer edges between them and by c(a,b) the global-objective coupling edges between them.

    delta_F = sum_l [ e_l(a,b)/(3*m_l) - K_la*K_lb/(6*m_l^2) ]
              + lambda*c(a,b)/M

Optimization alternates a node sweep and a community merge sweep. Node order is shuffled using Python seed 42. Each node moves to the highest positive-gain candidate. Merges are ranked by gain and ties resolved by label order. Only disjoint merge pairs are applied in each sweep so their gains are independent. The maximum is 20 rounds and the method stops early if no move or merge is accepted. A gain of at most 1e-12 is treated as numerical zero. A separate direct calculation verifies the actual gain after every round with a 1e-9 absolute tolerance. The counts of remaining profitable moves and merges are recorded at termination. This method has no global optimality guarantee and cannot rule out multi-node moves or splits, even if both residual counts reach zero.

The archive contains seed-42 assignments for six methods. Their recomputed within-layer modularities and qualifying-community counts match the stored summary. The same F is evaluated for all six, followed by conventional refinement of the MLCLA, Leiden and Louvain partitions and a run from explicit-identity connected components. Step 01's fixed-within-layer relinking is applied separately to the three archived assignments. Refinement starts from the original assignments, without using the relinked output as input. The relinking keeps all intralayer memberships fixed and accepts a candidate only if the coupling term improves.

## 4. Real-network diagnostic

| Method or starting partition | F | Mean Q | Pair alignment | Qualifying groups |
|---|---:|---:|---:|---:|
| Archived MLCLA | 0.52837 | 0.52660 | 0.01778 | 0 |
| MLCLA after relinking | 0.55437 | 0.52660 | 0.27778 | 1 |
| MLCLA after conventional refinement | 0.67005 | 0.57094 | 0.99111 | 9 |
| Leiden after conventional refinement | 0.64152 | 0.54241 | 0.99111 | 7 |
| Louvain after conventional refinement | 0.63333 | 0.53378 | 0.99556 | 7 |
| Identity initialization and conventional refinement | 0.68294 | 0.58294 | 1.00000 | 10 |

The archived MLCLA partition had 1,235 nodes with a positive move and 707 positive merge candidates. The best individual gains were 0.00043669 and 0.00539403, respectively. The refined MLCLA partition had no remaining profitable move or pair merge at the tested tolerance. The identity-initialized conventional method reached the round budget with 39 profitable merge candidates remaining. Its objective is nevertheless above all compared real-network partitions.

These findings identify an optimization limitation under the original objective. They do not prove algorithm failure under every configuration. Higher F and more qualifying groups are expected when directly optimizing the coupling and modularity terms. Those outputs do not establish true biological communities or an advantage from learning automata.

## 5. Fresh paired pilot on synthetic networks

Each of 20 fresh networks has three layers, 120 nodes per layer and four planted groups of 30 per layer. There are 64 identifiers with copies in all three layers and 14 unique identifiers per group per layer. Each network uses the same three target degrees (16, 12, 16) and mixing mu in {0.10, 0.30}. Five independent topology seeds per combination use the rule 910000 + 1000*(100*mu) + 100*I(negative) + replicate. The aligned design places 16 triplicate IDs in each corresponding group. The negative design contains exactly one shared identifier for each possible triple of planted layer groups (4 x 4 x 4). No triple of intact planted groups in the negative design can qualify under the five-shared-ID rule, even after relabeling the layer groups. For each layer, within-group edge probability is (1-mu)*target_degree/29 and between-group probability is mu*target_degree/90. All edges are unweighted and unsigned. Node order is independently shuffled before the topology is generated. The SHA-256 column identifies each graph and its truth labels. The optimizer is never provided with truth labels.

Four comparisons use each same graph.

- Learning rule from explicit identity initialization. This is a controlled Python reimplementation of the historical reward rule, using the same learning rates (0.25 reward and 0.05 penalty), iteration limit (1,000), patience (40), candidate initialization and local score. It uses Python random.Random and a new node order, whereas the archived code uses NumPy and NetworkX. It is not an exact replay of Phase 1. It only uses explicit counterpart links. In these synthetic graphs all counterparts belong to the 64 shared triples.
- Learning rule followed by the fixed-within-layer relinking control.
- Identity initialization followed by the exact-gain conventional optimizer.
- Learning-rule output followed by the exact-gain conventional optimizer.

On the aligned 10 graphs, the conventional method from identity initialization and the refined learning-rule method each matched all 40 planted groups using one-to-one pairing and Jaccard >= 0.50. The learning-rule output alone matched zero. Relinking alone matched 39. In the 10 negative graphs, none of these methods produced a qualifying group. This is a small, deliberately structured development pilot. The identity-start greedy control performed at least as well as the refined learning-rule method here. The test does not establish a general advantage, a false-positive rate for realistic networks, or robustness to unequal sizes, degree heterogeneity, sign, missing overlap and sampling variability. Global ARI and planted matches are intentionally omitted for negatives because there is no designated shared global partition. The negative design allows groups to merge and the method is penalized descriptively if a qualifying group appears.

The objective is evaluated independently in each graph. Compare F between methods on the same graph with the same lambda only. Runtime columns for archived assignments are zero placeholders because those assignments were loaded without rerunning the earlier methods. The times for new computations depend on the machine. They are not comparative claims about the archived optimizer's runtime.

## 6. Verification and next action

All reported new exact gains were checked against direct recomputation. Four unit tests include exhaustive move and merge comparisons against direct objective differences on 100 small partitions, an independent singleton formula check, reproducibility and matching checks. The included reference run covers 20 pilot graphs and the real-network comparisons. The terminal prints the new review bundle. No additional packages are needed.

Next, the Phase 2 algorithm must be evaluated using independent larger multilayer benchmarks with realistic unequal sizes and degree distributions, alternative overlap and negative designs, and multiple independent optimization seeds. Include fair same-objective conventional optimization, the exact original implementation, matched initialization and any proposed revised learning-automata optimizer. An objective-matched adaptive update and a community/block-level move are reasonable candidates. Test their incremental contribution through ablation. If the learning component adds no measurable value, revise the methodological claim rather than assuming it contributes. Then address patient-level network construction, paired external differential-expression tests and external network validation.
