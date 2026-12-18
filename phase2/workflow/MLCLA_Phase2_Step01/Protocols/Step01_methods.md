# MLCLA-Net Phase 2 | Step 01
17 December 2026 · COPD and LUAD · Post-review diagnostic

## Working agreement

Keep Phase 1 intact. Extract the contents of the outer archive to Phase 2. Keep the inner reference ZIP compressed. The Python scripts resolve paths from their own locations. No internet access or packages beyond standard Python are needed for either analysis.

Run in PowerShell from Phase 2.

```powershell
py -3.12 .\Scripts\MLCLA_P2_Step01.py
```

Phase 1, Phase1, Phase_1, Phase-1 and their zero-padded variants are detected beside Phase 2, ignoring case. With a custom path or multiple candidates, append the following argument.

```powershell
--phase1 "..\Phase 1"
```

For a standalone run, append `--reference-only`. The output under Results/Step01 uses UTC to distinguish each invocation. Only the newly printed Step01_review_bundle.zip is needed to compare local coverage. It omits absolute paths and the node-level comparison. The included reference run under Results is a check against saved source archives, separate from the user's Windows copy.

## What was checked

- The inner archive contains 489 selected files from eight saved ZIP archives. Its origins.json records the container hash, original member path, size and member hash. Four source scripts are kept as text for inspection and are never executed. No raw patient matrices are required.
- Local comparison searches known file sizes and names and project-related ZIPs up to 250 MB. It skips nested ZIPs, links, version-control and environment directories. A missing match may reflect a changed filename, wrapping, line endings or a different version. The inventory covers the selected inputs only. The calculations always use the bundled hash-pinned snapshot. A partial match never replaces this snapshot.
- All five Table S4.5 SHA-256 values match. The real graph has 9,546 node–layer objects and 187,672 unique undirected unit-weight edges, including 2,319 identity links. Recomputed counts and mean modularity agree with the archived six-method comparison and 20 primary MLCLA runs. Seed 42 agrees exactly with its saved assignment. The duplicate exclusion check operates on undirected edges.
- Of 2,023 identifier strings present in multiple layers, the graph accepts 2,019. The four exclusions appear in identity_exclusions.csv. In the archived run_multiseed.py, build_base_gene_index and get_counterpart_nodes use the base string independently of explicit links. Initialization, proposals and local scores can therefore use these pairs. The four are outside the 150 three-layer genes used by the global alignment term. Their effect on the final labels remains unknown. Preserve identifier columns as text when importing the CSVs.
- Synthetic inputs include 90 truth files and 360 assignment files. The added coupling rows have a blank method field in the source summary. The archived extension script runs MLCLA alone, saves MLCLA_assignment.csv and uses the same generator. Runs were paired by task, seed, node universe and recorded counts. The audit checks the full and mean layer ARI, pairwise accuracy, alignment, objective arithmetic and counts against the archived summaries. It did not regenerate edges, verify identical adjacency across reruns or re-estimate synthetic modularity from edges.

## Recovery measures

The same strict rule applies to planted and inferred communities. Count each of the 150 shared identifiers once if its three copies share a global community label. Require at least five such identifiers per community. In every realization there are six planted communities of 300 node–layer members. The ρ levels 1.0, 0.8 and 0.6 give 25, 20 and 15 strictly aligned IDs per planted community, respectively.

For each run, maximize the sum of intersection-over-union similarities of eligible predicted and planted node–layer sets with one-to-one pairing and zero credit for unmatched sets. The dynamic program tracks subsets of six targets. The J25, J50 and J75 columns count pairs meeting each threshold after this same assignment. These descriptive cutoffs were added in Phase 2. At λ = 0.25 one of 15 eligible predictions had Jaccard 0.245 and failed the 0.50 check. At λ = 0.50 all five eligible predictions met the check. Empirical eligibility alone cannot demonstrate recovery when ground truth is unavailable.

The pairwise confusion matrix uses three comparisons per shared identifier, 450 per graph. A positive means the two copies have the same community label. Balanced accuracy is undefined when ρ = 1 because all true pairs are positive. Each graph contributes one run at each λ. Networks, community counts, within-network pairs and seeds are distinct units.

## Exploratory relinking

Within each layer, take each existing community as an indivisible block. Give each cross-layer block pair one point per shared three-layer identifier linking the blocks. Visit positive-weight pairs once in descending weight, breaking ties by SHA-256 of sorted member lists. Join components only if their layer sets are disjoint. Keep the candidate only if its pairwise alignment improves on the original. No planted labels enter this operation. It preserves all within-layer co-memberships. This greedy control can change global memberships and does not guarantee an optimum. The gain in the objective is mechanical because mean intralayer modularity stays fixed and λ is positive. Ground-truth scores are evaluated separately.

## Conditional shuffle check

The Step 01B run is included. To reproduce it separately, run the following command.

```powershell
py -3.12 .\Scripts\MLCLA_P2_Step01B.py
```

Keep COPD fixed. Independently permute the 150 identity assignments in each of the other layers, using the same two permutations across the 20 seed partitions in each draw. Reapply the same linkage and retention rule using shuffled identities. Repeat 999 times with Python seed 1729. Compare the observed number of seeds with at least one qualifying group to each draw. Nine draws reached at least 16 positive seeds. The descriptive upper-tail fraction with a plus-one correction is 10/1,000. The other columns are ancillary summaries with no multiple-comparison adjustment.

This is conditional on the original partitions, which were learned with the original links. It ignores degree, measurement coverage and uncertainty from participant sampling. It does not test the size of the 150-gene intersection, biological conservation or independent replication. Positive seeds may contain different communities. The control was developed after inspecting the original results. Future comparisons need new simulations, negatives, explicit identity eligibility, identical postprocessing for competing methods and external network validation before making biological claims.

## Checks and outputs

- recovery_summary.csv contains per-condition and pooled counts. Filter version to original before comparing with Supplementary Table S2.9. The 360 other rows in runs.csv describe the new control. The original and exploratory versions share the same 90 networks.
- planted.csv, runs.csv and matches.csv give target-level, run-level and prediction-level details. Runs without eligible predictions have no entries in matches.csv.
- empirical_baselines.csv, empirical_seeds.csv and seed42_comparison.csv document the real graph. Pair alignment counts label agreements among 450 copy pairs. Strict alignment requires all three copies in the same community.
- Run `py -3.12 .\Tests\check_controls.py` for standard-library tests. The optional independent_check.py cross-check uses scikit-learn and SciPy on the latest completed runs.csv. It was executed with scikit-learn 1.8.0 and SciPy 1.17.0, independently confirming all 720 ARI values and the matching totals where predictions qualified.
