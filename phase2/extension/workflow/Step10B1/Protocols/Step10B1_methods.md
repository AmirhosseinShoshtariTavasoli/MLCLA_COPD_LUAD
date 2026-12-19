# Step 10B1 frozen scientific protocol

## Question
Do standard WGCNA consensus modules overlap with the four established cross-disease MLCLA cores? This is a comparator analysis on a previously selected shared universe, not a fully discovery-selected universe or an independent validation of MLCLA.

## Inputs and provenance
- Exact reviewed Step04F discovery NPZ files: COPD mRNA, 17 cases; LUAD mRNA, 117 tumors. Verify reviewed matrix byte hashes and group masks before any fitting. Do not include controls, other cohorts, or clinical metadata.
- Restrict to the 1,596 HGNC identifiers shared by both layers of the reviewed Step06A positive_60 graph. The graph used prior external edge replication in constructing this universe; this selection is explicitly conditional. Check the original graph and Step07A background and four frozen cores (M12 50, M28 66, M34 39, M64 39; 194 genes total).
- Step10A1 pinned aggregate review verifies the preceding workflow state only; no donor-mapped effect outcome is used to fit WGCNA.
- No genes can be dropped, replaced, imputed or selected by result. Fail if a required gene is absent, ineligible, nonfinite or invariable.

## Fit (prespecified)
Within each discovery cohort, use average ranks per gene across disease-group samples (Pearson correlation of ranks gives Spearman correlation for the adjacency). Fit the official R WGCNA blockwiseConsensusModules function with signed adjacency and signed TOM, one block, primary power 12, sensitivity power 6, fixed seed 2026121912, one thread, full single-quantile 0.95 calibration, component-wise minimum consensus TOM, deepSplit=2, minModuleSize=30, mergeCutHeight=0.25, default other module-detection parameters as documented. No outcome-dependent power selection. Use WGCNA quality gates without allowing dropped samples or genes. Numeric 0 is grey/unassigned, not a biological module. Record R and WGCNA versions, session info, membership hashes, original input hashes and source code hashes. Power 6 is always secondary.

## Report
All WGCNA module sizes, all four-core versus all non-grey-module overlaps (including zeros), intersection size, Jaccard, fractional coverage in each direction and best Jaccard with deterministic tie-break. Treat best overlap as descriptive, not a significance test. Grey assignment and zero eligible modules are valid results. Do not choose a better-looking power after execution. Keep memberships and discovery rank expression local; public ZIP contains only aggregate overlaps, counts, metadata and checksums.

## Interpretation and next stage
Small COPD discovery n=17 limits stability. Unlike MLCLA, WGCNA is a dense consensus co-expression/TOM procedure and does not model distinct disease-layer copies, so these results do not establish superiority or equal objective optimization. The common universe was previously selected using replication evidence. Step10B2 will be designed after reviewing these frozen outputs, using fixed memberships, the existing independent-of-fit expression cohorts and a common evaluation framework (subject to verified sample identities and coverage). No new biological, clinical or causal claims are implied by overlap.

## References
Langfelder P, Horvath S. WGCNA: an R package for weighted correlation network analysis. BMC Bioinformatics. 2008;9:559. doi:10.1186/1471-2105-9-559.
Official WGCNA reference manual: https://cran.r-project.org/web/packages/WGCNA/refman/WGCNA.html (blockwiseConsensusModules).
Official project FAQ: https://edo98811.github.io/WGCNA_official_documentation/faq.html (sample-size limitations).

## Verification status before author execution
Python unit tests cover archive pins, discovery rank extraction, fail-closed eligibility, membership semantics, overlap, grey handling, and privacy allowlist. The R runtime is not installed in the packaging environment. The R call was checked against official documentation, but actual package execution and data-dependent behavior remain unverified until the author runs it.
