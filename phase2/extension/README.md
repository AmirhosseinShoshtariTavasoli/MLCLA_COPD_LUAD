# Phase II extension — Steps 09–10

This additive extension contains the reviewed conventional-partition comparisons, disease–control differential-coherence analyses, sampling-unit audit, donor-mapped sensitivity and signed consensus WGCNA comparisons. The earlier Step 08A evidence freeze and Steps 01–08B remain unchanged. The primary four frozen cores (M12, M28, M34, M64) contain 194 distinct genes; no core was reselected for these follow-up tests.

The manuscript title for the current study is *Shared Transcriptomic Organization and Disease-Associated Coherence Changes in COPD and Lung Adenocarcinoma: An Evidence-Calibrated Multilayer Network Analysis*. Citation: Amirhossein Fathinavid and Amirhossein Shoshtari Tavasoli, manuscript in preparation (no publication DOI assigned).

## Scientific results and interpretation

| Analysis | Evidence and scope |
|---|---|
| Step 09A | Independent Louvain/Leiden intersections: 8 and 6 structurally calibrated and jointly coherent candidates, respectively. All four fixed joint cores retain cross-disease coherence in the comparative family. Nested-backbone matches are conditional and descriptive. |
| Step 09B and 09B Fix1 | Outcome-blind audit and platform/metadata repair. The original Step 09B is historical and superseded; use Fix1 for subsequent inference. Candidate cohorts: COPD GSE47460 GPL14550 (144 COPD, 91 control specimens); LUAD GSE43458 GPL6244 (30 tumor–normal title-linked pairs). GPL6480 and GSE10072 remain audited, not pooled/used for the primary tests. |
| Step 09C | Eight fixed-panel differential-coherence tests; 3 Holm-supported: COPD M12, LUAD M34 and M64. No core is supported in both disease contrasts. The paired LUAD normal tissue is not a population control. |
| Step 09D | Common-gene, gene-contribution, leave-one-gene-out and specimen/pair deletion analyses are descriptive sensitivity/context, not newly calibrated hypothesis tests. |
| Step 10A | Partial public-source donor mapping. Primary COPD 111/144 case and 56/91 comparator specimens have mapped unique donors within the selected groups; no repeated mapped donor. Unmapped records and between-study overlap are unresolved; title/description review does not independently establish LUAD pair identity. |
| Step 10A1 | Same-cohort mapped subset preserves all four full analysis effect directions; M12 delta 0.10545, basic 95% CI 0.03849–0.17414, exploratory Holm p 0.014. Covariate support gate fails. The original eight-test results are not replaced. |
| Step 10B1 | Signed consensus WGCNA fits on 1,596 shared genes (discovery COPD n=17; LUAD n=117); power 12 produces 20 non-grey modules and power 6 produces 17. Matches are discovery-only. M12 has low Jaccard overlap (0.125 and 0.277); other core matches differ. |
| Step 10B2 | Of 20 and 17 non-grey comparator modules, 17 and 15 are testable, respectively; all testable modules and all four fixed joint cores meet their own familywise cross-disease coherence criterion. Six of 16 pointwise matched contrasts favor the joint core, eight cross zero and two favor WGCNA. Different coverage and non-independent reused holdouts limit interpretation. |

Coherence is a mean signed pairwise Spearman-correlation statistic, not individual-level classification accuracy. Comparative external coherence is conditional on the prior gene universe and observed cohort eligibility; its intervals are pointwise, not simultaneous superiority tests. Neither conventional comparators nor the multilayer approach demonstrate general algorithmic superiority. These findings do not establish causal regulation, disease-specific rewiring, clinical prediction or therapeutic targets.

## Files

- `workflow/StepXX/`: exact scripts, tests and protocols from each original stage package; helper duplication is intentional. The original private-path run guide is represented by a clearly labeled local-path adaptation. Empty optional LUAD crosswalk templates are only schemas.
- `Supplementary/Supplementary_Data/Step09_Extension/` and `Step10_Extension/`: byte-identical included aggregate reports with original output manifests and separate published-subset hashes. Historical Step09B retains only its superseded config and summary; Fix1 is authoritative. Original local artifact hash manifests and private archive bytes are excluded.
- `Supplementary/Supplementary_Data/Aggregate_Results/`, `Supplementary/Historical_Diagnostics/`: previously curated aggregate context.
- `Main_Figures/`: all 9 current main figures in PNG and PDF; `Supplementary/Supplementary_Figures/`: the 6 supplementary figures in both formats. Original Figures 2–6 and S1–S5 retain the earlier Phase II artwork.
- `Reproduction/`, `Source_Data/`, `Supplementary/Reproduction/`: updated Figure 1, 7–9 and supplementary S6 plotting source and supporting data. Figures 2–6 and S1–S5 use original Step08B scripts and freeze in the parent directory.
- `provenance/`: exact origin package and reviewed main-script hashes, recorded helper-script pins, required local archive names/sizes/hashes, report subset provenance and stage test record.
- `verify_extension.py`, `extension_sha256.json`: standard-library validation of the staged extension, underlying published report bytes, recorded script pins, plot inputs, and numerical checkpoints.

## Quick validation and figure regeneration

From this directory with Python 3.12:

```powershell
py -3.12 .\verify_extension.py
py -3.12 ..\verify_release.py
```

All validation checks are read-only. The main release verifier still validates the untouched original manifest. The extension verifier validates a separate manifest and intentionally rejects unlisted files. Run it on a clean tracked copy, not a local execution directory.

For figure reproduction, copy this whole extension directory into a separate **non-repository** directory and run from the copy. Use a separate Python 3.12 environment:

```powershell
py -3.12 -m venv .venv-artwork
.\.venv-artwork\Scripts\python.exe -m pip install -r requirements-artwork.txt
.\.venv-artwork\Scripts\python.exe Reproduction\generate_extended_figures_step10.py
.\.venv-artwork\Scripts\python.exe Reproduction\generate_figure_09.py
.\.venv-artwork\Scripts\python.exe Supplementary\Reproduction\generate_supplementary_figure_s06.py
```

Keep released figure bytes unchanged. Platform-specific figure serialization can vary. Original Step08B provides reproduction of historical figures and the original primary numerical tables; all later reviewed numerical reports are directly readable here without raw samples.

## Full analysis recreation and data availability

The source archive is **not a standalone raw-to-results executable package**. As in the original Phase II release, the full analyses require the exact author-retained previous run directories, local expression arrays, metadata, source databases, references, and reviewed prerequisite ZIPs. See `provenance/required_inputs.csv` and each stage's local run guide and protocol. Copy the executable stage to a local non-repository directory and restore exactly the archive files in its Data/ directory. The checks are deliberately pinned; do not bypass them or replace historical source files with unverified downloads. The original private artifacts and exact review ZIPs (including their local-artifact digests) are not dumped into GitHub.

Use the parent directory's analysis requirements and the extension requirements as observed dependency guidance, **not** a complete lockfile. Reviewed Python results recorded Python 3.12.3, NumPy 1.26.4 and SciPy 1.13.0 where reported; Step10A used pyreadr 0.5.9. Only Step10B1 fits WGCNA, using R 4.6.2, WGCNA 1.74, dynamicTreeCut 1.63.1, fastcluster 1.3.0; Step10B2 uses the frozen membership from that fit, not a refit. The R versions are recorded in the aggregate runtime report. Unit tests with the original stage Data archives were rerun in a separate build environment; this is not a fresh execution of the private sample-level analyses or R fitting.

Source references include GEO GSE47460 and GSE43458, and the versioned Bioconductor COPDSexualDimorphism.data source (DOI 10.18129/B9.bioc.COPDSexualDimorphism.data). Public GEO accession links in source audit provenance are references, not participant crosswalks. Do not redistribute raw expression, sample membership, tissue–donor mappings or private clinical records. Derived gene/pathway outputs and figures are candidates for release subject to author review, applicable database/source terms and coauthor approval. The existing repository license is preserved; do not treat it as a license to redistribute external source data. Unpublished manuscript and supplementary document drafts are intentionally excluded.

No claim of independent replication or method superiority is made. The materials are an author-review extension and must be approved for public redistribution before pushing.
