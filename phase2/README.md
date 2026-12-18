# COPD–LUAD multilayer transcriptomic network analysis — Phase 2

**Author-review candidate.** This directory is a self-contained publication-artwork reproduction package and an archive of the exact analysis-stage source code. It supplements, rather than replaces, the historical Phase 1 repository. It does not contain raw expression data, clinical/sample-level metadata, source database releases, private run checkpoints or unpublished manuscript files. Author and redistribution review is required before public release.

## Scientific scope

The revised primary analysis uses two weighted positive mRNA networks, with independently supported intralayer associations and exact HGNC identities across diseases. The historical three-layer graph and learning-inspired policy tests are retained as diagnostics, not the primary inference. The primary optimizer is the matched-Leiden initialized exact-gain greedy joint fit, not the original MLCLA learning rule. Historical empirical structural-null p = 0.57. Adaptive proposals did not demonstrate superiority in the matched empirical comparisons. No miRNA layer is promoted to the primary network.

| Evidence | Frozen result |
|---|---:|
| COPD positive backbone | 2,934 nodes, 2,465 edges |
| LUAD positive backbone | 6,243 nodes, 9,502 edges |
| Shared incident HGNC genes | 1,596 |
| Structural correspondence null | p = 0.002 (499 null draws) |
| Refined degree/component-size null | p = 0.002 |
| Frozen strict core modules | 4 (IDs 12, 28, 34, 64) |
| Distinct strict core genes | 194 |
| BY-significant pathway tests | 18 of 1,212 |
| Held-out coherence | All four cores, Holm p = 0.0004 before and after adjustment |

The held-out comparator also supports coherence in non-disease tissue. The findings support conditional shared molecular organization; they do not establish disease-specific rewiring, causal regulation, clinical prediction or algorithm superiority. Enrichment is exploratory. Full interpretation is in `results/Analysis_Interpretation.md`.

## Folder structure

- `workflow/`: the 26 original stage snapshots (scripts, protocols, tests and small non-participant configuration JSONs); duplicated helper scripts are intentional because they are pinned by stage.
- `frozen/Step08A_review_bundle.zip`: exact final numerical evidence freeze (44 checked members plus manifest), including all numerical null results, core inventory, derived module nodes/edges and pathway overlap records.
- `reproduction/`: original Step08B scripts to rebuild the six main and five supplementary figures, the four main tables and their caption document.
- `results/`: browsable frozen summary, interpretation, primary tables and curated historical diagnostic tables.
- `provenance/`: original byte hashes, executed-script comparison, exact names and hashes of omitted local inputs, and observed analysis environment.
- `verify_release.py`: dependency-free integrity check; verifies packaged files, syntax, frozen evidence and key counts.

## Quick reproduction of published results

Use Python 3.12 in a separate environment (do not change the original analysis environment). From this directory in Windows PowerShell:

    py -3.12 -m venv .venv-artwork
    .\.venv-artwork\Scripts\python.exe -m pip install -r requirements-artwork.txt
    .\.venv-artwork\Scripts\python.exe verify_release.py
    .\.venv-artwork\Scripts\python.exe reproduction\generate_figures.py frozen\Step08A_review_bundle.zip Rebuilt
    .\.venv-artwork\Scripts\python.exe reproduction\generate_tables.py frozen\Step08A_review_bundle.zip Rebuilt

The figure/table generators independently check the frozen ZIP and the internal report digests before execution. In the package verification, all four CSV tables and eleven PNG figures were byte-identical to the reviewed Step08B versions; all 42 copied source-data files also matched. PDF bytes may vary because of serialization metadata. Numerical table evidence is exact; plot/PDF file serialization and rendering may vary across platforms. The original freeze is never modified. The complete numerical archive is already provided; no calculations from raw samples are required to inspect it.

## Full analysis recreation: required private dependencies

The source code and protocol snapshots preserve the actual step-specific dependency layout. The full pipeline is **not a standalone one-command raw-to-results reproduction**: earlier stage scripts verify exact historical snapshots, reviewed reports and local artifact hashes, and Step08A requires the original Phase 2 local run tree. The author retains these files privately. See `provenance/local_inputs_not_included.csv` for the precise prerequisite archive names, sizes and checksums from each original stage package; JSON configurations and pins are present in the code tree. Locally restore the required files to each stage's Data folder and supply original Results and LOCAL_ONLY paths as documented in its LOCAL_RUN_GUIDE and protocol. The original execution tree should not be copied wholesale into GitHub. Start with `requirements-analysis.txt` only for the observed network-analysis backend; it is not a full lockfile for all stages.

- Steps 01–03C: historical snapshot audit, objective and synthetic/empirical null diagnostics.
- Steps 04A–04F: source inventory, cohort reconciliation, annotation and expression preparation.
- Steps 05A–05E: signed association screening, reselection, replication, evidence audit; executed Step05D is **Fix1**.
- Steps 06A–06E: two-layer network construction, independent and joint optimization, primary and refined correspondence nulls.
- Steps 07A–07D: enrichment, held-out coverage and coherence, covariate and non-disease sensitivity; executed Step07B is **MLCLA_P2_Step07B_Fix1.py** (original retained only for history).
- Step08A: immutable evidence freeze. Step08B: artwork and tables from the freeze.

Do not bypass a hash check or regenerate historical dependencies with changed data simply to make the script run.

## Source datasets and annotation

| Purpose | Accession(s) |
|---|---|
| Discovery | GEO GSE38974; GDC TCGA-LUAD |
| External mRNA association replication | GEO GSE76925, GSE57148, GSE32863 |
| Held-out module coherence | GEO GSE103174, GSE31210 |
| Audited but excluded | GEO GSE19804 (histology not verified) |

GEO: https://www.ncbi.nlm.nih.gov/geo/ ; GDC: https://portal.gdc.cancer.gov/ ; HGNC: https://www.genenames.org/ ; miRBase: https://www.mirbase.org/ ; MSigDB: https://www.gsea-msigdb.org/gsea/msigdb/ . Enrichment used MSigDB Human 2025.1.Hs Hallmark and Reactome; the archived miRTarBase release was unverified, so its evidence is provisional. The stage protocols document exact source checks and filters. Current downloads may not match the archived byte hashes. Source datasets and annotations are subject to their own terms; no raw databases or individual-level records are distributed here.

## Release and citation

Amirhossein Fathinavid and Amirhossein Shoshtari Tavasoli. Revised manuscript in preparation. Cite the published study when a DOI is available. Preserve the existing repository license and verify it applies to the new code; no new license is assigned by this bundle. Redistribution approval is required for the derived gene/pathway outputs and source terms. Review archive and code before pushing to a public repository.
