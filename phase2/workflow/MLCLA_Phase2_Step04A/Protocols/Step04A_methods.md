# Step 04A: source audit and reconstruction preflight

## Rationale
Step 03C finished with no module significant against the conditional identity null (joint p = 0.57). This result applies only to the archived graph. Reviewers 2–5 requested explicit middle-layer construction, consistent disease-specific association criteria, actual matched samples, patient-level resampling, and validation of network structure. The next analyses must start from verified source expression and phenotype data instead of tuning parameters on the existing graph.

## Historical graph audit
The pinned original construction package is verified against its SHA-256 manifest. The user-executed Step 03C review is also verified against all internal digests. The 211,119 original row records are aggregated by undirected canonical node-layer edge and reconciled with the detailed corrected graph and the executable graph. All 185,353 intralayer and 2,319 identity edges are accounted for. Original numeric fields are categorized by availability and sign without presuming they are Pearson or Spearman coefficients; the harmonized graph uses unit weights. In the archived cross-layer association network, an hsa- prefix is a heuristic identifier pattern, not a curated miRNA annotation. Date-like strings, legacy star notation, composite probe labels, host-gene symbols, and strand/precursor resolution need explicit annotation before rebuilding.

| Layer | Unique edges | Edges with original numeric weight | Edges without original numeric weight |
|---|---:|---:|---:|
| COPD gene co-expression | 138838 | 0 | 138838 |
| miRNA association | 3886 | 360 | 3526 |
| LUAD gene co-expression | 42629 | 42629 | 0 |

All 3,886 middle-layer edges connect one hsa-prefixed identifier to one non-hsa-prefixed identifier in the archived representation. The middle layer has 264 hsa-prefixed identifiers, of which 63 contain slash-delimited composite labels and 22 non-composite identifiers end in a legacy star. The remaining 1,732 identifiers should not be assumed to be confirmed protein-coding genes. No inference about source disease, intersection/union rules, opposite-sign associations, or exact correlation thresholds can be made from numeric availability alone. A full signed replay of the archived topology is not defensible from this archive alone.

## Read-only local source discovery
The user supplies their existing Phase 1 root. Search relevant local files and one level of ZIP members for candidate discovery and validation expression matrices, sample maps, phenotype files, identifier maps, association edge tables, source scripts and the exact named historical workbook and Ensembl mapping. Compare those two named historical source files to recorded checksums if present. No source contents are copied into the review bundle. Filename and generic header observations must be validated before selecting the definitive source. The local-only path index maps candidate IDs to their relative location or ZIP member, and stays local. The script intentionally does not scan nested ZIPs, other archives or symlinks/junctions. It ignores common dependency directories and sensitive credential filenames. Names need manual checking before the review ZIP is shared. Candidate file counts may include duplicates or ambiguous dataset labels.

## Planned subsequent steps (not implemented here)
1. Confirm actual dataset, modality, preprocessing state, scale, gene/miRNA identity and phenotype/sample/patient joins. Verify case/control, pairing, multiple aliquots, smoking and available covariates. Retain appropriate single-subject matching and group-specific analyses. Do not select samples based on desired results.
2. Reconstruct the historical middle layer by mapping actual original source edge lists to its archived endpoints, and document unmatched or ambiguous records. When provenance cannot be established, distinguish this from a transparent new construction.
3. Freeze a common disease-specific association policy before reanalysis, including matched-sample cohorts, filtering, common correlation method, multiple testing, effect size, sign, feature eligibility, coverage and sensitivity thresholds. Compare separate disease association layers to a clearly defined merged layer. Preserve weights and signs in source edge tables and use a sign-appropriate objective for partitioning.
4. Bootstrap subjects and rebuild networks. Evaluate edge and module robustness, degree/coverage-aware molecular-overlap null, and independent mRNA network preservation. Test paired contrasts in external cohorts where design warrants. Enrichment must use a defensible selection-eligible universe. Distinguish algorithmic benchmarks from biological evidence.

Status of this step is a preflight: no raw expression matrix validation, no sample matching, no network rebuilding, no change to the original Phase 1 files. The archive's exact file hash references are historical claims; source bytes must be found on the user's machine to confirm them.
