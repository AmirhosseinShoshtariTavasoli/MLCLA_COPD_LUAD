# Figure Outputs

This folder is reserved for selected **final manuscript and supplementary figure exports** associated with the harmonized MLCLA-Net analysis.

## Current repository status

The figure-generation scripts and final exported figure files should be audited together before binary figure files are added to this directory.

For that reason, this folder currently contains documentation only. This avoids publishing historical graphics that were generated from the earlier, superseded five-community analysis.

## Files that may be added after script audit

Final exported figures should be added only when they can be matched to:

1. the final manuscript;
2. the final Supplementary Figures document;
3. the audited `scripts/09_figures/` implementation; and
4. the final harmonized numerical results.

Recommended formats are PNG, TIFF, SVG, or PDF depending on the original figure-generation workflow and journal requirements.

## Final supplementary-figure set

The harmonized Supplementary Figures package contains five retained figures:

- **Figure S1** — COPD miRNA–mRNA association network
- **Figure S2** — COPD gene co-expression network
- **Figure S3** — LUAD miRNA–mRNA association network
- **Figure S4** — LUAD gene co-expression network
- **Figure S5** — comparative COPD/LUAD network characteristics

Historical Supplementary Figures S6–S10 are not part of the corrected final package.

## Figures that must not be reintroduced

Do not add figures based on:

- historical five retained MLCLA communities;
- historical community-specific candidate sets;
- historical shared-miRNA-anchor interpretations;
- historical community-level survival results;
- obsolete node/edge counts;
- the superseded 24,150-node / 209,503-edge multilayer network;
- the superseded best iteration 282 result.

## Numerical consistency gates

Any final MLCLA-related figure added to this folder must be consistent with the final harmonized analysis:

- 9,546 total node-layer objects
- 185,353 unique intralayer edges
- 2,319 pairwise interlayer identity links
- 187,672 total supra-network edges
- 150 genuine three-layer shared genes
- primary λ = 0.10
- best iteration = 92
- termination iteration = 132
- best global objective = 0.5284
- average intralayer modularity = 0.5266
- internal interlayer alignment = 0.0178
- qualifying MLCLA communities = 0

## Resolution

Publication-resolution upgrades are not required for the repository at this stage unless needed for reproducibility or requested during editorial/reviewer revision.

## Next step

Audit `scripts/09_figures/` and the actual final manuscript figure files. After that audit, add only the verified final exports to this folder.
