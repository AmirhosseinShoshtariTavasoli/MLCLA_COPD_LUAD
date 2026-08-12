# Figure Outputs

This folder is reserved for selected final manuscript and supplementary figure exports associated with the harmonized MLCLA-Net analysis.

## Current repository status

The figure-generation scripts and final exported figure files should be audited together before binary figure files are added to this directory.

For that reason, this folder currently contains documentation only. Final figure exports should be added once they have been matched to the final manuscript, Supplementary Materials, audited figure-generation scripts, and harmonized analysis outputs.

## Figure inclusion criteria

Figure files added to this directory should be consistent with:

1. the final manuscript;
2. the final Supplementary Figures document;
3. the audited `scripts/09_figures/` implementation; and
4. the final harmonized numerical results.

Recommended export formats are PNG, TIFF, SVG, or PDF, depending on the original figure-generation workflow and journal requirements.

## Final supplementary-figure set

The final Supplementary Figures package contains:

- **Figure S1** — COPD miRNA–mRNA association network
- **Figure S2** — COPD gene co-expression network
- **Figure S3** — LUAD miRNA–mRNA association network
- **Figure S4** — LUAD gene co-expression network
- **Figure S5** — comparative COPD/LUAD network characteristics

## Numerical consistency

Any MLCLA-related figure added to this folder should be consistent with the final harmonized analysis:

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

Publication-resolution upgrades are not required for the repository at this stage unless needed for reproducibility or requested during editorial or reviewer revision.

## Next step

Audit `scripts/09_figures/` together with the actual final manuscript figure files. After that audit, add the verified final exports to this folder.
