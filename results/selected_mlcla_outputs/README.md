# Selected MLCLA-Net Outputs

This folder contains selected compact outputs from the **final harmonized MLCLA-Net analysis** reported in the manuscript and Supplementary Materials.

These files summarize the authoritative final network composition, primary MLCLA run, prespecified interlayer-coupling sensitivity analysis, cross-disease community-qualification result, and frozen set of 150 genuine three-layer shared genes.

They are intended for transparent verification of reported results and should not be confused with historical MLCLA outputs generated before the harmonized supra-network correction.

## Files

- `final_supra_network_summary.csv`  
  Final three-layer network composition, including layer-specific node/edge counts and genuine interlayer identity links.

- `MLCLA_primary_run_summary.csv`  
  Final primary MLCLA configuration and best-run performance statistics for λ = 0.10.

- `MLCLA_lambda_sensitivity_summary.csv`  
  Prespecified sensitivity results for λ = 0.10, 0.25, 0.50, and 1.00.

- `genuine_three_layer_shared_genes_150.csv`  
  Frozen set of 150 genes genuinely represented in the COPD gene, cross-regulatory, and LUAD gene layers.

- `qualifying_community_summary.csv`  
  Prespecified qualifying-community rule and final result across all tested λ settings.

## Important scope note

This folder intentionally does **not** contain a reconstructed or fabricated full partition file or iteration-by-iteration convergence history.

Those outputs should be added only if they are recovered or regenerated directly from the audited final MLCLA implementation and harmonized input network. Manuscript-level summary values are not sufficient to recreate those files faithfully.

## Final interpretation

A qualifying cross-disease MLCLA community was defined as a community containing node-layer objects from all three biological layers and at least five genes genuinely represented across all three layers.

No qualifying MLCLA community was identified at λ = 0.10, 0.25, 0.50, or 1.00.

Accordingly, downstream biological interpretation in the final manuscript is based on the frozen set of 150 genuine three-layer shared genes rather than on historical retained-community labels.
