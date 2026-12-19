# Step09D — Module interpretation and influence audit

Follow-up to the frozen Step09C analysis. All four modules and both primary
cohort contrasts are retained; there is no new gene/module/cohort selection
based on the three significant Step09C tests. No additional p-values, pathway
enrichment tests, disease-by-cohort interaction tests, or clinical predictions.

1. Verify and replay all eight primary and eight COPD sensitivity estimates,
   all 9,999 and 4,999 saved aggregate bootstrap draws and Holm decisions
   against the pinned Step09C reports. Verify Step07A and Step09B Fix1 inputs
   and tested gene sets, preserve groups/pairs and original memberships.
2. Re-estimate all eight effects using the exact intersection of genes measured
   in both cohorts for each module (M12 40, M28 56, M34 32, M64 35).
   This is a fixed, descriptive coverage sensitivity, not a new inference
   family. Use 4,999 subject/pair bootstrap draws in each cohort, seeds
   2026121908 and 2026121909. Same ranking, resampling, invalid-draw and
   basic/percentile interval rules as Step09C; no new p-values. No pooling.
3. In each original and common-gene module, for each gene i, compute mean
   signed within-module Spearman correlation with all other measured genes.
   Disease minus control is d_i, and the module change equals mean(d_i).
   The additive contribution is d_i/k for k genes, not an independent effect
   size. Rank by |d_i| (ties by canonical identifier) and report all genes;
   also decompose the same-subset unadjusted and covariate-adjusted COPD
   results. No individual-gene significance, causal driver, drug target, or
   expression direction claim. The five largest absolute contributions'
   fraction is descriptive and includes overlapping pairwise information.
4. Calculate exact leave-one-gene-out change: (k*mean(d)-2*d_i)/(k-2).
   Summarize min/max and sign retention for every module and analysis.
   Recalculate primary observed changes after individually excluding each
   candidate COPD tissue label or each matched LUAD pair, reranking within
   groups. Report aggregate ranges, max absolute change, and sign retention
   only; no sample identifiers or individual-level values. Deletion is an
   influence diagnostic, not validation or evidence of statistical significance.
5. Link all measured module gene contributions to previous BY-supported
   pathway memberships (Step07A). Retain previous q-values unchanged.
   Report the descriptive mean contribution among covered pathway members;
   absence of BY-supported terms in M12/M64 is retained. Overlapping pathways
   share genes. Do not assign pathway q-values to individual genes. No new
   annotation database, new enrichment, or post hoc selected tests.

The complete reported gene tables contain only aggregate molecular statistics
and public gene identifiers. No sample identifiers, raw expression, sample
metadata or membership exported. Bootstrap summaries retained in LOCAL_ONLY.
All findings remain conditional on candidate unit independence and pairing.
Same-platform/assayed-gene sensitivity cannot exclude smoking, cell composition,
technical, or cohort-design confounding; COPD and LUAD contrasts are not
directly comparable as a disease-by-cohort interaction. This step is an
interpretation and robustness audit using the same cohorts, not independent
biological replication. Retain all null and contrary findings, and do not
publish without review.
