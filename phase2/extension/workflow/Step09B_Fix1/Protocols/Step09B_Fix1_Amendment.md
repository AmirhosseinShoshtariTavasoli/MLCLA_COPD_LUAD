# Step09B Fix1: source/schema amendment, before any effects

Original audit (SHA256 a48c9e0bd219f0d4d08237cdf09144ee920fc7b9c17cac5a6f829e75676433cd)
was partial. All fourteen public report digests verified. The original
script and reports are preserved; all five originally acquired reference
files are pinned to the original public report and checked byte-for-byte.

## Repair and candidate decisions (not outcome-driven)
1. GPL14550's documented platform-only SOFT uses GENE for Entrez Gene ID.
   The original parser only accepted other named Entrez columns. Repair
   is limited to GPL14550 and requires the actual SOFT field description
   to identify Entrez Gene ID. Still require unique explicit identifier
   and unique HGNC mapping; do not use symbol-only mapping or guess IDs.
   Source: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL14550
   The actual original private exception was not inspected; this is a
   source-verified likely cause and the repaired execution must confirm it.
2. GPL6480 had 75 COPD, 17 controls, 61 other arrays, and passed all core
   coverage gates; below the minimum 25 comparator observations.
   Reproduce the original aggregate and retain as descriptive candidate.
3. GSE10072 tumor samples use source "Adenocarcinoma of the Lung".
   Correct this exact label, still requiring a valid tumor title and
   concordant candidate pair code and other metadata. The previous array
   coverage upper bounds for M12/M28/M34/M64 are 36/50, 59/66, 32/39,
   19/39. M12 and M64 cannot meet 80% even with corrected labels.
   Preserve as audit-only for four-core primary inference.
   Source: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM254625
4. The originally nominated backup GSE75037 is NOT used because the
   original study's 83 paired LUAD samples originated in the British
   Columbia EDRN/Canary collection, and the previous GSE32863 source
   was also collected within the EDRN/Canary program in Vancouver.
   Actual donor overlap is unknown, but we will avoid this potential
   dependency rather than count it as an independent cohort.
   Sources: DOI 10.1101/gr.132662.111; PMID 27354471;
   https://pmc.ncbi.nlm.nih.gov/articles/PMC3396362/
   https://pmc.ncbi.nlm.nih.gov/articles/PMC5492382/
5. Nominate GSE43458 (GPL6244) before any outcome evaluation:
   80 LUAD tumors (40 never-smokers, 40 smokers) and 30 normal lung
   samples reported as matched to never-smoker tumors.
   Audit only the 30 candidate pairs using the matching number in
   titles and concordant metadata tissue, histology, and smoking status.
   Check exact GSM overlap with the previous datasets. Restriction to
   never-smokers reduces smoking differences within this comparison;
   it also limits generalizability. Tumor-adjacent tissue is not lung
   from unrelated healthy donors. Explicit donor crosswalk remains to
   be confirmed or qualified; sample title numbering is not independent
   identification. Additional 40 smoker tumors are excluded from this
   planned paired contrast. No effect or p-value has been inspected.
   Source: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE43458
   https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1062765
   https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1062805
   GPL6244 GEO standard annotation is preferred. If unavailable, its
   platform-only SOFT documented multipart gene_assignment is parsed
   conservatively (only exact five-field records containing numeric
   Entrez ID at field 5; reject incomplete/ambiguous mappings).
   https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL6244

## Output and stopping rule
Minimum group size/pairs 25, common module coverage >=80%, frozen core
membership and HGNC remain unchanged. Exact all-array coverage is replayed
for the two completed prior platform cohorts. Metadata-only audit, not a
statistical test. No pool of platforms or selection by effect. Review
eligible cohort pairings, coverage, confounder availability, source
independence and design before freezing 09C. If no eligible cohort is
obtained, stop for review rather than lower the threshold.
Local source files are cached in original References; new downloads add
files there but old hash-verified files are not changed. Outputs live in a
new Stage09B_Fix1 run directory; prior results are not overwritten.
