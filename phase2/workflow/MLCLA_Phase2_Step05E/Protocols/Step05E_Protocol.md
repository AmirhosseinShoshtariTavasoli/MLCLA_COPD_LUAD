# Step05E: archived target-evidence format audit

## Motivation and scope
Step05D returned positive mRNA backbones with 2465 COPD and 9502 LUAD
edges and 1596 shared incident HGNC identifiers. Its archived source
returned 179 COPD and 99 LUAD compatible stable negative crossmodal
candidate edges, but zero exact functional reporter-assay matches with a
recognized PMID. The earlier parser accepts positive integer PMID
tokens but excludes integer-valued decimal representations. Test this
possible data-serialization issue without assuming it caused the zeros.

## Reproducibility
Pin the exact reviewed Step05D ZIP and its executed Fix1 script. Verify
the earlier A/B/C/F artifacts using their existing independent hashes and
recompute the backbone from the recorded external replication tests and
the crossmodal candidate family from the discovery/stability arrays.
Require exact agreement with Step05D topology, shared identifiers and
all eight old crossmodal evidence summary rows. Recover Step04A and
reference paths via the verified Step04E path; require the three exact
reference hashes and the exact database SHA-256 from the successful
Step05D run, before and after scanning. Check the original source row,
mapping, support and top experiment counts. No source modification.

## PMID diagnostic
For every human-human record, preserve the original parser result and
compare with a parser using the same token separators and allowing a
positive integer token followed by a literal decimal point and one or
more zeros. Keep original identifiers; no float rounding, exponent
conversion, arbitrary substring extraction or new assay rule.
No change to the human-species, mature/precursor, HGNC/Entrez, reporter
assay or exact Functional MTI conditions. Summarize PMID formats and old
and corrected strict-context rows globally, after canonical mapping, and
within candidate matches by disease/sign. Rows can contribute to both
disease groups if they match both candidate sets. Candidate-level
counts deduplicate by disease/canonical miRNA/gene pair. Preserve raw
PMID fields and both parsed forms locally for auditing. A zero still
means no matches under the specified rules, not proof of no interactions.
Do not classify unrecognized numeric or text formats as valid IDs.

## Same-tier membership
Report both candidate edges incident to the matching stability-tier
positive backbone and distinct genes incident to those edges; for
strict evidence also count its incident edges and distinct genes.
The 16/20 crossmodal tier now uses the 16/20 mRNA backbone instead of
the 12/20 backbone. Recalculate mature-to-precursor locus coverage
without conflating LUAD precursor expression with a mature arm.
No enrichment, community detection, coupling, regulatory validation
or source release verification is performed.

Public review ZIP has only aggregate diagnostics and file hashes.
Individual target records, edges and source machine paths remain local.
A successful audit does not make the archive version known; a later
biological interpretation must either establish source release or
treat the archived evidence as explicitly provisional.
