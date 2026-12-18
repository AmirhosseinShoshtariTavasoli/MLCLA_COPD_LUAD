# Functional interpretation of frozen cross-disease core modules

## Scope and fixed hypotheses

Analyze the four previously selected core modules (12:50, 28:66, 34:39,
64:39; 194 distinct HGNC identities) only. All passed the original
degree-stratified structural correspondence test and the additional
degree/component-size sensitivity. Do not select or redefine modules
based on pathway findings. This step is **exploratory functional
annotation**, not independent patient-level replication or proof of a
disease mechanism.

## Annotation sources and identifier coverage

Use MSigDB Human release 2025.1.Hs, the Hallmark H collection and C2
canonical pathways Reactome subcollection (Reactome 92, as documented
in MSigDB release notes). Use Entrez-ID GMT representation to avoid
uncontrolled aliases. Official release directory:
https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2025.1.Hs/
Release notes:
https://docs.gsea-msigdb.org/MSigDB/Release_Notes/MSigDB_2025.1.Hs/

Record acquisition URL, exact file bytes/hash and manual vs downloaded
provenance. Do not redistribute raw gene-set libraries in the package.
Use the exact original Step04E HGNC approved reference with pinned
SHA-256. Require one HGNC gene to one valid decimal Entrez ID and no
other approved HGNC record claiming that Entrez ID. Drop ambiguous,
missing and invalid mappings from both foreground and denominator.
Do not map aliases or force unsupported matches. Report coverage by
module and background. Keep genes with mapped Entrez IDs but absent
from either GMT in the eligible background as nonmembers.

## Background and statistical test

The background is the 1,596 shared incident genes in the primary
positive_60 graph, restricted only to unique Entrez mappings.
This is a graph-conditional background, not the human genome and not
the entire measured transcriptome. Test every Hallmark and Reactome
pathway with 10–300 members in the mapped background, fixed before
inspecting observed overlaps. Retain all zero-overlap tests.

Primary functional annotation statistic: conditional exact tail of
the sum of independent hypergeometric random variables over the
previously frozen joint degree and intralayer component-size strata.
For stratum s, N_s = mapped eligible background size, K_s = eligible
pathway size, n_s = observed mapped core size. Under this matched
random gene-set reference H_s ~ Hypergeom(N_s,K_s,n_s).
Obtain the sum distribution by convolution of normalized PMFs.
The upper-tail probability is P(sum_s H_s >= observed total overlap).
This preserves each module's observed stratum counts under the
gene-set sampling reference. Report observed/expected and the ordinary
unstratified hypergeometric tail as a descriptive comparator.
The test does not preserve exact network topology or coexpression;
it does not calibrate the full module-selection procedure against
functional gene-set clustering. Hence annotation remains exploratory.

Control multiplicity by Benjamini–Yekutieli correction across the
complete four-module × pooled eligible Hallmark/Reactome family.
BY q <= 0.05 is the reporting criterion; BH q values are secondary
descriptive values. Do not change the correction, pathway size limits,
source libraries or background to obtain significance. Report zero
results where applicable. Overlapping pathways can remain redundant.
Do not equate annotation of gene sets with activation/inhibition,
causality, diagnosis, prognosis or prediction.

## Files

Review archive has aggregate pathway test table, complete pathway
eligibility inventory, mapping coverage, BY-significant results, frozen
configuration and provenance. Individual matched genes, core symbols,
background mapping and overlap gene lists are retained LOCAL_ONLY.
Earlier graph and reference artifacts remain unchanged.
