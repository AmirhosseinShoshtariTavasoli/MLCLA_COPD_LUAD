# Limited Phase II extension: increase evidence and biological contribution

Keep the Phase II master manuscript, repository release and the four
previously frozen molecular cores intact. The sequence below is designed
to answer specific reviewer concerns rather than accumulate analyses.
All future stages after 09A require source audit before computation and
a locked protocol before checking gene/module effects.

## Step09A — now provided
Conventional independent Leiden/Louvain partition intersections,
two correspondence null calibrations, stricter graph recurrence, and
comparative held-out module coherence. Review results first. If simpler
methods explain the original findings, report that rather than trying
ever more optimizers.

## Step09B — biological source and metadata audit (next)
Goal: test disease-related reorganization of the same four cores, not
rediscover modules or screen genes. Previous non-disease comparison is
exploratory; measured patterns guide hypotheses but are not independent
validation. Candidate accessions (metadata-only nomination; none selected
until audit):
* COPD: GSE47460, LTRC lung tissue, deposited as 220 COPD, 108 controls
  and 254 ILD among 582 subjects. Audit platform-specific matrices,
  technical replicate IDs, groups, batch, donor overlap, smoking,
  age, sex, and possible overlaps with all prior datasets. Exclude ILD
  from disease/control analysis; use it only if a later separate
  prespecified comparator is scientifically justified. Do not pool
  platforms or treat technical replicates as subjects.
  Source: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE47460
* LUAD: GSE10072, smoking-characterized lung adenocarcinoma and
  noninvolved lung, with reported paired specimens; audit exact
  donor pair codes, histology, smoking and usable module coverage,
  avoid reliance on study abstract sample counts.
  Source: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE10072
* GSE75037 (83 reported matched LUAD and adjacent nonmalignant
  pairs) is a backup candidate, not an automatic extra analysis.
  Audit source overlap with GSE32863 and TCGA before any independence
  claim. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE75037

Gate candidate cohorts by tissue, diagnosis, source independence,
verified participant/pair IDs, sample size, covariate overlap,
platform/normalization and >=80% frozen-core measurable gene coverage.
Any uncertain provenance or pair membership requires review before
use. A cohort may be supportive rather than independent if overlap
cannot be ruled out. No sample-level data should be uploaded.

## Step09C — fixed-module disease-control differential coherence
Previously observed patterns requiring new evidence:
* M28: higher COPD ECM/remodeling coherence;
* M34: higher LUAD immune-core coherence;
* M64: greater coherence in non-disease groups in both studies;
* M12: test without a directional claim.
All four modules in both diseases must be reported, including negative
or conflicting results. No selection by effect or p-value. Candidate
primary statistic is the difference of within-group mean signed
Spearman correlations on the same measurable original core genes.
Use donor-level uncertainty (paired bootstrap of complete verified
pairs for paired tumor/normal data; stratified independent donor
bootstrap for independent groups), re-estimating within-group ranks
each resample. Lock the exact inferential method, eligible groups,
minimum valid draws, resampling count, multiplicity family and
coverage rule after metadata-only audit and before effect evaluation.
Report effect estimate, bootstrap uncertainty and adjusted evidence;
avoid unrestricted label permutations where pairing, confounding
or distributional differences violate exchangeability. A label-swap
test addresses exchangeability of paired labels, not automatically
the isolated null of equal correlation. Use covariate-aware sensitivity
only where overlap and sample sizes support it, and disclose residual
confounding. Previously used held-out cohorts and independent future
accessions have distinct roles. New result may show no evidence of
disease-related change; do not overstate specificity.

## Step09D — cell-type localization and composition sensitivity
Candidate independent lung single-cell atlases:
* GSE136831 (IPF Cell Atlas; includes COPD, control and IPF lung).
  Source: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE136831
* GSE131907 (LUAD single-cell; 44 patients, multiple specimen types).
  Source: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE131907

Audit released count/annotation matrix versions, donor identifiers,
diagnoses, cell-type definitions, tissue sites, availability, and
donor-level sample sizes first. Restrict to comparable primary lung
and non-disease lung specimens; exclude metastases/other organs,
and noncomparable diseases. These files can be large. Do not download
until the audit establishes a viable donor-level design.

Use donor-by-cell-type pseudobulk signatures or validated reference
cell-type profiles to evaluate localization of the **four frozen
modules**. Test enrichment relative to a measurable background and
account for gene detectability where relevant; use a fixed multiplicity
family. No cells-as-independent-replicates, no new gene ranking from
the held-out samples, no redefinition of cores, no causal claims.
If adequately supported, assess sensitivity of bulk coherence to
estimated major cell fractions using a suitable independent reference,
with rank checks, no outcome-based reference choice, and caveats for
marker circularity/composition estimates. Distinguish cell-type
localization from compositional confounding and cell-intrinsic changes.
If sample counts are insufficient, stop at descriptive localization
or defer this stage rather than manufacture mechanistic claims.

## Stop, interpret and rewrite
Stop after these specific reviewer questions are answered, whether
positive or negative. Retain all frozen Phase II results. The new
manuscript contribution can emphasize reproducible molecular
organization and disease-context modulation only if supported.
Statements of COPD-to-LUAD progression, therapeutic targets,
causation, clinical prediction and adaptive-optimizer superiority
remain unsupported. Only then update title, manuscript, figures,
supplementary information, bibliography (35–49 total references)
and a new repository release; do not replace the prior archive.
