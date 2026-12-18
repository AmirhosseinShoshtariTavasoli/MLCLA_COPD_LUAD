# Step05C — external mRNA edge replication

## Goal and scope

The Step05B COPD graph-level pilot did not exceed the predefined
randomized null statistic. That does not prove a lack of biological
structure. Test independently measured external mRNA associations before
choosing any final network. The LUAD graph-level pilot was promising,
but the 19 permutations were insufficient for confirmatory inference.
No graph-level p-values from Step05B are used to select edges.

## Input and fixed testing family

Pin exact Step04F, Step05A, Step05B review ZIPs and report digests,
verify local manifests, independently check each processed matrix and
candidate/stability file against the corresponding public hashes.
Reconcile candidate source indices, signed rho, three rule masks and
stability counts with their parent candidate arrays and reviewed counts.
Primary mRNA edge family per disease consists of the already selected
Step05A primary-rule gene-gene edges with at least 12 of 20 Step05B
full reselections. Positive and negative signs both belong to the same
multiplicity family within each disease; positive is the primary
network sign, negative is the separate sensitivity sign. Expected
family sizes: COPD 45,291; LUAD 45,369. The >=16/20 subset is nested;
adjusted q-values are inherited, not recomputed on that subset.
These operational thresholds are frozen before examining external
correlations, but are not a formal stability-selection error-control
procedure. The discovery and external cohorts must be independent
for external inference to be valid.

## External evidence

Use Step04F eligible protein-coding canonical HGNC rows and disease
subjects only: GSE76925 COPD cases (111), GSE57148 cases (95), GSE32863
LUAD tumors (57). No normal/control pooling. One subject column per
previously reconciled participant. Both endpoints must be eligible;
report canonical presence separately. No additional feature re-ranking
or external reciprocal top-k requirement. The hypothesis family is fixed
from discovery, and all missing hypotheses remain in the denominator.
No independent external paired miRNA/mRNA dataset is available in these
inputs. Do not equate gene-gene replication with miRNA regulation.

## Conditional permutation procedure

For each covered pair calculate Spearman rho from average ranks in the
primary external subjects; round to 12 decimals (including null rho).
The expected direction is fixed by the discovery sign. Require observed
directional rho >= 0.30 as an effect-size screen. Subject exchangeability
under the null of independence gives the conditional null distribution
of the statistic given both marginal rank vectors. Sort each centered
rank vector by value and group rows by its exact sorted rank pattern.
Two pairs with the same unordered pattern pair have the same conditional
permutation distribution, including ties. Reuse a cohort-specific shared
sequence of randomly sampled uniform subject permutations for those
patterns. Using common random permutations induces dependence across
tests; it does not change the marginal randomization null.

Draw 19,999 permutations per pattern pair (with replacement from possible
permutations; multiple identical draws are allowed). Prefix of 499 is used
for computational screening: if (1+prefix directional exceedances)/500
>0.02, skip the rest and assign p=1. Otherwise use all 19,999 draws,
including the prefix, to compute p=(1+directional exceedances)/20,000.
A positive-tail exceedance is null rho >= observed rho; a negative-tail
exceedance is null rho <= observed rho. The fixed effect and pilot screens
only increase the hypothetical full-B p-value to one for discarded tests;
therefore they do not create an anticonservative shortcut. Missing or
ineligible edges also get p=1. These assigned ones indicate insufficient
evidence for the chosen criterion, not literally measured p-values of one.
Report measured rho and coverage even for screened-out edges. The test
targets independence and uses a preselected direction; do not claim a
general proof of population effect direction or causality from it.

The calculation is conditional on valid exchangeability of independent
subjects. It does not adjust for batch, demographics, smoking, composition,
or other clinical covariates; overlapping subjects or dependence would
undermine inference. The magnitude requirement is a descriptive gate,
not an inferential test of a population rho exceeding 0.30.

## Multiplicity and required cohort concordance

COPD: for a given edge, take maximum of its two external p-values. This
intersection-union test is conservative under the union null that at least
one cohort is independent, provided each marginal p-value is valid.
It requires both cohorts' effect gates and full permutation tests.
LUAD: use GSE32863 p-value. Apply BY correction to the complete fixed
family per disease, separately from the other disease; report BH as
exploratory because edge hypotheses share genes and subjects. Primary
external support requires q_BY <=0.05 and the direction/effect/full-test
gates in all required cohorts. Apply no independent correction to nested
80% stability subsets or sign subsets; they inherit the family q-values.
With B=19,999 the smallest full Monte Carlo p-value is 0.00005; discrete
resolution and BY may limit power. Do not relax the thresholds after
seeing results. A missing or nonreplicated pair is not evidence of
biological absence. No final network is selected in Step05C.

References:
- Phipson B, Smyth GK. Stat Appl Genet Mol Biol. 2010;9:Article39.
  DOI: 10.2202/1544-6115.1585.
- Benjamini Y, Yekutieli D. Ann Stat. 2001;29:1165-1188.
  DOI: 10.1214/aos/1013699998.

## Outputs

Review ZIP reports aggregates by disease, cohort, sign and stability
subset. Individual cohort rows report coverage, directional agreement,
effect screen, full tests and nominal p counts (not FDR conclusions).
Joint-required-cohorts rows report BH and BY counts. NPZ artifacts hold
discovery molecular IDs, candidate source indices/digests, signed rho,
count, and per-cohort measurement/eligibility, rho, effect gate, pilot p,
full-test flag, exceedance count and assigned p, plus joint p/q/support.
All edge-level outputs stay in LOCAL_ONLY. No clinical prediction,
cross-modal inference, community detection or algorithm comparison.
Tests include exact enumeration of a small tied-rank permutation null,
FDR comparison against SciPy, screening/coverage, lineage checks and a
synthetic end-to-end fixture. They do not test the actual external data.
