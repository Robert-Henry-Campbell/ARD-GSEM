# Methods: genetic factor structure of age-related disease, estimated outside UK Biobank

**Question.** Does genetic liability to common age-related diseases share a general factor and
domain factors when these are estimated from genome-wide association studies (GWAS) that contain no
UK Biobank participants? Which variants act through the factors, and do polygenic scores for the
factors predict age-related disease in UK Biobank? The analysis is planned. The candidate diseases,
the entry rule, the candidate models and the model-selection rule below were written down before
any genetic covariance matrix of the candidates was estimated. Pilot analyses of four diseases
(atrial fibrillation, ischaemic heart disease, type 2 diabetes and gout) in FinnGen and MVP
preceded these rules and are reported as pilots. The FinnGen and MVP data are assembled, and the
All of Us data, requested on 9 December 2026, were received on 15 December 2026 and checked;
nothing from the genetic covariance matrix onwards has been run.

## Data

**Candidate diseases.** Age-related diseases are the causes of the Global Burden of Disease (GBD)
hierarchy whose incidence rises monotonically with age: a Mann–Kendall trend test significant after
Benjamini–Hochberg correction (*q* < 0.05) and in at least 95% of the countries tested. The list
was built earlier in this project from GBD estimates and holds 123 causes; 106 have an ICD-10 code
list in GBD and map to 103 units, and the 17 without one were not reviewed. Each unit was reviewed
on two questions: whether a FinnGen disease endpoint matches it, and whether it is a single disease
of ageing. Forty-nine units were retained, which gives 49 candidate diseases, one indicator per
disease. Fifty-four were not: 3 are subtypes represented by another indicator, 14 are infections,
symptoms or consequences of care, 11 mix unrelated diseases, 20 have no adequate endpoint and 6 had
been matched to the wrong condition. Every candidate is therefore a named cause of the list. The 11
mixed units are catch-all causes and the unnamed remainders of broader groups, and no disease was
taken from inside them.

**Cohorts.**

| Cohort | Population group and its definition | Participants | GWAS | Candidates covered |
|---|---|---|---|---|
| FinnGen, release 12 | Finnish biobank participants | 500,348 | REGENIE; endpoints from national health registers; controls exclude people with related diagnoses | 49 |
| Million Veteran Program (MVP), published analysis (Verma et al. 2024) | European group by genetically inferred ancestry | up to 451,195 | SAIGE, adjusted for age, sex and 10 principal components; phecodes, with cases having two or more codes and controls none | 43 |
| All of Us, release 8, All by All resource | European genetic-ancestry group | up to 176,523 per phenotype | Log odds ratios with standard errors; phecodeX; sex-specific phenotypes in the affected sex; GWAS software and covariates to be confirmed | 47 |
| UK Biobank (held out) | White British genetic-ancestry group, about 333,000; South Asian (8,764) and Black (7,033) participants by self-reported ethnic background | | Used only after the model is frozen: Pan-UK Biobank European GWAS to replicate the structure; individual-level data to evaluate the scores | |

**Phenotype matching.** FinnGen endpoints define the indicators. A phenotype in another cohort is
matched by the overlap of ICD-10 code sets (intersection over union, each code weighted by the
number of UK Biobank participants who carry it), the criterion FinnGen used to pair its endpoints
with MVP phecodes. For MVP, FinnGen's published pairs are used for 31 candidates. For the other 18
the phecode with the largest overlap was accepted if the overlap was at least 0.5 and it named the
same disease: 12 were matched (9 with overlap of at least 0.8, 3 between 0.5 and 0.8). Six have no
MVP phenotype: knee and hip osteoarthritis, low back pain, dementia, and uterine and ovarian
cancer. For All of Us, 47 candidates were matched to a phecodeX code by the same rule (33 with
overlap of at least 0.8, 14 between 0.5 and 0.8), and all 47 codes are in All of Us's list of
analysed phenotypes; knee and hip osteoarthritis have no phecodeX code of their own. All matches
were fixed from the code sets before any GWAS of the matched phenotypes was examined.

**Variants.** The variant set is FinnGen's, restricted to minor-allele frequency of at least 0.5%
(about 11.0 million variants, GRCh38). MVP variants with imputation *r*² of at least 0.6 were
matched to FinnGen's by position and alleles (exact match, then alleles swapped, then the other
strand for single-nucleotide variants), and effects were expressed as log odds ratios for FinnGen's
alternate allele. MVP publishes odds ratios, 95% confidence intervals and *P* values, each to four
significant digits, but no standard errors. Following FinnGen's treatment of MVP, standard errors
were recomputed from the effect and its *P* value; where a *P* value had underflowed to zero, the
standard error was taken from the confidence interval. Variants whose allele frequency differed
from FinnGen's by more than 0.2 were removed (0.13%). The All of Us files hold 12.5 million variants on GRCh38 with
minor-allele frequency of at least 0.5%, with published standard errors; they are matched to
FinnGen's variants in the same way.

**Sample sizes.** Effective sample size is *N*eff = 4 / (1/*n*cases + 1/*n*controls), summed over
cohorts: each disease's meta-analysed GWAS has one *N*eff. Over the three cohorts its median across the
49 candidates is 118,716 (interquartile range 42,748 to 273,813; range 12,418 to 756,552). Forty-three
candidates have a phenotype in all three cohorts, four in two and two in FinnGen alone.
Sample sizes were not set by a power calculation: every matched cohort is used.

**Ethics and population groups.** Discovery uses published or aggregate GWAS summary statistics
only; each cohort obtained its own ethical approval and informed consent. UK Biobank has Research
Tissue Bank approval from the North West Multi-centre Research Ethics Committee (21/NW/0157), all
participants gave written informed consent, and its data are used under application 15181.
Population groups are those each cohort defined, as given in the table. Sex is as recorded by each
cohort. Six candidates are limited to one sex and are analysed in that sex in every cohort: benign
prostatic hyperplasia and prostate cancer in men; breast cancer, genital prolapse, uterine cancer
and ovarian cancer in women. All other GWAS combine the sexes. No sex-stratified analysis is
planned, because the cohorts release one GWAS per disease.

## Design

Discovery uses FinnGen, MVP and All of Us only. The factor structure is explored on the genetic
covariance matrix of the odd chromosomes and confirmed on that of the even chromosomes, and the
chosen model is frozen before anything is computed in UK Biobank. The frozen model is refitted in
each cohort alone as a consistency check; these refits share participants with discovery, so they
are not replications. Replication is in UK Biobank alone: the frozen model is refitted to Pan-UK
Biobank GWAS, and polygenic scores are evaluated in UK Biobank individual-level data. Every factor
of the frozen model is reported, whatever the replication shows. No UK Biobank genetic data or
result informs any choice made before the model is frozen. The factor GWAS uses the discovery
data. The unit of analysis is the disease GWAS for the structure, the variant for the factor GWAS
and the participant for the evaluation.

The cohorts' shares differ between diseases (FinnGen supplies 12% to 100% of a disease's effective
sample size before All of Us is added; All of Us adds a median 11%), and 17 of the 49 candidates are cancers whose FinnGen
controls exclude all cancers. Differences between cohorts in case definition, controls and linkage
disequilibrium could therefore appear as shared structure; this is a limitation of the design.

## Statistical analysis

**Meta-analysis.** For each disease the cohorts are combined at each variant by fixed-effect
inverse-variance-weighted meta-analysis of log odds ratios, with Cochran's *Q* for heterogeneity. A
variant reported by one cohort keeps that cohort's estimate. Before pooling, the MVP and All of Us
GWAS of each disease are compared with FinnGen's GWAS of the same disease by bivariate LD-score
regression; a cohort's GWAS is left out of that disease's meta-analysis if its genetic correlation
with FinnGen's is confidently below 0.8 (upper 95% confidence limit below 0.8). FinnGen is the
reference because its endpoint defines every indicator.

**Genetic covariance.** Heritabilities and genetic covariances are estimated by multivariable
LD-score regression in Genomic SEM, with 1000 Genomes European LD scores at HapMap3 variants. Each
GWAS enters with its summed *N*eff and a sample prevalence of 0.5; the pooled case fraction of its
cohorts serves as the population prevalence for the liability scale. Standardized loadings and
model fit do not depend on that prevalence.

**Which diseases enter.** A candidate enters LD-score regression if its summed *N*eff is at least
5,000, below which LD-score regression gives very noisy results by its authors' rule of thumb; all
49 meet it. The heritability *Z* threshold is then the lowest of 4, 5, 6, 7, 8 and 10 at which, on
the odd-chromosome matrix, the retained diseases give a positive-definite matrix without smoothing
of more than 0.025, every candidate model converges with no residual variance on its bound, and at
most 43 indicators remain. Forty-three is the most traits for which Genomic SEM's block jackknife
stays below 1,000 blocks. Where two retained diseases have a genetic correlation above 0.9, only
one is kept: the one with the stronger age trend in the GBD list (larger Mann–Kendall τ) or, if the
τ are equal, the one with the larger *N*eff; pairs are resolved from the highest correlation down.

**Factor structure.** The number of factors is set by parallel analysis on the standardized
odd-chromosome matrix, the rule of Genomic SEM's paLDSC: the number of leading eigenvalues that
exceed the 95th percentile of those of 500 null matrices, which keep the heritabilities, set the
genetic covariances to zero and add sampling error drawn from the matrix's sampling covariance. In
the exploratory factor analysis (promax rotation) a disease joins the general factor at a
one-factor loading of at least 0.30, and a domain factor at a loading of at least 0.40 that is at
least 1.3 times its next largest; a domain needs at least three diseases. Four models are fitted to
the same indicators, the diseases of the general factor, on the even-chromosome matrix by
diagonally weighted least squares (maximum likelihood as a sensitivity analysis): one common factor,
correlated factors, hierarchical and bifactor. In the correlated-factors and hierarchical models a
disease that the exploratory analysis did not assign to a domain loads on the domain where its
exploratory loading is largest; in the bifactor model it loads on the general factor only. A model
is admissible if every factor has at least three indicators, no residual variance sits on its bound
and no standardized loading exceeds 1. The simplest admissible model with acceptable fit
(comparative fit index of at least 0.90, standardized root mean square residual of at most 0.10) is
taken; a more complex model replaces it only for a significant χ² difference (*P* < 0.05) and a gain
in comparative fit index of at least 0.01. The chosen model is refitted on the full-genome matrix
and frozen.

**Factor GWAS.** With the measurement model fixed, each variant's effects on the factors are
estimated by a closed-form weighted least-squares estimator with standard errors from the
LD-score-regression intercept matrix, and heterogeneity across indicators is tested with *Q*SNP.
The estimator is used only if, on 22,000 variants of the frozen model, it agrees with Genomic SEM's
multivariate GWAS (slope of estimates 1.00 ± 0.02, correlation of *z* statistics above 0.999, the
same variants reaching *Q*SNP *P* < 5 × 10⁻⁸). Genome-wide significance is *P* < 5 × 10⁻⁸. Tests are
two-sided.

**Evaluation.** Factor scores, with LDpred2-auto as the primary score, will be tested against the
number of GBD age-related causes a participant has (negative binomial regression adjusted for age,
age squared, sex, genotyping array and 10 principal components), against each indicator disease,
against age-related diseases that were not indicators, and against new diagnoses after baseline
and all-cause mortality (Cox regression), with injuries as a negative control. The outcome
definitions and the sensitivity analyses will be fixed before any score is computed.

## Decisions

- **Discovery outside UK Biobank.** Holding UK Biobank out leaves about 333,000 European-ancestry
  participants, with the South Asian and Black samples, for evaluation, with no overlap between
  discovery and target. UK Biobank enters only to replicate and evaluate the frozen model.
- **One indicator per disease,** defined by GBD cause, so that no two indicators are codes for the
  same disease.
- **Named causes only.** A disease is a candidate only if it is itself a named cause of the
  age-related list. Conditions that GBD treats as risk factors or impairments rather than causes
  (hypertension, heart failure, obesity, lipid disorders and osteoporosis) are therefore not
  candidates, and neither is any disease inside a catch-all cause or the unnamed remainder of a
  broader group, since taking some of them would add a selection rule that the list does not state.
- **European-ancestry cohorts only, combined by us.** FinnGen publishes a meta-analysis of FinnGen
  with MVP, but it includes MVP's African- and Hispanic-ancestry groups (a median 11% of the
  effective sample, up to 25%), and LD-score regression assumes one ancestry. In the pilot the
  published version gave the same genetic correlations (largest difference 0.007) and heritabilities
  7 to 19% lower. It is kept as a sensitivity analysis.
- **MVP's published analysis for every MVP phenotype.** MVP analysed its data twice. FinnGen's files
  hold the earlier analysis, which grouped participants by self-report harmonized with genetics and
  analysed no sex-specific phenotype. The published analysis groups by genetically inferred
  ancestry and analyses sex-specific phenotypes in the affected sex. Its European sample is 1 to 2%
  smaller. The two agree: for chronic obstructive pulmonary disease, effects at significant
  variants correlate 0.9955.
- **MVP phenotypes matched by us for 12 diseases.** FinnGen's own pairs score 0.34 to 1.00 on our
  overlap measure (median 0.99), so the threshold of 0.5 is no looser than what FinnGen published.
  The 12 add 1.29 million to the summed *N*eff and leave 6 candidates without MVP.
- **Female-only MVP phenotype for breast cancer.** FinnGen paired its female-only endpoint with a
  both-sex MVP phenotype, the only form the earlier MVP analysis had. The female-only form of the
  same phecode is used here, at a cost of about 2,700 of 98,000 in *N*eff.
- **Sex-specific diseases kept as ordinary indicators.** Six candidates are limited to one sex.
  They stay in the one model for three reasons. LD-score regression estimates a genetic covariance
  from autosomal variant effects and needs neither shared participants nor the same sex. A factor
  needs three indicators, and men have two sex-specific candidates and women two well-powered ones,
  so sex-specific factors are not identified. Dropping the six would remove prostate and breast
  cancer, among the best-powered cancers. As a consequence, the correlations of these six with
  other diseases are cross-sex quantities. The model is refitted without them as a sensitivity
  analysis, and residual correlations within each sex are reported.
- **No correction for FinnGen's control definition.** FinnGen removes people with related diagnoses
  from an endpoint's controls (a median 20% of non-cases; 42% for atrial fibrillation), which raises
  genetic correlations within disease chapters. Combining with MVP removed more than half of the
  inflation in the pilot, and a correction changed the combined signal by less than 1%. Domains
  that rest on indicators without MVP are reported with this caveat.
- **FinnGen release 12.** FinnGen's phenotype pairings with MVP and UK Biobank exist for release 12.
  Release 13 has the same participants and a median 6% more cases.
- **All of Us, and waiting for it.** Its summary statistics were requested through the All of Us
  Researcher Workbench on 9 December 2026 and received on 15 December 2026. The European-group GWAS
  are taken, not All of Us's meta-analysis across its ancestry groups, for the reason given above for
  FinnGen's published meta-analysis. The analysis waited for these data, with no cut-off date, so
  that the genetic covariance matrix and the factor structure are estimated once, on the complete
  discovery data.
- **Agreement between cohorts before pooling.** One rule for MVP and All of Us: a cohort's GWAS of a
  disease is pooled unless its genetic correlation with FinnGen's is confidently below 0.8. A cut on
  the estimate alone would drop small cohorts by chance; their weight in the meta-analysis is small
  anyway.
- **Near-duplicate diseases.** Above a genetic correlation of 0.9 two diseases carry the same signal,
  so the one with the stronger age trend in the GBD list is kept, then the larger sample.
- **No discriminant check with non-age-related diseases.** The model is fitted to age-related diseases
  only; whether the general factor is specific to ageing rests on the external definition of the
  candidates and on the negative-control outcomes of the evaluation.
- **LDpred2-auto as the primary score.** It needs no tuning sample.

## Software

Genomic SEM 0.0.5 with lavaan 0.6-21 in R 4.4.2. The cohort GWAS used REGENIE (FinnGen) and SAIGE
(MVP), as reported by the cohorts.

## AI use

Claude (Anthropic; Claude Fable 5.2 and Claude Opus 5.5, through Claude Code) reviewed the 103
units and proposed the candidate list, built the phenotype matches, wrote the code, downloaded and
processed the summary statistics, ran the pilot analyses and drafted these Methods. Checks run on
that output:
- every downloaded file was checked for size, integrity and row count, and every phenotype match
  was read against the code lists;
- the All of Us files hold the 47 requested phenotypes, with one case and one control count per file,
  one-sex controls for the sex-specific phenotypes, and the expected risk allele at three known loci
  (TCF7L2 for type 2 diabetes, ABCG2 for gout, APOE for dementia);
- the code that discovers and chooses the model was tested on simulated matrices and fit tables
  (parallel analysis recovers two planted factors and none in noise; the selection rule takes the
  expected model in each test case).

The author decided the following: discovery outside UK Biobank, which enters only to replicate and
evaluate the frozen model; factors chosen on the discovery data alone; one indicator per disease;
candidates limited to named causes; no correction for FinnGen's control definition; the
meta-analysis done by us in European-ancestry cohorts; All of Us included, and waited for; MVP matched
for the diseases FinnGen had not paired; MVP's published analysis; sex-specific diseases kept; the
rule for near-duplicate diseases; no discriminant check; LDpred2-auto as the primary score. Chosen
by Claude at the author's request: the agreement rule between cohorts (0.8, on the upper confidence
limit). Not yet confirmed by the author: the review of the named causes (which were retained and
with which endpoint), the placing of unassigned diseases in the correlated-factors and hierarchical
models, the female-only MVP phenotype for breast cancer, the overlap threshold of 0.5 and the
*P* < 0.05 level for the χ² difference test.
