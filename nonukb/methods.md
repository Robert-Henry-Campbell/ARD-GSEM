# Methods: genetic factor structure of age-related disease, estimated outside UK Biobank

**Question.** Do common age-related diseases share genetic factors when these are estimated from
genome-wide association studies (GWAS) without UK Biobank participants, which variants act through the
factors, and do polygenic scores for them predict disease in UK Biobank? The cohorts and
phenotype matches were fixed before any genetic correlation between diseases was seen, apart from a pilot. The factor model was then
developed in an exploratory way (Decisions), and UK Biobank, held out, tests it.

## Data

**Diseases.** The Global Burden of Disease study (GBD 2021) arranges causes of ill health as broad groups,
diseases (its main level) and subtypes.

| Step | Left |
|---|---|
| Causes tested for an age trend in incidence | 285 |
| Incidence rises with age (one-sided Mann–Kendall test, Benjamini–Hochberg *q* < 0.05) | 155 |
| Trend present in at least 95% of 204 countries | 123 |
| Non-communicable | 116 |
| Not an infection | 112 |
| Not a symptom or sign | 109 |
| Not defined by an exposure | 99 |
| A disease or subtype, not a broad group or an "other" category | 87 |
| Subtypes folded into their disease | 58 |
| A FinnGen phenotype matches | 48 |
| Effective sample size of at least 5,000 | 41 |

A subtype stands for itself only where its disease is not on the list or is an "other" category. No disease was added or removed by hand.

**From a disease to one phenotype.** A GBD cause is a list of ICD-10 codes. Each
disease is one FinnGen phenotype, and a participant with any of its codes is a case. The phenotype chosen is
the one whose codes overlap the cause's most (shared codes over all codes), weighted by how often each is
recorded in UK Biobank hospital data. The overlap must reach 0.5, and at least 75% of the diagnoses a
phenotype counts must belong to the cause. Departures:
GBD's chronic kidney disease without acute kidney injury, and peripheral arterial disease from
FinnGen release 13, as release 12 lacks it.

**Cohorts.**

| Cohort | Population group | Participants | Diseases |
|---|---|---|---|
| FinnGen, release 12 | Finnish | 500,348 | 41 |
| Million Veteran Program (MVP; Verma et al. 2024) | European, by genetic ancestry | up to 451,195 | 37 |
| All of Us, release 8 (Lu et al. 2026) | European, by genetic similarity | up to 176,523 | 39 |
| UK Biobank (held out) | White British, about 333,000; South Asian, 8,764; Black, 7,033 | | after the model is frozen |

FinnGen takes diagnoses from national registers and excludes people with related diagnoses from its
controls. MVP and All of Us require two recorded codes for a case.

**The same disease in each cohort.** MVP and All
of Us publish GWAS of ready-made diagnosis groups, phecodes (Phecode Map 1.2) and phecodeX (1.0), each
with WHO and US code lists. Codes are compared at four characters, longer US codes counting by their share of the
group. Both lists are compared
with the FinnGen phenotype's; the larger overlap counts, and the best group is taken if it
reaches 0.5. FinnGen's own MVP pairs, made by a stricter rule that agrees with ours on 94% of pairs, are used where they
exist (25 of 37), except that a one-sex disease takes an analysis of that sex.

Within a cohort no two diseases may share more than one code. All of Us is therefore left out of intestinal
obstruction: its phenotype counts obstructed hernias. Upper digestive disease has no match in either. The author reviewed every
match before any correlation between diseases was seen and rejected one (MVP's pulmonary arterial hypertension, 80 times too
common). In UK Biobank each FinnGen
phenotype's ICD-10 list is applied to hospital and cancer records, without FinnGen's drug records.

**Variants.** FinnGen's variants with minor-allele frequency of at least 0.5% (about 11.0 million) define
the set. Other cohorts are matched by position and alleles, and effects are log odds ratios for
FinnGen's alternate allele. MVP variants need imputation *r*² of at least 0.6. Variants whose frequency
differs from FinnGen's by more than 0.2 are removed. MVP's standard errors are
recomputed from the odds ratio and *P* value, as FinnGen did, or from the confidence interval where *P* is zero. Positions are lifted to
GRCh37; where the builds' strands differ, the effects of 1,534 A/T and C/G variants are re-signed and other variants dropped.

**Sample sizes.** Effective sample size is 4 / (1/cases + 1/controls), summed over cohorts. Its median is
101,549 (interquartile range 39,771 to 273,931; range 12,418 to 830,546). There was no power calculation.

**Ethics and population groups.** Discovery uses summary statistics from cohorts that each obtained
ethical approval and consent. UK Biobank has approval from the North West Multi-centre Research Ethics
Committee (21/NW/0157) and is used under application 15181. Population groups and sex are as defined by
each cohort. Prostate cancer and benign prostatic hyperplasia are analysed in men; breast, uterine and
ovarian cancer and genital prolapse in women.

## Design

The factor model is discovered in FinnGen, MVP and All of Us: explored on the odd chromosomes, confirmed on the
even, then frozen. Only then is UK Biobank used, to replicate the model and evaluate polygenic scores; the one exception is its genotypes, without phenotypes, as the LD
reference for fine-mapping, which informs neither the model nor the scores. It is the only replication, and every frozen factor is reported whatever it shows. The unit
of analysis is the disease (structure), the variant (GWAS) or the participant (evaluation).

The cohorts' shares differ between diseases: FinnGen supplies 16% to 100% of the effective sample, and its
controls for the 17 cancers exclude all cancers. Differences in case definition, controls and
linkage disequilibrium could appear as shared structure.

## Statistical analysis

**Meta-analysis.** Cohorts are combined by fixed-effect inverse-variance weighting. A cohort is left out of a disease if the upper 95% confidence limit (Fieller's) of its genetic
correlation with FinnGen's GWAS is below 0.8.

**Genetic covariance.** Heritabilities and genetic covariances come from LD-score regression in Genomic
SEM, with European LD scores at HapMap3 variants outside the MHC, a sample prevalence of 0.5 and the cohorts'
pooled case fraction as population prevalence.

**Which diseases enter the model.** A disease enters at a heritability *Z* of at least 4. If making either half-genome
matrix positive definite moves a covariance by more than one standard error, the disease with the lowest *Z*
leaves. Of two diseases that correlate above 0.9, the one with the stronger age trend (Mann–Kendall τ) is kept,
or the larger sample if τ is equal. A disease whose mean genetic correlation with the others is 0.10 or less is
removed and reported (Foote et al. 2025).

**Factor structure.** On the odd chromosomes as many factors are extracted as there are eigenvalues above 1
(promax rotation). Each disease joins every domain it loads on at 0.30 or more in size,
as in Foote et al. 2025; a domain needs three diseases.
Four models are fitted to the same diseases on the even chromosomes by diagonally weighted least squares: one
factor, correlated factors, hierarchical and bifactor. A disease without a domain joins that of its largest
loading in the correlated and hierarchical models, and only the general factor in the bifactor model. There, a
disease whose residual variance reaches zero leaves its domains and the model is refitted. A model is admissible if, on
the even chromosomes and on the full genome, no residual is at zero and no standardized loading exceeds 1.

**Fit.** On the even chromosomes fit is described by the comparative fit index (CFI) and standardized root mean square
residual (SRMR). The simplest admissible model is taken unless a more complex one gains 0.01 in CFI. It is then refitted on the
full genome and frozen.

**Checks on the frozen model.** It is refitted in FinnGen alone and in MVP alone; with overlaps of at least 0.8 only; with FinnGen's published meta-analysis; with MVP variants of
imputation *r*² of at least 0.9; by maximum likelihood; without the six one-sex diseases; and without four arguably not chronic
diseases of ageing (intestinal obstruction, psoriasis, kidney stones, thyroid cancer), a list fixed before any model was seen. None
can change the model.

**Factor GWAS.** Because the measurement model is fixed, as in Genomic SEM's userGWAS, each variant's estimates solve a weighted
least-squares problem, which we computed directly rather than with lavaan's iterative optimiser. On 21,995 variants this reproduced
userGWAS (slope 1.0000; *Z* correlation > 0.99999; identical heterogeneity calls). Genomic SEM's newer analytic option (unreleased, alpha)
omits a variant's contribution to the covariances among diseases and agreed less well (slopes up to 1.016; up to 43 variants per factor
changing side of genome-wide significance, against at most one). The domains are estimated with all five factors together, the general
factor alone (Decisions). A factor loses variants its *Q*SNP finds heterogeneous, with their LD partners; a domain also loses those
heterogeneous across all 19 diseases. Genome-wide significance is *P* < 5 × 10⁻⁸; tests are two-sided.

**After the factor GWAS.** Each factor's GWAS, with its heterogeneous variants removed, was checked by LD-score regression: its intercept,
and whether its genetic correlation with each of its diseases tracks that disease's standardized loading. Genes were tested by MAGMA v1.10
(variants within 35 kb upstream and 10 kb downstream; 1000 Genomes European LD; SNP-wise mean model), gene sets from MSigDB 2024.1, and tissues by
GTEx v8 expression conditioned on the average across tissues (one-sided); Bonferroni correction across genes and across the 54 tissues,
Benjamini–Hochberg across gene sets. Heritability was partitioned over the baselineLD v2.2 annotations, and tissue-specific expression (the 10% most
specific genes of each GTEx v8 tissue, ±100 kb) tested by LDSC-SEG, both at a false discovery rate of 5%. Predicted expression was tested by FUSION
with the GTEx v8 expression weights of 47 tissues and the 1000 Genomes European LD reference, with Bonferroni correction across all gene-tissue
models of a factor, and genes past it at one locus were analysed jointly.

**Replication in UK Biobank.** After the freeze we ran our own GWAS of the 19 diseases in UK Biobank participants of White British ancestry
who passed its genotype quality control (sex check, aneuploidy, heterozygosity and missingness outliers), relatives included. A participant was a
case if any code of the disease's FinnGen ICD-10 list was recorded in hospital inpatient, cancer registry or death records, and a control
otherwise; benign prostatic hyperplasia was analysed in men only. FinnGen's use of drug reimbursement (five of the diseases), procedures (two)
and outpatient records, and its exclusion of type 1 diabetes from type 2 diabetes, could not be reproduced. REGENIE v4.1.3 tested each disease
with approximate Firth correction below *P* = 0.01, adjusted for age, age squared, sex, age × sex and 10 principal components (in men, without the
sex terms). The frozen structure was refitted to LD-score regression of these GWAS, set up as in discovery, and we report its fit and the
correlation of its standardized loadings with discovery's. To ask whether the loadings differ between the samples, both samples' 38 GWAS entered
one LD-score regression and the frozen structure was fitted in each, each factor correlated (at most 1) and each disease's residual covaried with
its counterpart; Genomic SEM's local SRMD compares loadings estimated freely in each sample with loadings held equal.

**Benchmarks.** Fixed in a dated commit before any UK Biobank participant data were read. In unrelated Europeans (80%; the other 20% kept for
score methods that need tuning), then South Asian and Black participants, each score (the five factors and seven published scores) is tested
against the count of age-related causes, death and injuries (negative control); against each of the 58 causes as a first diagnosis after
baseline, summarised as the number predicted at a false discovery rate of 5% and the median hazard ratio with a bootstrap 95% CI over causes,
including the 39 causes outside the model; and against the number of organ systems affected and the rate of new causes during follow-up. Ours and
each published score enter joint models, compared by likelihood-ratio tests in both directions. Each factor's score is also tested against the
count of its own diseases, defined as in discovery, and the count analyses are repeated with an adjustment for hospital contact (the logarithm
of 1 + the number of distinct dates of a first inpatient diagnosis). The threshold of the clumping-and-thresholding scores is chosen in the 20%
tuning set. South Asian and Black results are also pooled by fixed-effect inverse-variance meta-analysis, with Cochran's *Q*. Loci found only by the multivariate model (without
heterogeneity, and genome-wide significant neither for a disease of their factor nor in any of the seven published GWAS) are tested in the UK
Biobank GWAS through the frozen structure refitted there, against the factor's other loci without heterogeneity: the share with the discovery
sign (one-sided binomial test against 50%) and the share with one-sided *P* < 0.05; A/T and C/G lead variants are left out. The factors are also
exposures in Mendelian randomization on parental lifespan, healthspan and longevity, with their heterogeneity-free loci as instruments, and the
scores are tested within full-sibling pairs.

**Evaluation.** The primary score (LDpred2-auto) is tested against each participant's number of age-related GBD causes
by negative binomial regression, adjusted for age, age squared, sex and 10 principal components (the genotyping array
is not in our extract). Secondary outcomes are each disease, age-related diseases outside the model, new
diagnoses and death (Cox regression). Injuries are a negative control. Seven published scores, built the same way, are compared with
ours in UK Biobank Europeans, South Asians and Black participants; those trained partly in UK Biobank are favoured in Europeans.

## Decisions

- **GBD's main disease level.** One indicator per disease, at a cost in detail: reflux, gastritis and ulcer
  become one.
- **Four exclusions, wherever GBD files them.** *No infectious disease:* bacterial
  and fungal skin disease and endocarditis leave too, though GBD files them by organ. *No symptom or sign, only
  diseases:* pruritus, low back pain and neck pain. *No disease defined by an exposure:* the pneumoconioses, pressure ulcer, contact dermatitis and liver disease by cause. *No medical procedure or its after-effects,* such as past treatment or implants.
  Some ready-made US phenotypes count such codes within a disease (heart implants, dialysis).
- **Its own entry, and one anchor.** A disease needs its own passing GBD entry, which hypertension, heart failure, obesity and hypothyroidism lack;
  six diseases that MVP could supply but FinnGen cannot, such as leukaemia, are not added.
- **Exploratory development of the model.** A first set of candidates confined each disease to one domain (best: bifactor, 20 diseases, CFI
  0.849, SRMR 0.086 on the even chromosomes). Diseases were then allowed several domains, as in Foote et al., because
  omitting a real second loading can inflate the general factor; pressure ulcer and contact dermatitis were excluded as defined by an exposure. Fit on the even chromosomes
  does not test the final model independently; UK Biobank does.
- **The general factor alone,** decided after the first factor GWAS: estimated with the domains, more than half of its genetic signal
  belonged to single diseases, as only two diseases lie outside every domain.
- **The 75% rule.** Set after seeing the matches, before any genetic result, it removes tooth loss and liver
  cancer, whose nearest phenotypes are wider conditions.
- **European groups only.** LD-score regression assumes one ancestry.
- **No correction for FinnGen's controls.** They raise correlations within disease chapters, which
  pooling with MVP more than halved in the pilot.
- **Sex-specific diseases kept.** LD-score regression needs neither shared participants nor the same sex.
- **No test of specificity to ageing.** No unrelated diseases are modelled, so a general factor may partly
  reflect contact with health care.

## Software

Genomic SEM 0.0.5, lavaan 0.6-21, R 4.4.2.

## AI use

Claude (Anthropic; Claude Fable 5.2 and Claude Opus 5.5) wrote the code, processed the data, reviewed the
phenotype matches and drafted this text. Checks run: our meta-analysis and our MVP processing reproduce
FinnGen's from the same inputs (effects correlate 0.999999); known risk alleles point the expected way in All of Us;
and the factor code recovers a simulated structure. The author chose the cohorts, the disease rule, the
hold-out and the evaluation, approved the model rules, which Claude proposed, and
decided the later changes. Claude set the agreement rule between cohorts at the author's request.