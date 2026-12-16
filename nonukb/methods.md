# Methods: genetic factor structure of age-related disease, estimated outside UK Biobank

**Question.** Do common age-related diseases share genetic factors when these are estimated from
genome-wide association studies (GWAS) without UK Biobank participants, which variants act through the
factors, and do polygenic scores for them predict disease in UK Biobank? The analysis is planned: its
rules were fixed before any genetic correlation between diseases was seen, a pilot in four apart.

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
| Not defined by an exposure | 104 |
| A disease or subtype, not a broad group or an "other" category | 92 |
| Subtypes folded into their disease | 63 |
| GBD publishes ICD-10 codes | 60 |
| A FinnGen phenotype matches | 50 |
| Effective sample size of at least 5,000 | 43 |

A subtype stands for itself only where its disease is not on the list or is an "other" category. No
disease was added or removed by hand.

**From a disease to one phenotype.** A GBD cause is a list of ICD-10 codes (median 9, at most 126). Each
disease is one FinnGen phenotype, and a participant with any of its codes is a case. The phenotype chosen is
the one whose codes overlap the cause's most (shared codes over all codes), weighted by how often each is
recorded in UK Biobank hospital data. The overlap must reach 0.5, and at least 75% of the diagnoses a
phenotype counts must belong to the cause. The chosen phenotypes capture
at least 80% of the cause's diagnoses for 40 of the 50 and 50 to 80% for ten. The rule was departed from
twice: acute kidney injury was left out of GBD's chronic kidney disease, and peripheral arterial disease uses
FinnGen release 13 (same participants), as release 12 lacks it.

**Cohorts.**

| Cohort | Population group | Participants | Diseases |
|---|---|---|---|
| FinnGen, release 12 | Finnish | 500,348 | 43 |
| Million Veteran Program (MVP; Verma et al. 2024) | European, by genetic ancestry | up to 451,195 | 38 |
| All of Us, release 8 (Lu et al. 2026) | European, by genetic similarity | up to 176,523 | 40 |
| UK Biobank (held out) | White British, about 333,000; South Asian, 8,764; Black, 7,033 | | after the model is frozen |

FinnGen takes diagnoses from national registers and excludes people with related diagnoses from its
controls. MVP and All of Us require two recorded codes for a case, and analyse a one-sex disease in that sex.

**The same disease in each cohort.** Phenotypes are matched through ICD codes, not OMOP concepts. MVP and All
of Us publish GWAS of ready-made diagnosis groups, phecodes (Phecode Map 1.2) and phecodeX (1.0), each
with WHO and US code lists. Codes are compared at four characters; longer US sub-codes count
towards their four-character code by the share of them in the group. Both lists are compared
with the FinnGen phenotype's; the larger overlap counts (the smaller settles a tie), and the best group is taken if it
reaches 0.5. FinnGen's own matching to MVP used the same measure with a stricter bar (identical lists, or over 90% of
participants shared); our rule agrees with 306 of its 327 scorable pairs (94%). Its pairs are used where they
exist (26 of 38), except that a one-sex disease takes an analysis of that sex.

Within a cohort no two diseases may share more than one code. All of Us is therefore left out of intestinal
obstruction: its phenotype counts obstructed hernias. Upper digestive disease has no match. The author reviewed every
match, knowing the agreement between cohorts but no correlation between diseases, and rejected two: MVP's pulmonary arterial
hypertension, about 80 times as common as in national registries, and All of
Us's contact dermatitis, which counts unspecified eczema and is 11 times as common as FinnGen's. In UK Biobank the FinnGen
phenotype's own ICD-10 list is applied to hospital records (and the cancer registry, for cancers); FinnGen's
use of drug records for ten diseases is not reproduced.

**Variants.** FinnGen's variants with minor-allele frequency of at least 0.5% (about 11.0 million) define
the set. Other cohorts are matched by position and alleles, and effects are log odds ratios for
FinnGen's alternate allele. MVP variants need imputation *r*² of at least 0.6. Variants whose frequency
differs from FinnGen's by more than 0.2 are removed. MVP publishes no standard errors; they are
recomputed from the odds ratio and *P* value, as FinnGen did, or from the confidence interval where *P* is printed
as zero.

**Sample sizes.** Effective sample size is 4 / (1/cases + 1/controls), summed over cohorts. Its median is
100,242 (interquartile range 33,586 to 273,872; range 12,418 to 830,546). There was no power calculation.

**Ethics and population groups.** Discovery uses summary statistics from cohorts that each obtained
ethical approval and consent. UK Biobank has approval from the North West Multi-centre Research Ethics
Committee (21/NW/0157) and is used under application 15181. Population groups and sex are as defined by
each cohort. Prostate cancer and benign prostatic hyperplasia are analysed in men; breast, uterine and
ovarian cancer and genital prolapse in women.

## Design

The factor model is discovered in FinnGen, MVP and All of Us: explored on the odd chromosomes, confirmed on the
even, then frozen. Only then is UK Biobank used, to replicate the model in its GWAS and to evaluate polygenic
scores in its participants. It is the only replication, and every factor of the frozen model is reported
whatever it shows. No UK Biobank genetic data or result informs a choice made before the freeze. The units
of analysis are the disease (structure), the variant (factor GWAS) and the participant (evaluation).

The cohorts' shares differ between diseases: FinnGen supplies 16% to 100% of the effective sample, and 17
diseases are cancers whose FinnGen controls exclude all cancers. Differences in case definition, controls and
linkage disequilibrium could therefore appear as shared structure.

## Statistical analysis

**Meta-analysis.** Cohorts are combined by fixed-effect inverse-variance weighting, with Cochran's *Q* for
heterogeneity. A cohort is left out of a disease if the upper 95% confidence limit (Fieller's) of its genetic
correlation with FinnGen's GWAS is below 0.8.

**Genetic covariance.** Heritabilities and genetic covariances come from LD-score regression in Genomic
SEM, with European LD scores at HapMap3 variants outside the MHC, a sample prevalence of 0.5 and the cohorts'
pooled case fraction as population prevalence.

**Which diseases enter the model.** The authors of LD-score regression report very noisy
results below the floor of 5,000. A disease enters at a heritability *Z* of at least 4. If making either half-genome
matrix positive definite moves a covariance by more than one standard error, the disease with the lowest *Z*
leaves. Of two diseases that correlate above 0.9, the one with the stronger age trend (Mann–Kendall τ) is kept,
or the larger sample if τ is equal. A disease whose mean genetic correlation with the others is 0.10 or less is
then removed and reported, as in a published model of frailty (Foote et al. 2025). With fewer than six left, no
model is fitted.

**Factor structure.** On the odd chromosomes as many factors are extracted as there are eigenvalues above 1
(promax rotation), and each disease joins the domain it loads on most, at 0.30 or more; a domain needs three.
Four models are fitted to the same diseases on the even chromosomes by diagonally weighted least squares: one
factor, correlated factors, hierarchical and bifactor. A disease without a domain joins that of its largest
loading in the correlated and hierarchical models, and only the general factor in the bifactor model. There, a
disease whose residual variance reaches zero leaves its domain and the model is refitted. A model is
admissible if no residual is at zero and no standardized loading exceeds 1.

**Fit.** The limits are those of the Genomic SEM authors: a comparative fit index (CFI) of at least 0.90
and a standardized root mean square residual (SRMR) of at most 0.10. The simplest admissible
model meeting them is taken, unless a more complex one gains 0.01 in CFI. If only CFI falls short, it is
recomputed with both χ² corrected for noise in the estimated sampling covariance (Hartlap et al. 2007), and
both values are reported. Failing that, the analysis is repeated once with entry at *Z* of at least 6; failing
that, there is no model and no factor GWAS.

**Checks on the frozen model.** It is refitted in FinnGen alone and in MVP alone; with overlaps of at least 0.8 only; with FinnGen's published meta-analysis, which adds MVP's other ancestry groups; with MVP variants of
imputation *r*² of at least 0.9; by maximum likelihood; without the six one-sex diseases; and without five arguably not chronic
diseases of ageing (intestinal obstruction, pressure ulcer, psoriasis, kidney stones, thyroid cancer). None
can change the model.

**Factor GWAS.** Each variant's effects on the factors are estimated by weighted least squares with the
model fixed, and heterogeneity is tested with *Q*SNP. The estimator must first agree with Genomic SEM's own
on 22,000 variants. Genome-wide significance is *P* < 5 × 10⁻⁸; tests are two-sided.

**Evaluation.** The primary score (LDpred2-auto) is tested against the number of age-related GBD causes per
participant by negative binomial regression, adjusted for age, age squared, sex, genotyping array and 10
principal components. Secondary outcomes are each disease, age-related diseases outside the model, new
diagnoses and death (Cox regression). Injuries are a negative control.

## Decisions

- **GBD's main disease level.** One indicator per disease. The cost is detail: reflux, gastritis and ulcer
  become one, and stroke includes subarachnoid haemorrhage.
- **Three exclusions, wherever GBD files them.** *No infectious disease:* pneumonia and shingles leave with GBD's
  communicable causes, and bacterial and fungal skin disease and endocarditis with them. *No symptom or sign, only
  diseases:* pruritus, low back pain and neck pain. *No disease defined by an exposure:* the pneumoconioses, such as
  silicosis and coal workers' lung. Hypertension, heart failure and obesity are risk factors or impairments to GBD,
  not causes.
- **The 75% rule.** Set after seeing the matches, before any genetic result, it removes tooth loss and liver
  cancer, whose nearest phenotypes are wider conditions.
- **European groups only.** LD-score regression assumes one ancestry.
- **No correction for FinnGen's controls.** They raise correlations within disease chapters. Pooling with MVP
  more than halved this in the pilot.
- **Sex-specific diseases kept.** LD-score regression needs neither shared participants nor the same sex. Breast
  cancer is analysed in women, as two of
  its three GWAS have no men.
- **No test of specificity to ageing.** No unrelated diseases are modelled, so a general factor may partly
  reflect contact with health care.

## Software

Genomic SEM 0.0.5, lavaan 0.6-21, R 4.4.2.

## AI use

Claude (Anthropic; Claude Fable 5.2 and Claude Opus 5.5) wrote the code, processed the data, reviewed the
phenotype matches and drafted this text. Checks run: the meta-analysis code reproduces FinnGen's published
meta-analysis from its inputs (11.0 million variants; effects correlate 0.999999); the MVP processing
reproduces FinnGen's (8.5 million variants; 0.999999); known risk alleles point the expected way in All of Us;
and the factor code recovers a simulated structure. The author chose the cohorts, the disease rule, the
hold-out and the evaluation, reviewed every phenotype match, and approved the model rules, which Claude proposed, before the analysis
began. Claude set the agreement rule between cohorts at the author's request.