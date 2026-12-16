# Methods: genetic factor structure of age-related disease, estimated outside UK Biobank

**Question.** Do common age-related diseases share genetic factors when these are estimated from
genome-wide association studies (GWAS) without UK Biobank participants, which variants act through the
factors, and do polygenic scores for them predict disease in UK Biobank? The analysis is planned: the
rules below were fixed before any genetic covariance matrix was estimated. Pilots in four diseases
preceded them.

## Data

**Diseases.** The Global Burden of Disease study (GBD 2021) arranges causes of ill health as broad groups,
diseases (its main level) and subtypes. One rule takes GBD's causes to the diseases analysed.

| Step | Left |
|---|---|
| Causes tested for an age trend in incidence | 285 |
| Incidence rises with age (one-sided Mann–Kendall test, Benjamini–Hochberg *q* < 0.05) | 155 |
| Trend present in at least 95% of 204 countries | 123 |
| Non-communicable | 116 |
| A disease or subtype, not a broad group | 109 |
| Not one of GBD's "other" categories | 104 |
| Subtypes folded into their disease | 70 |
| GBD publishes ICD-10 codes | 67 |
| A FinnGen phenotype matches | 54 |
| Effective sample size of at least 5,000 | 48 |

A subtype stands for itself only where its disease is not on the list or is an "other" category. No
disease was added or removed by hand.

**From a disease to one phenotype.** A GBD cause is a list of ICD-10 codes (median 10, at most 126).
Each disease is one FinnGen phenotype, and a participant with any of its codes is a case. The phenotype chosen is the one whose codes overlap the cause's most (shared codes over
all codes), each code weighted by how often it is recorded in UK Biobank hospital data so that rare codes
do not dominate. The overlap must reach 0.5, and at least 75% of the diagnoses a phenotype counts must
belong to the cause, so that a wider condition cannot stand in for it. GBD's list only picks the
phenotype; its own codes are not analysed. The chosen phenotypes capture at least 80% of the cause's
diagnoses for 44 of the 54 and 50 to 80% for ten. The rule was departed from twice. Acute kidney injury
was left out of GBD's chronic kidney disease. Peripheral arterial disease uses FinnGen release 13
(22,244 cases): release 12 has no such phenotype, and its best match by code holds 3,153 cases.

**Cohorts.**

| Cohort | Population group | Participants | Diseases |
|---|---|---|---|
| FinnGen, release 12 | Finnish | 500,348 | 48 |
| Million Veteran Program (MVP; Verma et al. 2024) | European, by genetic ancestry | up to 451,195 | 43 |
| All of Us, release 8 (Lu et al. 2026) | European, by genetic similarity | up to 176,523 | 47 |
| UK Biobank (held out) | White British, about 333,000; South Asian, 8,764; Black, 7,033 | | after the model is frozen |

FinnGen takes diagnoses from national registers and excludes people with related diagnoses from its
controls. MVP and All of Us require two recorded codes for a case, and analyse a one-sex disease in that sex.

**The same disease in each cohort.** Phenotypes are matched through ICD codes, which every cohort records, and not
through OMOP concepts. FinnGen and UK Biobank use the WHO's ICD-10. MVP and All of Us publish GWAS of ready-made
diagnosis groups, phecodes (Phecode Map 1.2) and phecodeX (version 1.0), each with a published WHO and a published US
list of codes. Codes are compared at four characters; longer US sub-codes count towards their four-character code by
the share of them in the group, so none is dropped. Both lists of each group are compared with the FinnGen
phenotype's, the larger overlap counts, and the group with the largest is taken if it reaches 0.5. FinnGen paired its
phenotypes with MVP's on the same measure but a stricter bar, identical lists or over 90% of participants shared, which
needs individual data. Of the 327 of its pairs that can be scored, our rule picks the same one for 305 (93%). FinnGen's
pair is used where one exists (29 of 43), except that a one-sex disease is matched to an analysis of that sex.
Upper digestive disease has no match in either cohort. Every match is reviewed by hand before any genetic
result is seen; this review is under way. In UK Biobank, which holds each participant's diagnoses, no ready-made group is needed:
the FinnGen phenotype's own ICD-10 list is applied, and a participant with any of its codes or their sub-codes in
hospital records (or the cancer registry, for cancers) is a case. FinnGen also uses drug records for eight diseases;
these are not reproduced.

**Variants.** FinnGen's variants with minor-allele frequency of at least 0.5% (about 11.0 million) define
the set. Other cohorts are matched by position and alleles, and effects are log odds ratios for
FinnGen's alternate allele. MVP variants need imputation *r*² of at least 0.6. Variants whose frequency
differs from FinnGen's by more than 0.2 are removed. MVP publishes odds ratios and *P* values but no
standard errors, which are recomputed from the two as FinnGen did, or from the confidence interval where
*P* was reported as zero.

**Sample sizes.** Effective sample size is 4 / (1/cases + 1/controls), summed over cohorts. Its median is
100,896 (interquartile range 36,678 to 280,782; range 9,425 to 830,546). All matched data are used; no
power calculation set the size.

**Ethics and population groups.** Discovery uses summary statistics from cohorts that each obtained
ethical approval and consent. UK Biobank has approval from the North West Multi-centre Research Ethics
Committee (21/NW/0157) and is used under application 15181. Population groups and sex are as defined by
each cohort. Prostate cancer and benign prostatic hyperplasia are analysed in men; breast, uterine and
ovarian cancer and genital prolapse in women.

## Design

The factor model is discovered in FinnGen, MVP and All of Us: explored on the odd chromosomes, confirmed
on the even, then frozen. Only then is UK Biobank used, to replicate the model in its GWAS and to
evaluate polygenic scores in its participants. It is the only replication, and every factor of the
frozen model is reported whatever it shows. Refitting the model in each discovery cohort alone is a
consistency check, because the participants are shared. No UK Biobank genetic data or result informs a
choice made before the freeze. The unit of analysis is the disease for the structure, the variant for
the factor GWAS and the participant for the evaluation.

The cohorts' shares differ between diseases: FinnGen supplies 6% to 100% of the effective sample, and 17
diseases are cancers whose FinnGen controls exclude all cancers. Differences in case definition,
controls and linkage disequilibrium could therefore appear as shared structure. This is a limitation.

## Statistical analysis

**Meta-analysis.** Cohorts are combined by fixed-effect inverse-variance weighting, with Cochran's *Q* for
heterogeneity. A cohort is left out for a disease if its genetic correlation with FinnGen's GWAS of that
disease is confidently below 0.8 (upper 95% confidence limit below 0.8).

**Genetic covariance.** Heritabilities and genetic covariances are estimated by LD-score regression in
Genomic SEM, with European LD scores at HapMap3 variants outside the MHC, a sample prevalence of 0.5 and the cohorts'
pooled case fraction as population prevalence. Standardized results do not depend on it.

**Which diseases enter the model.** The floor of 5,000 follows the LD-score regression authors, who
report very noisy results below it. The heritability *Z* threshold is the lowest of 4, 5, 6, 7, 8 and 10
at which the retained diseases give a positive-definite odd-chromosome matrix (smoothing of at most
0.025), every candidate model converges with no residual on its bound, and at most 43 diseases remain.
Where two diseases correlate above 0.9, the one with the stronger age trend (Mann–Kendall τ) is kept, or
the larger sample if τ is equal.

**Factor structure.** The number of factors comes from parallel analysis of the odd-chromosome matrix
against 500 null matrices (95th percentile). In the exploratory analysis (promax rotation) a disease
joins the general factor at a loading of at least 0.30, and a domain at a loading of at least 0.40 that is
1.3 times its next largest. Four models are fitted to the same diseases on the even chromosomes by
diagonally weighted least squares: one factor, correlated factors, hierarchical and bifactor. A disease
without a domain joins that of its largest loading in the correlated and hierarchical models, and only
the general factor in the bifactor model.

A model is admissible if each factor has at least three diseases, no residual variance is on its bound
and no standardized loading exceeds 1. Fit is judged by the comparative fit index (CFI; improvement over a
model with no genetic correlations, 0 to 1) and the standardized root mean square residual (SRMR; the
typical gap between observed and predicted correlations). The simplest admissible model with CFI of at
least 0.90 and SRMR of at most 0.10 is taken; a more complex one replaces it only for a significant χ²
difference (*P* < 0.05) and a CFI gain of at least 0.01.

**Factor GWAS.** Each variant's effects on the factors are estimated by weighted least squares with the
model fixed, and heterogeneity is tested with *Q*SNP. The estimator must first agree with Genomic SEM's own
on 22,000 variants. Genome-wide significance is *P* < 5 × 10⁻⁸; tests are two-sided.

**Evaluation.** The primary score (LDpred2-auto) is tested against the number of age-related GBD causes per
participant by negative binomial regression, adjusted for age, age squared, sex, genotyping array and 10
principal components. Secondary outcomes are each disease, age-related diseases outside the model, new
diagnoses and death (Cox regression). Injuries are a negative control.

## Decisions

- **GBD's main disease level.** It gives one indicator per disease and avoids subtypes that measure the
  same thing. The cost is detail: reflux, gastritis and ulcer become one indicator, available in FinnGen
  only, and stroke includes subarachnoid haemorrhage.
- **Non-communicable causes only.** This removes pneumonia and shingles. Conditions that GBD treats as risk
  factors or impairments, such as hypertension, heart failure and obesity, are not causes and cannot
  enter.
- **The 75% rule.** It was set after seeing the matches, before any genetic result. It removes neck pain,
  low back pain, tooth loss and liver cancer, whose nearest phenotypes are wider or different conditions.
- **Peripheral arterial disease from release 13.** The participants are the same, so cohort overlap is
  unchanged.
- **European groups only.** LD-score regression assumes one ancestry. FinnGen's published meta-analysis with
  MVP, which adds other groups, is a sensitivity analysis.
- **No correction for FinnGen's controls.** They raise correlations within disease chapters. Pooling with MVP
  removed more than half of this in the pilot.
- **Sex-specific diseases kept.** LD-score regression needs neither shared participants nor the same sex. The
  model is refitted without the six as a sensitivity analysis.
- **No test of specificity to ageing.** No unrelated diseases are added to the model, so a general factor may
  partly reflect contact with health care.

## Software

Genomic SEM 0.0.5, lavaan 0.6-21, R 4.4.2.

## AI use

Claude (Anthropic; Claude Fable 5.2 and Claude Opus 5.5) wrote the code, processed the data and drafted
this text. Checks run: the meta-analysis code reproduces FinnGen's published meta-analysis from its inputs
(11.0 million variants; effects correlate 0.999999); the MVP processing reproduces FinnGen's (8.5 million
variants; 0.999999); known risk alleles point the expected way in All of Us; and the model-selection code
gives the expected answer on simulated matrices. The author chose the cohorts, the disease rule, the
hold-out and the evaluation. Set by Claude and not yet confirmed by the author: the 0.5 overlap and 75%
thresholds, the use of both code lists, the agreement rule between cohorts, the placing of diseases without a domain, and the χ² level.
