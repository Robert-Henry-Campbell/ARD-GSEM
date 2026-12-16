# Results: genetic factor structure of age-related disease, estimated outside UK Biobank

**Answer.** Nineteen of 41 age-related diseases share a general genetic factor, and 17 of them also belong to one or two of four narrower
factors: Cardio-Renal-Metabolic, Smoking-related, Structural & Arrhythmic Cardiac, and Other. This bifactor model has a
comparative fit index (CFI) of 0.883 and a standardized root mean square residual (SRMR) of 0.063 on the full genome. The general factor and the first three
narrower factors appear in FinnGen alone and in the Million Veteran Program (MVP) alone; the factor called Other does not hold in MVP. The model is frozen and its factor
GWAS is complete. It has not been tested in UK Biobank.

**Which variants were used.** The model and all its refits are estimated by LD-score regression from about 1.2 million HapMap3 variants, the standard set for
that method. The factor GWAS then keeps the model fixed and estimates the effect of each of 7,168,606 variants on the five factors.

## Findings

**Heritability** ([tables/heritability.csv](tables/heritability.csv)). Thirty-four of the 41 diseases had a heritability *Z* of at least 4. The other seven are
dementia, vascular bowel disease, and cancers of the brain, mouth, ovary, pancreas and stomach.

**Genetic correlations** (figure `genetic_correlations`). Across the 34 diseases the median genetic correlation is 0.10
(interquartile range 0.01 to 0.21), and 203 of 561 differ from zero at *P* < 8.9 × 10⁻⁵ (two-sided Wald test, Bonferroni correction). Fifteen
diseases, nine of them cancers, correlate with the others at a mean of 0.10 or less and are not in the model. Among the other 19 the median is 0.24
(0.16 to 0.34), and 131 of 171 differ from zero at *P* < 2.9 × 10⁻⁴.

**Factor model** ([tables/candidate_models.csv](tables/candidate_models.csv); loadings with confidence intervals in figure `factor_loadings` and
[factor_loadings.data.csv](factor_loadings.data.csv)). The bifactor model fitted better than the three others.

| Model (19 diseases) | Chromosomes | CFI | SRMR |
|---|---|---|---|
| One factor | even | 0.698 | 0.109 |
| Correlated factors | even | 0.852 | 0.077 |
| Hierarchical | even | 0.849 | 0.083 |
| **Bifactor** | even | **0.882** | **0.077** |
| **Bifactor, frozen** | all | **0.883** | **0.063** |

Every disease loads on the general factor, from 0.67 (95% CI 0.63 to 0.70) for chronic obstructive pulmonary disease to 0.20 (95% CI 0.16 to 0.25) for benign prostatic hyperplasia. Four narrower factors add to it:

- *Cardio-Renal-Metabolic:* type 2 diabetes, chronic kidney disease, peripheral arterial disease, ischaemic heart disease, stroke, gout and gallstones.
- *Smoking-related:* lung cancer, chronic obstructive pulmonary disease, oesophageal cancer and peripheral arterial disease.
- *Structural & Arrhythmic Cardiac:* valvular heart disease, atrial fibrillation, cardiomyopathy, ischaemic heart disease and stroke.
- *Other:* intestinal obstruction, upper digestive disease, benign prostatic hyperplasia and osteoarthritis.

Ischaemic heart disease, stroke and peripheral arterial disease belong to two. Kidney cancer and benign colorectal neoplasm load on the general factor
only. The names are ours; the data give only the membership.

**Development of the model.** It was developed in an exploratory way. A first set of candidates, which allowed each disease one narrower factor, fitted less well (best:
bifactor, 20 diseases, CFI 0.849, SRMR 0.086 on the even chromosomes).

**Refits of the frozen model** ([tables/refits.csv](tables/refits.csv); every loading in [tables/refit_loadings.csv](tables/refit_loadings.csv)). The same structure was fitted again to other versions of the data.
The last column is the correlation of the loadings on the general factor with those of the main model.

| Refit | Diseases | CFI | SRMR | Correlation of loadings |
|---|---|---|---|---|
| Main model | 19 | 0.883 | 0.063 | |
| FinnGen alone | 19 | 0.900 | 0.106 | 0.68 |
| MVP alone (not a valid solution: one residual variance at zero) | 18 | 0.904 | 0.070 | 0.78 |
| Close phenotype matches only (overlap of at least 0.8) | 19 | 0.875 | 0.076 | 0.97 |
| FinnGen's published meta-analysis with MVP in place of ours | 19 | 0.884 | 0.065 | 1.00 |
| MVP variants with imputation *r*² of at least 0.9 | 19 | 0.880 | 0.062 | 0.99 |
| Maximum likelihood | 19 | 0.882 | 0.063 | 0.93 |
| Without one-sex diseases (benign prostatic hyperplasia) | 18 | 0.890 | 0.064 | 1.00 |
| Without diseases arguably not chronic diseases of ageing (intestinal obstruction) | 18 | 0.889 | 0.054 | 1.00 |

- The choices we made about phenotypes, variants and estimation change the general factor little: its loadings move by 0.04 or less on average.
- In FinnGen alone and MVP alone they move by 0.11 and 0.06 on average. The largest differences are gout in FinnGen (0.72 against 0.39) and gallstones in MVP (0.73 against 0.42). Oesophageal cancer
  does not load on the general factor in FinnGen alone, where its own genetic signal is too weak to measure (heritability *Z* 0.8).
- Cardio-Renal-Metabolic, Smoking-related, and Structural & Arrhythmic Cardiac keep all their diseases in each biobank, with loadings of the same sign. Gallstones is the weakest (0.12 in FinnGen, 0.06 in MVP).
- The factor called Other does not hold in MVP: it becomes almost entirely benign prostatic hyperplasia (loading 0.96), with 0.10 for intestinal obstruction and 0.12 for osteoarthritis. MVP has no upper digestive phenotype.

FinnGen and MVP are part of the discovery data, so these are checks of consistency and not replications.

**Check of the factor GWAS** ([tables/gwas_check.csv](tables/gwas_check.csv)). Genomic SEM's own estimates were computed for 21,995 variants (a random 20,000 and the strongest). Against them the effects used here have a slope of 1.0000 and
*Z* statistics correlated above 0.99999 for every factor, and the same variants are heterogeneous (*Q*SNP *P* < 5 × 10⁻⁸).

## What the results do not show

The even chromosomes informed the development of the model, so its fit there is not an independent test; the replication in UK Biobank
will be. The general factor may partly reflect contact with health care, since no unrelated diseases are in the model. The associated loci are still being defined, and no polygenic score exists.
