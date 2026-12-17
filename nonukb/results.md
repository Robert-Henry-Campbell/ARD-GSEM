# Results: genetic factor structure of age-related disease, estimated outside UK Biobank

**Answer.** Nineteen of 41 age-related diseases share a general genetic factor, and 17 of them also belong to one or two of four narrower
factors: Cardio-Renal-Metabolic, Smoking-related, Structural & Arrhythmic Cardiac, and Other. This bifactor model has a
comparative fit index (CFI) of 0.883 and a standardized root mean square residual (SRMR) of 0.063 on the full genome. The general factor and the first three
narrower factors appear in FinnGen alone and in the Million Veteran Program (MVP) alone; the factor called Other does not hold in MVP. The model is frozen. Its factor GWAS finds 335 loci for the general factor, 194 of them without heterogeneity, and
354 for the four domains, 123 without heterogeneity. It has not been tested in UK Biobank.

**Which variants were used.** The model and all its refits are estimated by LD-score regression from about 1.2 million HapMap3 variants, the standard set for
that method. The factor GWAS then keeps the model fixed and estimates the effect of each of 7,168,606 variants on the five factors.

## Findings

**Heritability** ([tables/heritability.csv](tables/heritability.csv)). Thirty-four of the 41 diseases had a heritability *Z* of at least 4. The other seven are
dementia, vascular bowel disease, and cancers of the brain, mouth, ovary, pancreas and stomach.

**Genetic correlations** (figure `genetic_correlations`). Across the 34 diseases the median genetic correlation is 0.10
(interquartile range 0.01 to 0.21), and 203 of 561 differ from zero at *P* < 8.9 × 10⁻⁵ (two-sided Wald test, Bonferroni correction). Fifteen
diseases, nine of them cancers, correlate with the others at a mean of 0.10 or less and are not in the model. Among the other 19 the median is 0.24
(0.16 to 0.34), and 131 of 171 differ from zero at *P* < 2.9 × 10⁻⁴.

**Factor model** ([tables/candidate_models.csv](tables/candidate_models.csv); the structure as a path diagram in figure `factor_structure`; loadings with
confidence intervals in figure `factor_loadings` and [factor_loadings.data.csv](factor_loadings.data.csv)). The bifactor model fitted better than the three others.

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

**Check of the factor GWAS** ([tables/gwas_check.csv](tables/gwas_check.csv)). Genomic SEM's own estimates (userGWAS) were computed for about 22,000 variants
per fit, a random 20,000 and the 2,000 strongest. Against them the direct solution has a slope of 1.0000 and *Z* statistics correlated at 0.999998 or above,
for the domains estimated with all five factors and for the general factor estimated alone, and the same variants are heterogeneous (*Q*SNP *P* < 5 × 10⁻⁸).
Genomic SEM's newer analytic option, on the same variants, agrees less closely: slopes 1.001 to 1.016, and up to 43 variants per factor on the other
side of genome-wide significance, against at most one ([checks/analytic_option_comparison.tsv](checks/analytic_option_comparison.tsv)).

**Why the general factor is estimated alone** ([checks/general_factor_readings.tsv](checks/general_factor_readings.tsv)). Estimated together with the domains,
the general factor's GWAS had a genetic correlation of 0.68 with the factor of the model, 57% of its genetic signal belonged to single diseases (benign
colorectal neoplasm 21%, osteoarthritis 14%), and its LD-score correlations with the 19 diseases departed from their loadings by 0.15 on average.
Estimated alone: 0.82, 12% and 0.08. Its effective sample size rose from 9,532 to 39,086.

**Loci** ([tables/factor_loci.csv](tables/factor_loci.csv)). Loci at *P* < 5 × 10⁻⁸, clumped at *r*² < 0.1 within 500 kb. A locus is heterogeneous if its
lead variant or a variant in LD with it fails the factor's *Q*SNP test, or, for a domain, the test across all 19 diseases. The last two columns refit
each locus with each of the factor's diseases left out in turn and give the weakest result.

| Factor | Loci | Without heterogeneity | Of those, *P* < 0.05 whichever disease is left out | Of those, *P* < 5 × 10⁻⁸ whichever disease is left out |
|---|---|---|---|---|
| General | 335 | 194 | 194 | 74 |
| Cardio-Renal-Metabolic | 142 | 70 | 70 | 9 |
| Smoking-related | 42 | 10 | 10 | 2 |
| Structural & Arrhythmic Cardiac | 129 | 37 | 37 | 6 |
| Other | 41 | 6 | 6 | 0 |

- The strongest single-disease loci are heterogeneous for the general factor: *FTO*, *CDKN2B*, *PITX2*, *LPA* and *TCF7L2*. They appear in the domains:
  *TCF7L2*, *CDKAL1* and *SLC30A8* in Cardio-Renal-Metabolic; *PITX2*, *ZFHX3*, *LPA*, *LDLR* and *PCSK9* in Structural & Arrhythmic Cardiac;
  *CHRNA5* in Smoking-related. Each of these also fails its domain's own heterogeneity test.
- The general factor's strongest loci without heterogeneity lie near *MAML3*, *MSANTD1*, *ANAPC4*, *DCAF5*, *KIF18A*, *CRTC1* and *DRD2*
  (nearest gene, not a causal assignment).
- The domains' loci without heterogeneity include *IRS1*, *GRB14* and *CDKN1C* (Cardio-Renal-Metabolic), *CHRNA4* and *DBH* (Smoking-related), and *SCN5A*
  (Structural & Arrhythmic Cardiac).

**Allele orientation.** At the 1,534 A/T and C/G variants where GRCh37 and GRCh38 run on opposite strands, effects were re-signed (Methods). Against allele
frequencies in 1000 Genomes Europeans, 1,293 of those testable agree after re-signing and 9 do not. Elsewhere, 110 of 931,222 testable A/T and C/G variants
look inverted, against 26 of 860,226 other variants. The 302 A/T and C/G variants whose frequency disagrees with 1000 Genomes are listed with the release
files; none is genome-wide significant.

**The factor GWAS against LD-score regression.** Without their heterogeneous variants, every factor GWAS has an LD-score intercept near 1, so its
inflation is polygenic signal; the general factor's is below 1, so its standard errors are if anything conservative. Each factor's genetic
correlation with its diseases tracks their loadings, except for the domain "Other": its GWAS correlates 0.68 (SE 0.04) with benign prostatic
hyperplasia, the disease with the smallest loading on it (0.29), and 0.19 to 0.35 with the other three (loadings 0.28 to 0.48). It reflects benign
prostatic hyperplasia more than its loadings imply. The model makes the five factors independent; their GWAS are nearly so for the general factor (genetic correlation
0.02 to 0.16 with each domain) but not among the domains (0.23 to 0.38). Heterogeneity is itself heritable: LD-score regression of the *Q*SNP
statistics gives a heritability *Z* of 14.7 to 30.6 across the five factors.

| Factor | Mean χ² | LD-score intercept (SE) | Heritability *Z* | Correlation of disease rg with loading (diseases) |
|---|---|---|---|---|
| General factor | 2.20 | 0.935 (0.014) | 38.5 | 0.92 (19) |
| Cardio-Renal-Metabolic | 1.44 | 1.012 (0.013) | 19.3 | 0.91 (7) |
| Smoking-related | 1.30 | 0.990 (0.011) | 17.8 | 0.94 (4) |
| Structural & Arrhythmic Cardiac | 1.39 | 1.003 (0.013) | 18.3 | 0.86 (5) |
| Other | 1.31 | 1.028 (0.010) | 17.3 | −0.55 (4) |

**Genes and tissues.** The general factor's genes are expressed in the brain: all 12 tissues past Bonferroni correction in MAGMA are brain regions
or the pituitary (top: cerebellum, *P* = 1.1 × 10⁻¹⁷), and all 11 tissues at a false discovery rate of 5% in LDSC-SEG are brain regions (top:
anterior cingulate cortex, *P* = 6.0 × 10⁻⁹). Its 479 genes past Bonferroni include *MAML3*, *DRD2*, *CMIP*, *DCC* and *SCN1A*; its leading gene sets
are neurogenesis and the generation of neurons (215 sets at 5% FDR). The domains point to their diseases' biology: Smoking-related to nicotinic
receptor genes (*CHRNB4*, *CHRNA3*, *CHRNA4*; 25 genes; nicotinic receptor gene sets); Structural & Arrhythmic Cardiac to lipid genes (*PCSK9*, *LIPC*;
109 genes; lipoprotein and triglyceride metabolism) and smooth-muscle-rich tissues (uterus, arteries, oesophageal muscle; 12 tissues);
Cardio-Renal-Metabolic to *HMGA2*, *TSPAN8*, *COBLL1* and *SMAD3* (171 genes; 4 tissues in MAGMA, stomach and colon in LDSC-SEG). "Other" has 16
genes and no tissue. Partitioned heritability is enriched in evolutionarily conserved sequence for every factor (35, 27, 20, 32 and 9 baselineLD
annotations at 5% FDR).

**Transcriptome-wide association.** Across the 47 GTEx tissues, predicted expression of 441 genes is associated with the general factor (1,939
gene-tissue pairs past Bonferroni correction), 185 with Cardio-Renal-Metabolic (805 pairs), 27 with Smoking-related (44), 112 with Structural &
Arrhythmic Cardiac (248) and 13 with Other (24). They repeat the domains' gene-level signals: *SMAD3* and *IRS1* (Cardio-Renal-Metabolic), *CHRNA2*
and *CHRNA3* (Smoking-related), *PCSK9* and *LIPC* (Structural & Arrhythmic Cardiac). Fewer gene models could be tested for the general factor
(260,699, against about 292,000 for each domain), in line with its heterogeneity filter removing more variants (8.3%, against 3.6% to 3.9%). The
joint, conditional step failed for 4 of the tissue-chromosome pairs with significant genes; their marginal associations stand.

## What the results do not show

The even chromosomes informed the development of the model, so its fit there is not an independent test; the replication in UK Biobank
will be. The general factor may partly reflect contact with health care, since no unrelated diseases are in the model. Loci are clumped, not yet fine-mapped, and nearest genes are not causal genes. No polygenic score exists yet. The
factor GWAS lacks variants on stretches where GRCh37 and GRCh38 run on opposite strands, apart from A/T and C/G variants (Methods).
