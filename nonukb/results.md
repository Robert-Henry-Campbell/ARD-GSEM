# Results: genetic factor structure of age-related disease, estimated outside UK Biobank

**Answer.** There is no answer yet. The FinnGen and MVP data are assembled and checked, and the All of Us data
were received on 15 December 2026, but no genetic
covariance matrix of the candidate diseases, factor model or factor GWAS has been estimated, and no
polygenic score has been evaluated.

Methods are in [methods.md](methods.md).

**Findings.** What exists so far describes the data and tests the processing. It does not bear on
the question.

**Table 1. Candidate diseases and the cohorts available for each.**

| | Candidate diseases |
|---|---|
| All candidates | 49 |
| With a FinnGen GWAS | 49 |
| With an MVP GWAS (phenotype paired by FinnGen / by us) | 43 (31 / 12) |
| With an All of Us phenotype matched, all present in its phenotype list; data received on 15 December 2026, not yet checked | 47 |
| Phenotype in three cohorts / two / FinnGen alone | 43 / 4 / 2 |
| Limited to one sex (men / women) | 6 (2 / 4) |
| Forecast to reach heritability *Z* ≥ 4: expected / uncertain / unlikely | 35 / 13 / 1 |

MVP, Million Veteran Program. The effective sample size of FinnGen and MVP together has a median
of 108,807 over the 49 candidates (interquartile range 38,735 to 226,095; range 9,258 to 671,981).
The forecast comes from sample size alone and excludes no candidate; entry is decided on the
measured heritability.

**Table 2. Checks of the data processing.**

| Check | Data | *n* | Result |
|---|---|---|---|
| Our meta-analysis reproduces FinnGen's published one | Type 2 diabetes; FinnGen and three MVP groups | 300,000 variants | Median absolute difference in effect 2 × 10⁻⁶ |
| Our processing of MVP reproduces FinnGen's MVP columns | Gout; the MVP analysis FinnGen used | 8,514,512 variants | Every variant reproduced; effect correlation 0.999999, slope 1.00000; median ratio of standard errors 1.0000 |
| MVP's two analyses agree | Chronic obstructive pulmonary disease | 8,361,688 shared variants, 7,983 of them significant in the earlier analysis | Correlation of *z* statistics 0.988; at the significant variants, effect correlation 0.9955, slope 0.974, none of opposite sign |
| A phenotype we paired points the same way in both cohorts | Benign prostatic hyperplasia; chronic obstructive pulmonary disease (the latter with MVP's earlier analysis) | 3,926 and 1,927 variants significant in FinnGen | Same sign in MVP at 98.3% and 93.5% |
| The closed-form factor GWAS reproduces Genomic SEM's | The earlier UK Biobank model, four factors | 25,000 variants | Correlation of *z* statistics 0.99997 to 1.00000; slope of estimates 0.997 to 1.000 |

*n*, variants. Significant means *P* < 5 × 10⁻⁸ (two-sided). No test was run for these checks.

**Pilot analyses.** Four diseases were analysed before the rules in the Methods were fixed, with
the MVP analysis held in FinnGen's files. They are exploratory.

**Table 3. Pilot genetic correlations under the two ways of combining FinnGen and MVP.**

| Pair | European-ancestry cohorts only, *r*g (95% CI) | FinnGen's published meta-analysis, *r*g |
|---|---|---|
| Atrial fibrillation – ischaemic heart disease | 0.392 (0.351 to 0.433) | 0.392 |
| Atrial fibrillation – type 2 diabetes | 0.245 (0.208 to 0.282) | 0.240 |
| Atrial fibrillation – gout | 0.250 (0.209 to 0.291) | 0.252 |
| Ischaemic heart disease – type 2 diabetes | 0.470 (0.431 to 0.509) | 0.463 |
| Ischaemic heart disease – gout | 0.302 (0.261 to 0.343) | 0.301 |
| Type 2 diabetes – gout | 0.313 (0.276 to 0.350) | 0.308 |

*r*g, genetic correlation from LD-score regression at 1.2 million HapMap3 variants; 95% CI from the
block-jackknife standard error. FinnGen's published meta-analysis includes MVP's African- and
Hispanic-ancestry groups. Liability-scale heritability was 7 to 19% lower with it (0.128 to 0.234
against 0.147 to 0.277), and heritability *Z* was 15 to 27 with both.

Between FinnGen and MVP, the same disease had a genetic correlation of 0.80 (95% CI 0.68 to 0.92)
for atrial fibrillation, 0.91 (0.81 to 1.01) for ischaemic heart disease, 0.79 (0.67 to 0.91) for
gout and 0.90 (0.80 to 1.00) for type 2 diabetes. The genetic correlation of atrial fibrillation
with ischaemic heart disease was 0.49 (0.43 to 0.55) in FinnGen, 0.34 (0.28 to 0.40) in MVP and 0.30
(0.22 to 0.38) in Pan-UK Biobank, and 0.39 with FinnGen and MVP combined.

**Figures.** None yet.

**What the results do not show.**
- Anything about the factor structure, the factor GWAS or prediction in UK Biobank. None has been
  run.
- Whether the phenotypes we paired measure the same disease across cohorts. Two were checked for
  direction of effect only; the genetic correlation between cohorts is still to be estimated for
  every disease.
- Which candidates will enter the model. The forecast is not a result.
- What All of Us adds. Its summary statistics were received on 15 December 2026 and are not yet
  checked, so its case counts are not known.
- The pilot covers four diseases and used MVP's earlier analysis, so its estimates are not those of
  the final data.
