# Results: genetic factor structure of age-related disease, estimated outside UK Biobank

**Answer.** Nineteen of 41 age-related diseases share a general genetic factor, and 17 of them also belong to one or two of four narrower
factors: Cardio-Renal-Metabolic, Smoking-related, Structural & Arrhythmic Cardiac, and Other. This bifactor model has a
comparative fit index (CFI) of 0.882 and a standardized root mean square residual (SRMR) of 0.077 on the even chromosomes, and 0.883
and 0.063 on the full genome. The model is frozen. Its factor GWAS is running, and it has not been tested in UK Biobank.

## Findings

**Heritability.** Thirty-four of the 41 diseases had a heritability *Z* of at least 4 (Table 1). The other seven are dementia, vascular
bowel disease, and cancers of the brain, mouth, ovary, pancreas and stomach.

**Genetic correlations** (figure `genetic_correlations`). Across the 34 diseases the median genetic correlation is 0.10
(interquartile range 0.01 to 0.21), and 203 of 561 differ from zero at *P* < 8.9 × 10⁻⁵ (two-sided Wald test, Bonferroni correction). Fifteen
diseases, nine of them cancers, correlate with the others at a mean of 0.10 or less and are not in the model. Among the other 19 the median is 0.24
(0.16 to 0.34), and 131 of 171 differ from zero at *P* < 2.9 × 10⁻⁴.

**Factor model** (Tables 2 and 3, figure `factor_loadings`). The bifactor model fitted better than one factor, correlated factors or a hierarchical model.
Every disease loads on the general factor, from 0.67 for chronic obstructive pulmonary disease to 0.20 for benign prostatic hyperplasia. Four narrower factors add to it:

- *Cardio-Renal-Metabolic:* type 2 diabetes, chronic kidney disease, peripheral arterial disease, ischaemic heart disease, stroke, gout and gallstones.
- *Smoking-related:* lung cancer, chronic obstructive pulmonary disease, oesophageal cancer and peripheral arterial disease.
- *Structural & Arrhythmic Cardiac:* valvular heart disease, atrial fibrillation, cardiomyopathy, ischaemic heart disease and stroke.
- *Other:* intestinal obstruction, upper digestive disease, benign prostatic hyperplasia and osteoarthritis.

Ischaemic heart disease, stroke and peripheral arterial disease belong to two. Kidney cancer and benign colorectal neoplasm load on the general factor
only. The names are ours; the data give only the membership.

**Development of the model.** It was developed in an exploratory way. A first set of candidates, which allowed each disease one narrower factor, fitted less well (best:
bifactor, 20 diseases, CFI 0.849, SRMR 0.086 on the even chromosomes).

**Table 1. Heritability of the diseases, and which are in the model.**

| Disease | Effective sample size | Heritability (95% CI) | *Z* | LD-score intercept | Outcome |
|---|---|---|---|---|---|
| Osteoarthritis | 830,546 | 0.104 (0.098 to 0.110) | 34.1 | 1.253 | in the model |
| Chronic obstructive pulmonary disease | 446,058 | 0.152 (0.142 to 0.162) | 29.7 | 1.233 | in the model |
| Type 2 diabetes | 756,553 | 0.273 (0.255 to 0.292) | 28.8 | 1.613 | in the model |
| Ischaemic heart disease | 729,024 | 0.142 (0.131 to 0.153) | 25.8 | 1.351 | in the model |
| Peripheral arterial disease | 246,707 | 0.106 (0.097 to 0.116) | 22.6 | 1.150 | in the model |
| Kidney stones | 234,632 | 0.141 (0.128 to 0.153) | 21.8 | 1.199 | mean genetic correlation 0.10 or less |
| Chronic kidney disease | 316,929 | 0.092 (0.084 to 0.101) | 21.7 | 1.179 | in the model |
| Stroke | 301,337 | 0.053 (0.048 to 0.059) | 19.0 | 1.081 | in the model |
| Benign prostatic hyperplasia | 528,508 | 0.081 (0.072 to 0.089) | 18.5 | 1.229 | in the model |
| Atrial fibrillation | 498,463 | 0.173 (0.154 to 0.192) | 18.1 | 1.310 | in the model |
| Gout | 219,115 | 0.163 (0.145 to 0.181) | 18.1 | 1.214 | in the model |
| Valvular heart disease | 273,931 | 0.065 (0.058 to 0.072) | 17.2 | 1.103 | in the model |
| Upper digestive disease | 259,389 | 0.052 (0.046 to 0.058) | 16.9 | 1.070 | in the model |
| Benign colorectal neoplasm | 529,496 | 0.060 (0.052 to 0.067) | 16.2 | 1.223 | in the model |
| Genital prolapse | 101,549 | 0.148 (0.130 to 0.166) | 16.1 | 1.093 | mean genetic correlation 0.10 or less |
| Cardiomyopathy | 130,729 | 0.084 (0.073 to 0.095) | 15.5 | 1.099 | in the model |
| Lung cancer | 95,139 | 0.079 (0.068 to 0.089) | 14.4 | 1.090 | in the model |
| Gallstones | 273,814 | 0.081 (0.069 to 0.093) | 13.4 | 1.154 | in the model |
| Prostate cancer | 244,584 | 0.173 (0.147 to 0.199) | 13.0 | 1.296 | mean genetic correlation 0.10 or less |
| Psoriasis | 130,284 | 0.112 (0.095 to 0.129) | 12.8 | 1.118 | mean genetic correlation 0.10 or less |
| Breast cancer | 118,246 | 0.117 (0.098 to 0.136) | 12.1 | 1.120 | mean genetic correlation 0.10 or less |
| Hernia | 486,990 | 0.086 (0.072 to 0.101) | 11.9 | 1.195 | mean genetic correlation 0.10 or less |
| Parkinson's disease | 62,468 | 0.065 (0.053 to 0.077) | 10.6 | 1.043 | mean genetic correlation 0.10 or less |
| Colorectal cancer | 93,557 | 0.065 (0.053 to 0.077) | 10.2 | 1.088 | mean genetic correlation 0.10 or less |
| Bladder cancer | 66,136 | 0.064 (0.050 to 0.077) | 9.1 | 1.088 | mean genetic correlation 0.10 or less |
| Melanoma | 77,006 | 0.082 (0.063 to 0.100) | 8.8 | 1.076 | mean genetic correlation 0.10 or less |
| Thyroid cancer | 27,401 | 0.116 (0.089 to 0.144) | 8.4 | 1.014 | mean genetic correlation 0.10 or less |
| Kidney cancer | 42,749 | 0.066 (0.049 to 0.083) | 7.6 | 1.042 | in the model |
| Pulmonary fibrosis | 39,771 | 0.070 (0.051 to 0.088) | 7.5 | 1.063 | mean genetic correlation 0.10 or less |
| Non-Hodgkin lymphoma | 50,875 | 0.044 (0.030 to 0.057) | 6.3 | 1.044 | mean genetic correlation 0.10 or less |
| Uterine cancer | 17,101 | 0.099 (0.065 to 0.133) | 5.7 | 1.026 | mean genetic correlation 0.10 or less |
| Intestinal obstruction | 85,258 | 0.024 (0.016 to 0.032) | 5.7 | 1.035 | in the model |
| Multiple myeloma | 14,931 | 0.076 (0.048 to 0.105) | 5.2 | 1.018 | mean genetic correlation 0.10 or less |
| Oesophageal cancer | 14,236 | 0.066 (0.037 to 0.094) | 4.5 | 1.030 | in the model |
| Dementia | 100,242 | 0.045 (0.022 to 0.068) | 3.8 | 1.109 | heritability too uncertain (*Z* below 4) |
| Oral cancer | 26,184 | 0.028 (0.011 to 0.045) | 3.2 | 1.022 | heritability too uncertain (*Z* below 4) |
| Ovarian cancer | 12,419 | 0.062 (0.020 to 0.104) | 2.9 | 1.010 | heritability too uncertain (*Z* below 4) |
| Pancreatic cancer | 21,753 | 0.033 (0.010 to 0.056) | 2.9 | 1.038 | heritability too uncertain (*Z* below 4) |
| Brain cancer | 15,467 | 0.037 (0.010 to 0.064) | 2.7 | 1.013 | heritability too uncertain (*Z* below 4) |
| Vascular bowel disease | 20,409 | 0.020 (0.000 to 0.040) | 2.0 | 1.018 | heritability too uncertain (*Z* below 4) |
| Stomach cancer | 13,725 | 0.018 (-0.011 to 0.046) | 1.2 | 1.022 | heritability too uncertain (*Z* below 4) |

**Table 2. Candidate models, fitted to the same 19 diseases.**

| Model | Chromosomes | CFI | SRMR | χ² | d.f. |
|---|---|---|---|---|---|
| One factor | even | 0.698 | 0.109 | 1,759 | 152 |
| Correlated factors | even | 0.852 | 0.077 | 929 | 143 |
| Hierarchical | even | 0.849 | 0.083 | 948 | 145 |
| **Bifactor** | even | **0.882** | **0.077** | 758 | 132 |
| **Bifactor, frozen** | all | **0.883** | **0.063** | 1,202 | 132 |

**Table 3. Standardized loadings of the locked model (95% CI), full genome.**

| Disease | General factor | Cardio-Renal-Metabolic | Smoking-related | Structural & Arrhythmic Cardiac | Other |
|---|---|---|---|---|---|
| Peripheral arterial disease | 0.61 (0.56 to 0.66) | 0.45 (0.39 to 0.52) | 0.20 (0.14 to 0.26) |  |  |
| Stroke | 0.60 (0.54 to 0.65) | 0.33 (0.26 to 0.40) |  | 0.34 (0.26 to 0.41) |  |
| Ischaemic heart disease | 0.57 (0.53 to 0.61) | 0.40 (0.35 to 0.45) |  | 0.37 (0.32 to 0.43) |  |
| Chronic kidney disease | 0.49 (0.44 to 0.53) | 0.52 (0.46 to 0.58) |  |  |  |
| Type 2 diabetes | 0.47 (0.43 to 0.50) | 0.56 (0.50 to 0.62) |  |  |  |
| Gallstones | 0.42 (0.36 to 0.47) | 0.18 (0.12 to 0.25) |  |  |  |
| Gout | 0.39 (0.35 to 0.44) | 0.26 (0.21 to 0.31) |  |  |  |
| Chronic obstructive pulmonary disease | 0.67 (0.63 to 0.70) |  | 0.56 (0.47 to 0.66) |  |  |
| Lung cancer | 0.33 (0.27 to 0.40) |  | 0.80 (0.66 to 0.94) |  |  |
| Oesophageal cancer | 0.31 (0.19 to 0.43) |  | 0.43 (0.28 to 0.59) |  |  |
| Cardiomyopathy | 0.60 (0.54 to 0.65) |  |  | 0.47 (0.39 to 0.55) |  |
| Atrial fibrillation | 0.42 (0.39 to 0.46) |  |  | 0.52 (0.46 to 0.58) |  |
| Valvular heart disease | 0.32 (0.27 to 0.37) |  |  | 0.62 (0.55 to 0.70) |  |
| Osteoarthritis | 0.55 (0.51 to 0.59) |  |  |  | 0.28 (0.20 to 0.37) |
| Upper digestive disease | 0.53 (0.47 to 0.58) |  |  |  | 0.47 (0.33 to 0.62) |
| Intestinal obstruction | 0.50 (0.40 to 0.61) |  |  |  | 0.48 (0.27 to 0.69) |
| Benign prostatic hyperplasia | 0.20 (0.16 to 0.25) |  |  |  | 0.29 (0.19 to 0.40) |
| Benign colorectal neoplasm | 0.44 (0.40 to 0.48) |  |  |  |  |
| Kidney cancer | 0.31 (0.23 to 0.38) |  |  |  |  |

## What the results do not show

The even chromosomes informed the development of the model, so its fit there is not an independent test; the replication in UK Biobank
will be. The general factor may partly reflect contact with health care, since no unrelated diseases are in the model. No variant has yet been tested
for association with a factor, and no polygenic score exists.
