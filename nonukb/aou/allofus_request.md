# All by All summary statistics: 61 disease phenotypes, European-ancestry group

This list names the phenotypes for a large-download request from the All of Us Researcher Workbench. It asks for aggregate association statistics only. It contains no participant-level data.

## What is requested

- **Source:** the All by All tables (Controlled Tier), genome-wide single-variant association results (the ACAF variant set). The exome and gene-based results are not requested.
- **Ancestry group:** European (EUR) only. The cross-ancestry meta-analysis is not requested.
- **Phenotypes:** the 61 phecodeX phenotypes in the table below (54 for the main analysis, 7 for a pre-specified extended analysis).
- **Per variant:** chromosome, position (GRCh38), reference allele, alternate allele, effect allele, effect size (beta), standard error, p-value, and effect-allele frequency in the EUR analysis sample.
- **Per phenotype:** the number of cases and the number of controls in the EUR analysis.
- **Variant filter:** minor-allele frequency of at least 0.5% in the EUR analysis sample.
- **Not requested:** allele counts or allele frequencies by case status, or any statistic for a group of 20 or fewer participants.
- **Approximate size:** 10 million variants per phenotype, about 0.25 GB compressed each, about 15 GB in total.

## Purpose

Fixed-effect inverse-variance-weighted meta-analysis with publicly released European-ancestry GWAS summary statistics for the same diseases (FinnGen release 12 and the Million Veteran Program), followed by genomic structural equation modelling of age-related diseases.

## Phenotypes

Codes and descriptions are those of phecodeX version 1.0 (Shuey et al., Bioinformatics 2023). Six phenotypes are specific to one sex.

| # | phecodeX code | phecodeX description | Category | Sex | Analysis |
|---|---|---|---|---|---|
| 1 | EM_202.2 | Type 2 diabetes | Endocrine/Metabolic | Both | Main |
| 2 | CV_404 | Ischemic heart disease | Cardiovascular | Both | Main |
| 3 | GI_511 | Gastro-esophageal reflux disease [GERD] | Gastrointestinal | Both | Main |
| 4 | GI_520 | Hernia | Gastrointestinal | Both | Main |
| 5 | CA_136.4 | Benign neoplasm of colon, rectum, anus and anal canal | Neoplasms | Both | Main |
| 6 | CV_416.2 | Atrial fibrillation and flutter | Cardiovascular | Both | Main |
| 7 | GI_550.1 | Gallstones [Cholelithiasis] | Gastrointestinal | Both | Main |
| 8 | CV_413 | Heart valve disorders | Cardiovascular | Both | Main |
| 9 | MS_703.1 | Gout | Musculoskeletal | Both | Main |
| 10 | GU_602.1 | Benign prostatic hyperplasia | Genitourinary | Male | Main |
| 11 | GI_513 | Peptic ulcer | Gastrointestinal | Both | Main |
| 12 | CA_105.1 | Malignant neoplasm of the breast, female | Neoplasms | Female | Main |
| 13 | RE_474 | Chronic obstructive pulmonary disease [COPD] | Respiratory | Both | Main |
| 14 | CA_102.1 | Malignant neoplasm of the of bronchus and lung | Neoplasms | Both | Main |
| 15 | GU_623 | Pelvic organ prolapse and fistulas | Genitourinary | Female | Main |
| 16 | CA_107.2 | Malignant neoplasm of the prostate | Neoplasms | Male | Main |
| 17 | NS_324.11 | Parkinson's disease (Primary) | Neurological | Both | Main |
| 18 | CA_101.41 | Colorectal cancer | Neoplasms | Both | Main |
| 19 | GU_582.2 | Chronic kidney disease | Genitourinary | Both | Main |
| 20 | CV_431.1 | Stroke | Cardiovascular | Both | Main |
| 21 | NS_328.1 | Dementias | Neurological | Both | Main |
| 22 | CV_436.2 | Atherosclerosis of the extremities | Cardiovascular | Both | Main |
| 23 | NS_333.1 | Sleep apnea | Neurological | Both | Main |
| 24 | EM_236.1 | Obesity | Endocrine/Metabolic | Both | Main |
| 25 | EM_239 | Hyperlipidemia | Endocrine/Metabolic | Both | Main |
| 26 | EM_200.12 | Hypothyroidism (not specified as secondary) | Endocrine/Metabolic | Both | Main |
| 27 | GI_523 | Diverticular disease [Bowel diverticulosis] | Gastrointestinal | Both | Main |
| 28 | RE_475 | Asthma | Respiratory | Both | Main |
| 29 | CV_439 | Hemorrhoids | Cardiovascular | Both | Main |
| 30 | RE_468 | Pneumonia | Respiratory | Both | Main |
| 31 | MS_718.4 | Low back pain | Musculoskeletal | Both | Main |
| 32 | GU_585 | Kidney stone disease | Genitourinary | Both | Main |
| 33 | DE_664.4 | Psoriasis | Dermatological | Both | Main |
| 34 | GI_514.2 | Intestinal obstruction | Gastrointestinal | Both | Main |
| 35 | ID_052.32 | Herpes zoster | Infections | Both | Main |
| 36 | GI_554.11 | Acute pancreatitis | Gastrointestinal | Both | Main |
| 37 | GI_522.9 | Gastritis | Gastrointestinal | Both | Main |
| 38 | CV_414 | Cardiomyopathy | Cardiovascular | Both | Main |
| 39 | CA_108.5 | Malignant neoplasm of the bladder | Neoplasms | Both | Main |
| 40 | CA_122.2 | Non-Hodgkin lymphoma | Neoplasms | Both | Main |
| 41 | CA_108.41 | Malignant neoplasm of kidney, except pelvis | Neoplasms | Both | Main |
| 42 | RE_481.4 | Pulmonary fibrosis | Respiratory | Both | Main |
| 43 | CV_430.1 | Nontraumatic subarachnoid hemorrhage | Cardiovascular | Both | Main |
| 44 | CA_103.1 | Melanomas of skin | Neoplasms | Both | Main |
| 45 | CA_110.1 | Malignant neoplasm of the thyroid | Neoplasms | Both | Main |
| 46 | CA_101.8 | Malignant neoplasm of the pancreas | Neoplasms | Both | Main |
| 47 | GI_517 | Vascular disorders of intestine | Gastrointestinal | Both | Main |
| 48 | CA_101.2 | Malignant neoplasm of stomach | Neoplasms | Both | Main |
| 49 | CA_106.21 | Malignant neoplasm of endometrium | Neoplasms | Female | Main |
| 50 | CA_101.1 | Malignant neoplasm of the esophagus | Neoplasms | Both | Main |
| 51 | CA_109.3 | Malignant neoplasm of brain | Neoplasms | Both | Main |
| 52 | CA_106.3 | Malignant neoplasm of the ovary | Neoplasms | Female | Main |
| 53 | CA_100.1 | Malignant neoplasm of the oral cavity | Neoplasms | Both | Main |
| 54 | CA_123 | Multiple myeloma and malignant plasma cell neoplasms | Neoplasms | Both | Main |
| 55 | CV_401 | Hypertension | Cardiovascular | Both | Extended |
| 56 | CV_424 | Heart failure | Cardiovascular | Both | Extended |
| 57 | CV_444.11 | Varicose veins of lower extremities | Cardiovascular | Both | Extended |
| 58 | CV_440.3 | Pulmonary embolism | Cardiovascular | Both | Extended |
| 59 | CV_438.1 | Aortic aneurysm and ectasia | Cardiovascular | Both | Extended |
| 60 | CA_103.2 | Keratinocyte carcinoma | Neoplasms | Both | Extended |
| 61 | MS_726.1 | Osteoporosis | Musculoskeletal | Both | Extended |
