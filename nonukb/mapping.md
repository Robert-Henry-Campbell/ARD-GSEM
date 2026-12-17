# Mapping record

How each disease got its phenotype in each biobank: the published maps used, whether that fits each biobank's own
guidance, the checks, and every judgement about a bad match or an implausible code.

**Kept current.** Any new judgement is entered in section 4 the day it is made, with its reason and who made it. The
scripts apply the same judgements; if this file and a script disagree, one of them is wrong.

## 1. The maps

Everything is matched through ICD diagnosis codes. No OMOP or SNOMED map is used.

| Link | Published map | Version used | What the biobank itself used |
|---|---|---|---|
| Age-related disease to ICD-10 | Global Burden of Disease (GBD) table of causes and their ICD-10 codes | GBD 2021 (confirmed by Robert, 16 December 2026) | |
| FinnGen phenotype to ICD-10 | FinnGen's endpoint definitions | Release 12 (May 2023); release 13 (August 2025) for peripheral arterial disease only | The same files |
| MVP phenotype to ICD | Phecode Map 1.2: WHO ICD-10 and US ICD-10-CM lists (Wu et al. 2019, doi:10.2196/14325) | PheWAS R package copy | Phecodes from US ICD-9 and ICD-10 codes; FinnGen also used Map 1.2 for them |
| All of Us phenotype to ICD | PhecodeX: WHO and US lists (Shuey et al. 2023, doi:10.1093/bioinformatics/btad655) | 1.0 | PhecodeX. Their methods do not give the version; their code list has a code that exists only in 1.0 and none that exists only in 1.1 |
| FinnGen phenotype to MVP phenotype | FinnGen's published pairs | Release 12 | Used for 26 of the 38 MVP matches |
| How common each code is (weights) | Counts of hospital diagnoses in UK Biobank, aggregate | | No genotype, GWAS or model of UK Biobank is read |
| FinnGen phenotype to UK Biobank (replication GWAS, after the freeze) | FinnGen's endpoint definitions, read as for the matching, expanded to UK Biobank's ICD-10 coding 19 | As above; `map_draft/ukb_indicator_map.tsv` (459 codes, 19 diseases), built 17 December 2026 by `scripts/build_ukb_indicator_map.py` | |

GBD's list only picks the phenotype. What is analysed is the phenotype's own definition in each biobank.

## 2. Each biobank's guidance, and ours

| Source | What it says | What we do |
|---|---|---|
| FinnGen, release 12 notes | Pairs a FinnGen and an MVP phenotype if their ICD-10 lists are identical, or if more than 90% of FinnGen participants are shared. Warns that weak agreement of effects, or many heterogeneous hits, can mean mismatched phenotypes | Same measure (shared codes over all codes), lower bar: 0.5. Their second test needs participant data. Their own pairs are used as published. Their two warning signs will be reported for every match |
| MVP (dbGaP notes; Verma et al. 2024, doi:10.1126/science.adj1182) | Case: two or more codes. Control: none. (Stated for its earlier run, and not among the changes listed for the published one.) Diseases of one sex analysed in that sex. The genetic-ancestry run is the published one. Phecodes are efficient but "could be more precise for most phenotypes" | Used as published |
| All of Us (Lu et al. 2026, doi:10.64898/2026.05.08.26350964, supplement) | Case: two or more codes. At least 200 cases. A disease with over 90% of cases in one sex is analysed in that sex. Their own matching to UK Biobank needs r² of at least 0.8 between two phenotypes in the same people. Two phecodeX phenotypes failed their quality control | Used as released. Neither failed phenotype is ours. The r² test needs participant data |
| The authors of the phecode maps | The ICD-10 lists are "beta", made largely by automatic translation. The same name in 1.2 and X can hold different codes. Excluding related diagnoses from controls brings no general benefit | Both lists of each group are scored, groups are compared code by code and never by name, and every match is reviewed by hand |
| UK Biobank | Held out | After the freeze, the FinnGen phenotype's ICD-10 list is applied to each participant's diagnoses |

**Where a reviewer could press.** Our bar for a match is lower than the one FinnGen or All of Us set for themselves. The
answers are section 3, the genetic correlation between cohorts for every match (a cohort is left out if it is
confidently below 0.8), and a refit that keeps only close matches, overlap of at least 0.8 (decided 16 December).

## 3. Checks

| Check | Result |
|---|---|
| Known answer: FinnGen's 330 published pairs, 327 of which can be scored | Our rule picks the same MVP phenotype for 306 (94%); theirs is in our top three for 325; 304 (93%) score at least 0.5 |
| Code frequencies from US clinics (MVP case counts) in place of UK hospital counts | The same match is best for 31 of 37 (MVP) and 37 of 39 (All of Us). The differences were read one by one. Three were real and are settled (melanoma, bacterial skin disease, intestinal obstruction); the rest are near-ties, narrower groups (colon without rectum) or rare codes given too much weight |
| Codes shared between two diseases in one cohort | No pair shares more than one code, which is now a rule. Three pairs share one code that names both diseases (such as diabetic kidney disease), which is correct |
| ICD-9, which covers US records before October 2015 | The same diseases, with the additions listed in section 4 |
| PhecodeX 1.0 against 1.1, which corrects mapping errors | 47 of the 62 All of Us codes considered are unchanged. The rest gain codes introduced since 2023, or gain or lose one or two minor codes |
| Direction of effect at FinnGen's lead variants | 89% the same over the 90 files checked (MVP 92%, All of Us 87%), dropped matches included |
| Genetic correlation with FinnGen's GWAS of the same disease (16 December; `checks/cohort_agreement.tsv`) | 76 comparisons, median 0.84 (MVP 0.81, All of Us 0.86); three could not be estimated. Two are confidently below 0.8 and are left out (section 4). MVP and All of Us agree with each other more closely than either does with FinnGen, whose controls exclude related diagnoses |

Tables: `checks/mapping_finngen_pairs.tsv`, `checks/mapping_codes.tsv` (every code category added or left out, for every
disease and cohort), `checks/mapping_shared_codes.tsv`, `checks/aligned_files.tsv`. All but the last come from
`scripts/check_mapping.py`.

## 4. Judgements

**Robert's manual review (16 December 2026).** Robert went through all 44 matches one by one on a review page that gave, for each
biobank, the phenotype, its cases and prevalence, the code overlap and the genetic correlation with FinnGen. He agreed with 43 and
dropped one, pruritus. Agreeing on contact dermatitis meant leaving All of Us out of it. His answers are in
`map_draft/review_decisions.tsv`. Known at the time: each disease's
heritability and the agreement between cohorts. Not seen by anyone: a factor, a model, or a correlation between diseases beyond the
four-disease pilot.

**Robert's exclusion criteria (16 December 2026),** applied to GBD's whole list wherever GBD files the cause:

1. No infectious disease.
2. No symptom or sign: diseases only.
3. No disease defined by an exposure, such as silicosis or coal workers' lung.

What each removes is under "Diseases" below; `scripts/build_indicator_list.py` applies them.

**Status:** *decided* by Robert; *proposed* by Claude and waiting for Robert; *accepted*: a known imperfection, kept and
disclosed; *follows from the rule*: what a rule fixed beforehand gives.

### Codes

| Date | Code or list | Judgement | Status |
|---|---|---|---|
| 10 Nov 2026 | GBD's code table has malformed entries | Corrected or dropped one by one, for example `I98.4-ID5.9` dropped and `C8` read as C80. Logged with the age-related disease code map of the UK Biobank GWAS project | Decided |
| 16 Dec | N17, acute kidney injury, in GBD's chronic kidney disease | Left out: it is not chronic. With it, the rule would pick FinnGen's renal failure, acute cases included (overlap 0.84), over chronic kidney disease (0.69) | Decided |
| 16 Dec | Other implausible codes in GBD's lists: type 1 diabetes and raised glucose under diabetes; congenital and inflammatory kidney disease under chronic kidney disease; nappy rash under contact dermatitis; carcinoid syndrome and anal disease under benign bowel tumours; sarcoidosis under lung fibrosis | Not counted. The FinnGen phenotype chosen for each disease does not include them. Full list in `checks/mapping_codes.tsv` | Follows from the rule |
| 16 Dec | WHO list of Phecode Map 1.2 | Misfiles unspecified knee osteoarthritis under "arthropathy NOS", so both code lists are scored and the larger overlap counts | Decided |
| 16 Dec | US lists: "history of" codes (Z85, Z86) in most cancers, stroke and bowel polyps | Kept: a person with a history of a disease has had it. They mattered only for melanoma in MVP, now settled (below) | Accepted |
| 16 Dec | FinnGen's lung cancer lists ICD-8 152 (small intestine) where 162 is the lung code | FinnGen's definition, which we cannot change. It can only add a few people with small-bowel cancer recorded in the ICD-8 years. Lung cancers of those years still enter through the cancer registry | Accepted |
| 17 Dec | UK Biobank definitions of the 19 diseases (replication GWAS) | A 3-character code with sub-codes counts only when all its sub-codes belong to the disease (a bare category cannot be placed otherwise). E11.5 counts for both type 2 diabetes and peripheral arterial disease, as in FinnGen. Not reproduced: drug reimbursement (atrial fibrillation, ischaemic heart disease, gout, chronic kidney disease, type 2 diabetes), procedures (peripheral arterial disease, valve disease), outpatient diagnoses, and type 2 diabetes's exclusion of type 1 diabetes; listed per disease in `map_draft/ukb_indicator_endpoints.tsv`. Controls are everyone else | Proposed |

### Matches

| Date | Disease | Judgement | Status |
|---|---|---|---|
| 16 Dec | Peripheral arterial disease | FinnGen release 13 phenotype. Release 12 has none: its best match holds 3,153 cases, because Finnish hospitals use another code | Decided |
| 16 Dec | Breast cancer | Women only in every cohort. Robert asked for both sexes unless there was good reason. The reason: FinnGen's GWAS is in women, and All of Us analyses a disease in one sex when over 90% of its cases are of that sex, so men could come only from MVP, at most about 570 of 33,000 cases. MVP's both-sex analysis (FinnGen's published pair) sets mostly female cases against controls who are 93% men, which overstates its sample | Kept on that condition |
| 16 Dec | Intestinal obstruction, All of Us | Left out. `GI_514.2` shares ten codes with our hernia phenotype, because it counts hernias with obstruction; it also counts ulcers with obstruction, and leaves out ileus. The same diagnosis would count as two diseases and raise the correlation between them. It was 12% of the sample | Decided |
| 16 Dec | Every match | Within a cohort no two diseases share more than one four-character code; the match with the smaller overlap gives way. One shared code is allowed, because a code can name both diseases | Decided |
| 16 Dec | Melanoma, MVP | 172.1 includes "history of" codes: 10.4% of MVP against 1.1% of FinnGen. It ties with 172.11 on the WHO list; the US list favours 172.11 (2.3%). Use 172.11. As a rule for every match: the smaller of the two overlaps settles a tie. No other disease's match changes | Decided |
| 16 Dec | Pulmonary arterial hypertension, MVP | 3,900 per million, against about 50 per million adults in registries (Leber et al. 2021, doi:10.1177/2045894020977300). Codes alone found the true disease 16% of the time in VA hospitals (Gillmeyer et al. 2021, doi:10.1016/j.chest.2020.12.010). Rejected. Robert's condition was to keep the disease if it is well powered without MVP. It is not: FinnGen and All of Us together reach 2,472, below the floor of 5,000, so it drops out | Decided |
| 16 Dec | Upper digestive disease | FinnGen alone. It is the only cohort with one phenotype for the whole disease. The others have pieces, each below the 0.5 overlap: MVP oesophageal disease (covers 46%), gastritis (30%) and ulcers (7%); All of Us reflux (27%), gastritis (24%) and ulcers (10%). Adding MVP's oesophageal disease, 189,441 cases against FinnGen's 76,563, would turn it into mostly reflux | Decided |
| 16 Dec | Contact dermatitis, All of Us | The US ICD-9 code for it (692.9) also covers unspecified eczema, and All of Us supplies 77% of the sample. Keep, and look first at its genetic correlation with FinnGen | Accepted |
| 16 Dec | Stroke | MVP's phenotype is ischaemic stroke only | Accepted |
| 16 Dec | Ischaemic heart disease, All of Us | Leaves out angina, which All of Us codes separately | Accepted |
| 16 Dec | Valve disease, All of Us | Adds rheumatic and congenital valve disease. US coding rules file disease of two valves under the rheumatic codes, whatever its cause | Accepted |
| 16 Dec | Benign bowel tumours, both US cohorts | Add colon polyps (K63.5), which FinnGen codes separately | Accepted |
| 16 Dec | Dementia, uterine and ovarian cancer | MVP withheld or did not release them | Accepted |
| 16 Dec | Hernia, All of Us | Left out by the agreement rule: genetic correlation with FinnGen 0.60 (SE 0.05). It was 11% of the sample. MVP's (0.74, SE 0.05) stays: its upper limit is above 0.8 | Follows from the rule |
| 16 Dec | Pruritus | Dropped: a symptom, not a disease (criterion 2). Its All of Us version had also failed the agreement rule (genetic correlation 0.12, SE 0.20) | Decided |
| 16 Dec | Stomach cancer, All of Us | Left out by the agreement rule, on the line: -0.40 (SE 0.52). It was 7% of a sample too small for the model in any case (heritability Z of 1.6 in FinnGen) | Follows from the rule |
| 16 Dec | Contact dermatitis, All of Us | Looked at again, as noted above. The agreement rule keeps it (genetic correlation 0.65, SE 0.24), but it looks like another condition: 7.5% of All of Us against 0.69% of FinnGen, and at FinnGen's three lead regions its effects are 0.03 of FinnGen's, where the median match shows 0.63 and the next lowest 0.31. All of Us left out. FinnGen alone (effective sample 13,706, heritability *Z* 2.5) is probably too weak to enter the model | Decided |

Every other match was read and raised no concern; the one-line notes are in `map_draft/review_suggestions.tsv`.

### Diseases

- **No infectious disease (decided 16 December).** GBD's communicable branch was already out: pneumonia, shingles, encephalitis,
  tetanus, rabies and acute hepatitis C. It files three more infections by organ: bacterial skin disease (with its subtype
  cellulitis), fungal skin disease and endocarditis (GBD's definition is infective endocarditis). Two had poor matches as well.
  All of Us's "Infection of the skin", matched to the bacterial disease, also held ringworm and nail fungus. And 60% of what
  FinnGen's endocarditis counts, by how often the codes are recorded, is I38, "valve unspecified", which ICD-10 also uses for
  ordinary valve disease. The test is infection, not "chronic", which would need a judgement for stroke, kidney stones, intestinal
  obstruction and pressure ulcer.
- **No symptom or sign (decided 16 December).** Pruritus, low back pain and neck pain. Only pruritus was still on the list; the two
  pains had already failed the 75% rule.
- **No disease defined by an exposure (decided 16 December).** Pneumoconiosis, with its subtypes silicosis, asbestosis and coal
  workers' pneumoconiosis. No FinnGen phenotype had matched it. GBD's three age-related liver diseases (due to alcohol, to hepatitis C and to other
  causes) are named by what caused them, so they are out under this criterion too (Robert, 16 December, evening); GBD gives them no ICD-10 codes either. In the review Robert had kept contact dermatitis, on FinnGen alone;
  it left later, as below.
- **Pressure ulcer is defined by an exposure: pressure (decided 16 December at 15:42, after the first models).** Robert judged that the
  criterion above covers it, and it left the list, which now holds 42 diseases. This came after a result: it was one of the 20 diseases of the first models,
  which no candidate fitted within the limits, and we knew that it accounted for 12% of the misfit on the odd chromosomes. The reason given is its
  definition, not the fit. Contact dermatitis followed by the same reading (Robert, 16 December, about 16:05): 41 diseases. That changes no model, because
  its heritability is too weak to enter (*Z* 2.6).
- **No medical procedure or its after-effects (decided 16 December, about 19:00).** Codes for past treatment, implants and absent organs. GBD files them under
  "Adverse effects of medical treatment", an injury, so none was on the list and the rule changes nothing now. It cannot reach inside the ready-made US phenotypes, whose GWAS are published as they are.
  Those of three diseases in the model count some: ischaemic heart disease (Z95 and Z98, and T82 in MVP), valvular heart disease (Z95) and chronic kidney disease (Z49, Z91, T82 and Y62 in MVP; FinnGen's
  own phenotype has Z99 and Y84). They mark people who have the disease.
- **Its own entry (decided 16 December, evening).** A disease counts only if GBD has an entry for it, at level 3 or 4, that passes our scan. Members of a passing
  catch-all do not: hypothyroidism, obesity and high cholesterol sit in "endocrine, metabolic, blood, and immune disorders" with no entry of their own. Asthma
  and inflammatory bowel disease have one, and it fails. Sleep apnoea and diverticular disease appear only in level 2 groups.
- **FinnGen is the anchor (decided 16 December, evening).** Ten causes on the list have no usable FinnGen phenotype, each with its reason in `PLAN.md` section 2.4.
  MVP could supply six (pancreatitis, leukaemia, liver cancer, larynx cancer, the myelodysplastic and myeloproliferative group, sarcoma); Robert chose not to add
  them. Leukaemia is the closest miss: overlap 0.496 against a bar of 0.5.
- **Below the sample-size floor of 5,000, All of Us included:** cervical cancer (3,498), bone cancer (3,952), motor
  neuron disease (3,889), pulmonary arterial hypertension (2,472, without MVP), eye cancer (2,212), mesothelioma
  (1,765), nasopharyngeal cancer (607).
