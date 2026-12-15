# Rerunning the age-related-disease Genomic SEM outside UK Biobank, with UK Biobank held out

Plan, 8 December 2026, last revised 15 December after your replies (decisions 14 to 22). The methods as they now stand are in
`methods.md` and the results in `results.md`; this plan keeps the reasoning, the options considered and the
open decisions. Status: on hold at your word (9 December). The 47 All of Us files arrived and were checked
on 15 December; no analysis starts until you say to begin (decision 6). Nothing has
been run except the look-ups in section 8, the draft code map and review in `map_draft/`, the All of Us
phenotype list in `aou/`, pilots on four diseases (sections 3.3, 3.4, 3.5 and 5.4) and the downloads of
section 4.

Your five requests map to sections as follows: (a) critique of the UKB run, section 1; (b) non-UKB summary
statistics and whether they can be pooled, section 3; (c) the map, section 2; (d) downloads and disk,
section 4; (e) the pipeline end to end, sections 5 and 6.

Abbreviations: UKB, UK Biobank; ARD, age-related disease; GBD, Global Burden of Disease; MVP, Million
Veteran Program; LDSC, LD-score regression; rg, genetic correlation; N<sub>eff</sub>, effective sample size
4·cases·controls/(cases + controls); PRS, polygenic score; HM3, HapMap3 SNP set.

## 0. Summary

**Aim.** Estimate the factor structure of age-related disease and run the factor GWAS in data with no UKB
participants. Then test both in UKB, where we hold individual-level data for 333,000 European-ancestry
participants plus the South Asian and Black samples used before.

**Seven findings that shape the plan** (evidence in sections 2.4, 3, 5.4 and 8).

1. **FinnGen's public release 12 holds FinnGen and MVP already aligned.** For 330 endpoints, one file has
   separate columns for FinnGen, the MVP ancestry groups and UKB on the same variants and alleles, matched
   by FinnGen's own published phenotype pairing. A second FinnGen table pairs 864 endpoints with UKB and,
   for the 374 it re-implemented there, spells out the ICD-10 rules, which we can re-apply to our own UKB
   data.
2. **We do the meta-analysis ourselves, from European-ancestry cohorts only (decided).** FinnGen's
   ready-made leave-UKB-out column also contains MVP's African- and Hispanic-ancestry groups: a median 11%
   of the effective sample across our 31 paired diseases, up to 25%. LDSC and GenomicSEM assume one ancestry.
   Combining the FinnGen and MVP-European columns ourselves uses the same formula, and our code reproduces
   FinnGen's published column when given FinnGen's inputs (median difference in effect 2 × 10<sup>−6</sup>). On four pilot diseases the
   two versions gave the same genetic correlations (largest difference 0.007), so the ready-made column is
   kept as the sensitivity analysis (section 3.3).
3. **MVP ran its analysis twice, and FinnGen's files hold the earlier one.** The MVP columns in FinnGen's
   files come from MVP's first analysis, on its HARE groups (self-report harmonised with genetics), which left
   out every sex-specific disease. The published analysis uses genetically inferred ancestry and includes
   them. dbGaP has both. Our script for MVP files reproduces FinnGen's MVP columns exactly when given the
   version FinnGen used, so either can be used (sections 3.1 and 3.3). Decided: the published
   analysis for every MVP phenotype.
4. **FinnGen removes people with related diagnoses from each endpoint's control group.** Across the matched
   endpoints the median share of non-cases removed is 20% (atrial fibrillation 42%, knee osteoarthritis 28%,
   cancers 14–24%). This inflates genetic correlations within ICD chapters: atrial fibrillation with
   ischaemic heart disease is 0.49 in FinnGen against 0.34 in MVP, and 0.39 once FinnGen and MVP are
   combined. No correction is applied (your decision; section 3.5).
5. **There are 49 candidate diseases, every one a named cause of the GBD list, and power decides among
   them.** Nothing is taken from catch-all causes or from the unnamed remainders of broader groups (your
   decision of 9 December). That removed nine diseases carried over from the earlier model, your four of 8
   December among them, and it closes the question of an extended model. Entry: the N<sub>eff</sub> of the
   meta-analysed GWAS ≥ 5,000 (the LDSC authors' rule of thumb), then the h² Z measured on the data; all 49
   clear the floor. At most 43 traits, the most for which GenomicSEM's jackknife stays under 1,000 blocks.
   Whether the ladder and the ceiling stay is open (asked 15 December; section 5.3).
6. **All of Us can be added, but only through its Researcher Workbench (you sent the request on 9 December and had the 47 files on 15 December).**
   Its precomputed GWAS define diseases by phecodeX. By the rule FinnGen used for MVP, 47 of the 49
   candidates have a phecodeX match (33 close, 14 partial); knee and hip osteoarthritis have none. The
   list sent is in `aou/` (section 3.2).
7. **The factor GWAS takes about an hour on one core, not weeks.** A closed-form estimator agreed with
   `userGWAS` in a software test at a tiny fraction of the cost, and is validated afresh on the frozen model
   before use (section 5.4). Ten CPUs are enough for the whole plan.

**Design.**

| Step | Data | Purpose |
|---|---|---|
| 1. Map | GBD ARD cause → ICD-10 → FinnGen endpoint → MVP phecode (FinnGen's published pairs), All of Us phecodeX (our pairs, same rule) and UKB phenotype | One indicator per disease, frozen before any genetic correlation is examined |
| 2. Discover | Our own inverse-variance meta-analysis of European-ancestry cohorts for each disease: FinnGen release 12; MVP European ancestry for 43 candidates (31 paired by FinnGen, 12 by us); All of Us European ancestry where a phecodeX match exists (47). Forty-three candidates have all three cohorts, four have two and two have FinnGen alone. Exploratory factor analysis on odd chromosomes, confirmatory on even | Structure |
| 3. Replicate | The frozen model refitted in UKB (Pan-UKB GWAS), after the freeze; refits in each discovery cohort alone are consistency checks, not replications | Structure holds in a cohort that played no part in discovery |
| 4. Factor GWAS | The discovery data | SNP effects on each factor |
| 5. Evaluate | UKB individual-level data: scores against each disease, ARD count, new-onset disease, mortality, negative controls | Held-out prediction |

FinnGen's 49 files (23 GB) and MVP's published-run files for the 43 candidates that have one (26 GB) are on disk, and the MVP files are aligned to FinnGen's variants. All of Us's 47 files (14 GB) are in `data/allofus/`, checked on 15 December; aligning them to FinnGen's variants is next.

**What it buys.** Large discovery samples before All of Us is counted: N<sub>eff</sub> of 654,000 for ischaemic
heart disease, 672,000 for type 2 diabetes and 449,000 for atrial fibrillation. The evaluation sample rises from 15,800 (South Asian and Black) to 333,000 plus those 15,800.

**Decisions: where they stand.**

| # | Decision | Status |
|---|---|---|
| 1 | Indicator unit | Decided: one indicator per disease |
| 2 | FinnGen control exclusions | Decided: no correction (section 3.5) |
| 3 | FinnGen release | Decided: 12, the release of FinnGen's harmonised FinnGen–MVP files (section 3.1) |
| 4 | Meta-analysis | Decided: our own, inverse-variance weighted, European-ancestry cohorts only. FinnGen's ready-made column is the sensitivity analysis (section 3.3) |
| 5 | All of Us | Decided: added as a third cohort. You sent the large download request on 9 December 2026, for the 47 codes of the current list, and had the files on 15 December; they are in `data/allofus/` and pass every file check (section 3.2). The phenotype list is `aou/allofus_request.md` (section 3.2) |
| 6 | What happens if All of Us is late | Decided (9 December): we wait for it, with no cut-off date, and nothing starts until you say so (section 3.2) |
| 7 | MVP for the diseases FinnGen did not pair | Decided: added. Twelve of the 18 can be paired by the rule used for All of Us, worth 1.29 million N<sub>eff</sub>; six have no MVP phenotype (section 3.6). Files downloaded and aligned |
| 8 | Which MVP analysis | Decided: the published, genetic-ancestry analysis for all 43 MVP phenotypes, through our own script. FinnGen's MVP columns are not used in the main analysis (section 3.1). My proposal within it: for breast cancer the female-only phecode 174.1 replaces FinnGen's both-sex pair |
| 9 | Which diseases enter | Decided (9 December): named causes of the GBD list only, which gives 49 candidates. The nine diseases carried over from the UKB model are out, your four of 8 December included. Still for sign-off (section 2.4): my review of the named causes, in which eight arguable ones are kept under a flag |
| 10 | Diseases inside the map's remainders (hypertension, heart failure and others) | Closed by the rule of row 9: none enter and there is no extended model. The rule is yours; applying it to the seven extended-model diseases is my reading of it (section 2.4) |
| 11 | Code | Done: branch `fin-first`, worktree in `code/`, sharing the existing R library. Baseline test run there: 613 expectations pass, 3 fail in two tests, one of them a known failure |
| 12 | Disk and downloads | Done: 82 GB of reformatted, downloaded Neale sex-specific summary statistics deleted from `GSEM/output/male` and `female`; their LDSC, EFA and CFA outputs and prepared SNP tables are kept (4.9 GB). Your REGENIE sex-specific ARD GWAS in `GWAS/` was never involved. The FinnGen files of the 49 candidates (23 GB) and MVP's published-run files for the 43 that have one (26 GB, and 7 GB aligned) are on disk. The files of the 16 diseases dropped on 9 December (16 GB) are set aside in `data/dropped_20261209/`, not deleted |
| 13 | Sex-specific diseases | Decided (9 December): kept as ordinary indicators. Two for men and four for women are too few for sex-specific factors; the model is refitted without the six as a sensitivity analysis (section 2.4) |
| 14 | UK Biobank | Decided (15 December): a new model. UK Biobank enters only to replicate and evaluate the frozen model; no result, threshold, factor or file of the 2026 UK Biobank analysis is an input. Enforced in code: settings file, `assert_no_ukb_discovery()`, munge header check, tests (section 5.6) |
| 15 | Who picks the factors | Decided (15 December): the EFA and CFA on FinnGen, MVP and All of Us; the chosen model is frozen and every frozen factor is reported, whatever UK Biobank shows. The 2026 model's domains are gone from the code; the model is chosen by the rule of section 5.3 |
| 16 | Agreement between cohorts | Decided (15 December; the rule is my choice, at your request): a cohort's GWAS of a disease is pooled unless its rg with FinnGen's is confidently below 0.8 (upper 95% limit < 0.8); one rule for MVP and All of Us (section 3.3) |
| 17 | Near-duplicate diseases | Decided (15 December): above rg 0.9 keep the one with the stronger age trend in the GBD list (larger Mann–Kendall τ), then the larger N<sub>eff</sub> (section 5.3) |
| 18 | Discriminant check with three non-age-related diseases | Decided (15 December): dropped (section 7) |
| 19 | Scores | Decided (15 December): LDpred2-auto is the primary score; the FinnGen score check is off, since FinnGen is discovery data |
| 20 | Sample size | Decided (15 December): one N<sub>eff</sub> per disease, the sum over its cohorts; not per variant |
| 21 | Cohort mix | Decided (15 December): that cohorts' shares differ between diseases is a limitation, stated in the methods |
| 23 | Open: peripheral arterial disease | Release 12 has no phenotype of this scope, so the candidate rests on general atherosclerosis (`I9_ATHSCLE`), which captures 23% of the cause and is 38% something else. My proposal: FinnGen release 13 `I9_PAD` (22,244 cases, same participants) with MVP 443.9 "Peripheral vascular disease" (39,519 European cases, N<sub>eff</sub> 143,468, against 79,352 for phecode 440). All of Us's file already is peripheral arterial disease. Needs two downloads (section 2.4) |
| 22 | Open (asked 15 December) | The disease-list rule (section 2.4); the χ² question and the entry rule (section 5.3); MVP standard errors from the confidence interval (section 3.3) |

## 1. What was weak in the UKB run, and what changes

**Background only (your rule of 15 December).** This section explains why the analysis is redone. No
number, threshold, factor or file of the 2026 UK Biobank analysis is an input to the new one.

Checked against Grotzinger et al. 2019 (Nat Hum Behav; local copy in `GSEM/reference/`, "G19" below), the
GenomicSEM wiki (cloned today, "wiki") and our own outputs, which I re-read today rather than relying on
the methods draft.

| # | What we did | Evidence in our run | Guidance | Change |
|---|---|---|---|---|
| 1 | Discovered and evaluated in the same cohort | Pan-UKB European discovery; scores testable only in 8,764 South Asian and 7,033 Black participants | G19 re-estimated its model on GWAS without the target cohort "to prevent overlap between discovery and target samples" | All discovery data are non-UKB |
| 2 | One cohort, one record system | General-factor loadings were highest for administrative and symptom codes: Z90 0.87, R07 0.85, Z88 0.83, Z92 0.79. The score–count association fell from IRR 1.090 to 1.032 after adjusting for hospital contact, and the first negative control (chapters S and T) was itself associated | Not covered: LDSC intercepts absorb sample overlap, not a heritable tendency to be admitted and coded | Disease endpoints from two health systems; no Z or R codes; negative-control traits in the model check; the hospital-contact test kept in UKB |
| 3 | Indicators were ICD-10 codes, several per disease | I20, I21, I25 and Z95 are all ischaemic heart disease, with rg(I20, I25) 1.02 and rg(I21, I25) 0.98; in the upper-gut group rg(K21, K44) is 0.94. The "Cardiometabolic" factor loaded 0.78–0.85 on those codes and 0.22 and 0.15 on diabetes and obesity. I25's residual sat on its 0.001 bound in every SNP fit. Seven of 34 indicators were R or Z codes; the 34 indicators cover 22 GBD units | Wiki: a Heywood case gives estimates "that could not exist in the population" | One indicator per GBD cause |
| 4 | Traits chosen on in-sample power | 171 codes with N<sub>eff</sub> ≥ 5,000; 43 kept by Pan-UKB h² Z ≥ 4, a cut also set by the jackknife-block ceiling. Stroke, dementia, kidney disease, heart failure and most cancers never entered | G19: the choice of phenotypes depends on "the researcher's objectives" | Indicator list fixed from the GBD list and the map; power rules written down first; coverage of the GBD list reported |
| 5 | Smoothed the genetic covariance matrix inside the pipeline | The raw matrix had 9 negative eigenvalues of 43 and two rg above 1. Smoothing moved rg(D12, K63) from 0.997 to 0.829 and 23 of 561 pairs by more than 0.05; an adaptive rule raised the h² threshold until the change was small enough | Wiki: a smoothing change above 0.025 "may be cause for concern" and "often occurs when low powered traits are included"; rerun without them | No pre-smoothing. Fewer, better-powered, non-duplicate indicators; stop if GenomicSEM's own smoothing exceeds 0.025 |
| 6 | Ran at the trait ceiling | 43 traits gave 991 jackknife blocks of about 1,180 SNPs | Wiki: above 18 traits the block count rises automatically | At most 43 indicators, the ceiling of the UKB run (991 blocks); standard errors checked against a run with fewer blocks |
| 7 | Chose the number of factors by hand | Criteria run with a sample size the matrix does not have disagreed: parallel analysis 17, Kaiser 12, BIC 10, MAP 3, VSS 1. Four factors were taken, three kept, with thresholds set in the same session | Wiki recommends `paLDSC`, which draws its null from the sampling covariance matrix | `paLDSC` on the odd-chromosome matrix; thresholds and candidate models fixed in section 5.3 |
| 8 | Hold-out was the even chromosomes of the same GWAS | Even-chromosome fit CFI 0.938, SRMR 0.086 | Wiki describes odd/even as "a hold-out sample"; we followed it | Kept. It guards against sampling noise but not against anything shared by the cohort and its records, so replication in other cohorts is added |
| 9 | Compared few models | Bifactor against one factor was the only like-for-like comparison; the other models were fitted to 15 indicators. Final fit was acceptable, not good (CFI 0.933, SRMR 0.073). DWLS only | G19: compare "competing models of the same data"; WLS can be "dominated by ... the most well powered GWASs" | All candidate models on the same indicators; DWLS and ML; residual correlations inspected |
| 10 | Sent an unidentified factor into a 17-day GWAS | Osteoarthritis had two indicators; its M17 loading could be anything from 0.21 to 0.28 | — | Identification check and a pilot GWAS before the full run |
| 11 | The factors did not carry their strongest loci | 19,706 SNPs with significant Q<sub>SNP</sub> for the general factor; removing them and their LD partners took out a third of its genome-wide significant SNPs. 9p21, SORT1, APOE, LDLR and PCSK9 were heterogeneous for Cardiometabolic | G19 used Q<sub>SNP</sub> to choose between models (69 hits under one factor, 20 under three) | Q<sub>SNP</sub> on a pilot SNP set decides between candidate models before the full GWAS |
| 12 | Factor scale decided by a code path | The GWAS ran with unit-variance factors although the config said otherwise; N̂ was rescaled afterwards | Wiki: do not use `std.lv = TRUE` if N̂ is needed | Scale chosen in the config and reported on both scales |
| 13 | INFO ≥ 0.8 for LDSC | — | G19: 0.9 | FinnGen's files are already filtered at imputation r² ≥ 0.6 in both cohorts and LDSC uses HM3 SNPs only; 0.9 on the MVP column is a sensitivity analysis |
| 14 | Population prevalence = UKB case fraction | `pop_prev_source: ukb_cohort` | Wiki: prevalence from epidemiological studies; sum of N<sub>eff</sub> with sample prevalence 0.5 (done) | The pooled case fraction of the cohorts behind each GWAS (section 3.3); standardised results do not depend on it |
| 15 | Could not iterate | 5.6 core-seconds per SNP: 17 days on 30 cores | — | A closed-form estimator that reproduces `userGWAS` at 0.0004 core-seconds per SNP (section 5.4); nothing long runs before the checks in section 5.2 pass |

What held up and is kept: unpruned HM3 SNPs with matched European LD scores; N<sub>eff</sub> with sample
prevalence 0.5; LDSC intercepts near 1 (0.99–1.06); Q<sub>SNP</sub> filtering with LD partners; the
smoothing check per SNP; chunked, resumable GWAS; the post-GWAS code.

## 2. The map

### 2.1 The chain and its published links

```
GBD ARD cause
  └─ ICD-10 codes ............ IHME cause-to-ICD map; our approved code map (sha256 bdee89d1…, 103 units)
       ├─ ICD-10 3-character code ... Pan-UKB "icd10" phenotype (replication)
       └─ FinnGen endpoint ......... FinnGen DF12 endpoint definitions (ICD-10 rules per endpoint)
            ├─ MVP phecode ......... FinnGen_R12_MVP_UKBB_mapping.tsv (330 pairs; Phecode Map 1.2)
            ├─ All of Us phecodeX .. aou/allofus_phecodeX_map.tsv (our pairs, same overlap rule)
            └─ UKB phenotype ....... finngen_R12_meta_analysis_mapping_with_definitions.tsv (864 pairs)
```

FinnGen paired its endpoints with MVP phecodes by ICD-10 overlap: intersection over union of the two code
sets equal to 1, or more than 90% of the same FinnGen participants (their README, copied to `refs/`). For UKB,
374 endpoints were re-implemented in UKB with the ICD-10, ICD-9, cause-of-death and cancer-registry rules
listed in the table, and 485 were paired with an existing Pan-UKB phenotype. Our UKB extract has the fields
those rules need (41270, 41271, 41280, 40001, 40002, 40006).

I built a draft of the whole chain with the same overlap rule (`scripts/build_draft_crosswalk.py`, outputs in
`map_draft/`). Codes are weighted by how many UKB participants carry them, so "overlap" below is the
weighted intersection over union.

### 2.2 UK Biobank phenotypes, for the replication only

UK Biobank is looked at only after the model is frozen (your rule of 15 December). Each indicator is then
replicated with the UK Biobank phenotype FinnGen paired with its endpoint where FinnGen published one
(column `ukb_phenotype_in_finngen_table` of the review table), and otherwise with the Pan-UKB GWAS of its
main ICD-10 code (`icd10_main`). The earlier draft's table of ICD-10 codes, which carried Pan-UKB and
2026-model columns, was removed on 15 December, with the ICD-10 route it served (decision 1).

### 2.3 The disease route: one FinnGen endpoint or phecode per GBD cause

`map_draft/gbd_unit_crosswalk_draft.tsv` has one row per GBD unit (103 for both sexes). Draft result: 46
units have a FinnGen R12 endpoint with overlap ≥ 0.8 (tier A) and 17 more with 0.5–0.8 (tier B). Of these 63,
36 have a published MVP phecode, 54 a UKB phenotype in FinnGen's table and 41 a FinnGen N<sub>eff</sub> of at
least 20,000. An extract:

| GBD cause | Main ICD-10 codes (share of UKB records) | FinnGen R12 endpoint | Overlap | FinnGen cases | MVP phecode | MVP N<sub>eff</sub> | UKB phenotype | Discovery N<sub>eff</sub> | Controls removed by FinnGen |
|---|---|---|---|---|---|---|---|---|---|
| Ischaemic heart disease | I25 60%, I20 25%, I21 12% | `I9_IHD` | 1.00 | 84,088 | 411 | 379,365 | `phecode-411` | 659,190 | 0% |
| Diabetes mellitus | E11 74%, E10 10%, E14 9% | `T2D` | 0.73 | 82,878 | 250.2 | 402,913 | `T2D` | 677,935 | 3% |
| Atrial fibrillation and flutter | I48 | `I9_AF` | 1.00 | 63,532 | 427.2 | 249,258 | `phecode-427.2` | 452,349 | 42% |
| Chronic kidney disease | N18 49%, N17 40% | `N14_RENFAIL` | 0.91 | 19,900 | 585 | 284,566 | `N14_RENFAIL` | 361,001 | 0% |
| Chronic obstructive pulmonary disease | J44 83%, J43 15% | `J10_COPD` | 0.98 | 24,138 | – | – | `J10_COPD` | 91,172 | 14% |
| Alzheimer's disease and other dementias | G30 24%, F03 24%, F00 19% | `KRA_PSY_DEMENTIA_EXMORE` | 0.73 | 21,157 | withheld | – | – | 79,959 | 24% |
| Parkinson's disease | G20 89% | `G6_PARKINSON` | 0.89 | 5,861 | 332 | 34,517 | `phecode-332` | 57,686 | 0% |
| Non-rheumatic valvular heart disease | I35 50%, I34 42% | `I9_VHD` | 1.00 | 28,602 | 395 | 121,548 | `phecode-395` | 227,856 | 20% |
| Osteoarthritis knee | M17 | `M13_ARTHROSIS_KNEE` | 1.00 | 61,356 | – | – | `M13_ARTHROSIS_KNEE` | 205,426 | 28% |
| Osteoarthritis hip | M16 | `M13_ARTHTROSIS_COX` | 1.00 | 30,802 | – | – | `M13_ARTHTROSIS_COX` | 112,237 | 33% |
| Gout | M10 | `M13_GOUT` | 1.00 | 12,342 | 274.1 | 153,948 | `phecode-274.1` | 201,455 | 35% |
| Gastro-oesophageal reflux disease | K21 84%, K22 10% | `K11_REFLUX` | 0.84 | 36,025 | 530.11 | 410,037 | `phecode-530.11` | 542,848 | 9% |
| Peptic ulcer disease | K25 57%, K26 37% | `K11_GASTRODUOULC` | 1.00 | 12,074 | 531 | 64,089 | `K11_GASTRODUOULC` | 111,047 | 13% |
| Inguinal, femoral and abdominal hernia | K44 59%, K40 30% | `K11_HERNIA` | 0.93 | 73,682 | 550 | 239,183 | `phecode-550` | 490,509 | 0% |
| Gallbladder and biliary diseases | K80 68%, K83 13% | `K11_CHOLELITH` | 0.68 | 49,834 | 574.1 | 70,964 | `K11_CHOLELITH` | 249,912 | 3% |
| Benign prostatic hyperplasia | N40 | `N14_PROSTHYPERPLA` | 1.00 | 41,137 | – | – | `N14_PROSTHYPERPLA` | 129,783 | 13% |
| Breast cancer | C50 | `C3_BREAST_EXALLC` | 1.00 | 24,270 | 174 | 10,606 | `phecode-174.11` | 98,122 | 14% |
| Prostate cancer | C61 | `C3_PROSTATE_EXALLC` | 1.00 | 20,368 | – | – | `phecode-185` | 72,099 | 21% |
| Tracheal, bronchus and lung cancer | C34 | `C3_BRONCHUS_LUNG_EXALLC` | 1.00 | 9,639 | 165.1 | 51,346 | `icd10-C34` | 88,945 | 23% |
| Colon and rectum cancer | C18 64%, C20 22% | `C3_COLORECTAL_EXALLC` | 0.96 | 11,790 | – | – | `C3_COLORECTAL_EXALLC` | 45,736 | 22% |
| Psoriasis | L40 | `L12_PSORIASIS` | 0.99 | 12,760 | 696.4 | 63,693 | `L12_PSORIASIS` | 113,417 | 1% |

Discovery N<sub>eff</sub> is FinnGen plus MVP where a published pair exists. "Controls removed" is
explained in section 3.5.

What the automatic draft cannot settle (40 units are tier C); the review in section 2.4 takes these up:

- **Scope mismatches.** GBD splits stroke into subtypes at level 4 and leaves a remainder at level 3, so
  no single endpoint matches either. The natural choice is FinnGen `I9_STR` (stroke excluding subarachnoid
  haemorrhage, 34,110 cases). The same applies to dementia (`F5_DEMENTIA`, 24,864, or `G6_ALZHEIMER`,
  13,964) and leukaemia subtypes.
- **Automatic ties.** For J44 the rule picked `COPD_LATER` over `J10_COPD`. For I84 it found nothing
  although `K11_HAEMORR` exists, because FinnGen files haemorrhoids under K64.
- **Causes without an ICD-10 string.** Seventeen level-4 causes were dropped from the UKB map for that
  reason. FinnGen has endpoints for some (`T2D`, `C3_CLL_EXALLC`, `G6_ALS`, `K11_ALCOLIV`, `NAFLD`).
- **Broad or rare units.** The seven level-2 residual units, "Adverse effects of medical treatment" (707
  codes) and rare cancers have no endpoint of the same scope and stay out.
- **Nested endpoints.** FinnGen endpoints include one another (`I9_IHD` contains `I9_MI_STRICT`). No
  indicator may contain another.

### 2.4 Review of the candidate diseases (draft, for your sign-off)

The overlap rule finds endpoints. It does not judge whether the endpoint is really that disease, or whether
a unit is one disease that belongs in a model of ageing. I reviewed all 103 units on those two questions,
using the age-trend statistics and flags already in the ARD list and FinnGen's definitions and case counts.
The verdict and reason for every unit are in `map_draft/indicator_review_draft.tsv`; they are written in
`scripts/build_indicator_review.py`, where you can change them. Your decision of 9 December fixed what can
be a candidate at all (named causes only, below). My verdicts on the named causes are a first pass and are
not signed off.

**How the 49 were reached.** Counts from the source list (`ARD-Mendelian-Randomization/data/bothsex_all.rda`),
the GWAS project's code map and the review table. The steps down to 103 follow from GBD statistics and code
lists; the later ones are my review.

| Step | Removed | Left |
|---|---|---|
| GBD causes tested for an age trend in incidence | | 285 |
| Trend significant (one-sided Mann–Kendall, q < 0.05) | 130 | 155 |
| Trend present in at least 95% of 204 countries | 32 | 123 |
| GBD publishes an ICD-10 list for the cause (the 17 without one were never reviewed) | 17 | 106 |
| Codes all held by the cause's own subtypes (osteoarthritis, non-Hodgkin lymphoma, pneumoconiosis) | 3 | 103 |
| Mixtures of unrelated diseases | 11 | 92 |
| Judged not a disease of ageing | 14 | 78 |
| No adequate FinnGen endpoint | 20 | 58 |
| Nearest endpoint is a different disease | 6 | 52 |
| Subtypes merged into another candidate | 3 | 49 |

**Causes with many small ICD-10 codes.** Codes are not analysed one by one: one FinnGen endpoint stands for
the cause, and anyone with any of its codes is a case, so small codes add up. Causes whose list is a mixture
are out (the 11 mixtures have a median of 196 codes; the 49 candidates a median of 10, at most 74). The
review table now measures the fit of each endpoint to its cause, codes weighted by frequency:
`endpoint_within_cause` (share of the endpoint's diagnoses that belong to the cause) is at least 0.8 for 48 of
49, the exception being peripheral arterial disease (0.62); `cause_captured` (share of the cause's diagnoses
the endpoint counts) is at least 0.8 for 36, 0.5 to 0.8 for 8 and below 0.5 for 5: peripheral arterial disease
0.23, low back pain 0.31, stroke 0.36, pancreatitis 0.39, chronic kidney disease 0.48. No minimum was set when
the review was made, although I dropped leukaemia and hand osteoarthritis for partial endpoints; a fixed rule
belongs in the decision on the disease list (row 22). Proposed: the endpoint that captures most of the cause
among those at least 80% within it. All but peripheral arterial disease already meet the 80%.

**Where the number comes from.** A candidate is a named cause of the GBD age-related list that has an
adequate FinnGen endpoint and is one disease of ageing. There are 49, and power decides among them. The 24
of the first draft was my own cut, not a power limit: I had parked 17 small diseases for the power rule and
8 arguable ones as sensitivity analyses. That was too tight, and both groups are candidates now.

**Named causes only (your decision, 9 December).** From 8 to 9 December the list also held nine diseases
that are not named causes. Asthma, lipid disorders, obesity and hypothyroidism were kept at your word on 8
December, and I carried over sleep apnoea, diverticular disease, haemorrhoids, shoulder lesions and
non-infective gastroenteritis on the same reasoning. They are out.

| Disease | Where its codes sit in the age-related list |
|---|---|
| Lipid disorders, obesity, hypothyroidism | Inside "Endocrine, metabolic, blood, and immune disorders", a catch-all cause of 61 code groups, flagged in the list for a weak age trend |
| Asthma | The unnamed remainder of chronic respiratory diseases. GBD has an asthma cause, and it is not in the age-related list |
| Sleep apnoea | The unnamed remainder of chronic respiratory diseases |
| Diverticular disease, haemorrhoids, non-infective gastroenteritis | The unnamed remainder of digestive diseases |
| Shoulder lesions | The unnamed remainder of musculoskeletal disorders |

| Verdict | Indicators | Candidate |
|---|---|---|
| Keep: named cause with an adequate endpoint | 20 | yes |
| Keep, with a different endpoint from the automatic match | 4 | yes |
| Keep, flagged as arguable | 8 | yes |
| Keep if powered (small) | 17 | yes |
| Merge into another indicator | 3 | no |
| Drop: not a disease of ageing | 14 | no |
| Drop: mixed bucket (catch-all causes and unnamed remainders); nothing inside them enters | 11 | no |
| Drop: no adequate endpoint | 20 | no |
| Drop: bad match | 6 | no |

**Power.** Entry is decided on the data (section 5.3): a GWAS enters LDSC if the N<sub>eff</sub> of the
meta-analysed GWAS, summed over its cohorts, is at least 5,000, the LDSC authors' rule of thumb (results are
"very noisy" below about 5,000 samples); with many more controls than cases that is about 1,300 cases. All
49 candidates clear it: the smallest is ovarian cancer at 9,258 with FinnGen and MVP together, and
oesophageal cancer at 5,090 in FinnGen alone. The heritability Z measured by LDSC then decides. The
forecast that stood here until 15 December is removed: its constants came from the 2026 UK Biobank run. The
tables list the candidates by N<sub>eff</sub> of FinnGen and MVP together; the full table is
`map_draft/candidate_cohorts.tsv`.

**N<sub>eff</sub> of 51,000 or more (35).**

| Disease | Status | FinnGen endpoint | MVP phecode | FinnGen cases | N<sub>eff</sub>, FinnGen + MVP | Controls FinnGen removed | All of Us phecodeX | UKB phenotype |
|---|---|---|---|---|---|---|---|---|
| Diabetes mellitus | named cause | `T2D` | 250.2 | 82,878 | 671,981 | 3% | `EM_202.2` | `T2D` |
| Ischemic heart disease | named cause | `I9_IHD` | 411 | 84,088 | 653,846 | 0% | `CV_404` (partial) | `phecode-411-both_sexes` |
| Gastroesophageal reflux disease | named cause | `K11_REFLUX` | 530.11 | 36,025 | 536,597 | 9% | `GI_511` | `phecode-530.11-both_sexes` |
| Inguinal, femoral, and abdominal hernia | named cause | `K11_HERNIA` | 550 | 73,682 | 486,989 | 0% | `GI_520` | `phecode-550-both_sexes` |
| Benign prostatic hyperplasia | named cause | `N14_PROSTHYPERPLA` | 600 (ours) | 41,137 | 483,582 | 13% | `GU_602.1` | `N14_PROSTHYPERPLA` |
| Benign and in situ intestinal neoplasms | named cause | `CD2_BENIGN_COLORECANI` | 208 | 29,048 | 451,458 | 0% | `CA_136.4` (partial) | `icd10-D12-both_sexes` |
| Atrial fibrillation and flutter | named cause | `I9_AF` | 427.2 | 63,532 | 449,454 | 42% | `CV_416.2` | `phecode-427.2-both_sexes` |
| Lower respiratory infections | flagged | `J10_PNEUMONIA` | 480 | 78,791 | 422,408 | 0% | `RE_468` | `J10_PNEUMONIA` |
| Chronic obstructive pulmonary disease | named cause | `J10_COPD` | 496 (ours) | 24,138 | 401,882 | 14% | `RE_474` | `J10_COPD` |
| Chronic kidney disease | named cause, endpoint changed | `N14_CHRONKIDNEYDIS` | 585.3 | 12,787 | 267,121 | 1% | `GU_582.2` | `icd10-N18-both_sexes` |
| Gallbladder and biliary diseases | named cause | `K11_CHOLELITH` | 574.1 | 49,834 | 248,870 | 3% | `GI_550.1` | `K11_CHOLELITH` |
| Non-rheumatic valvular heart disease | named cause | `I9_VHD` | 395 | 28,602 | 226,271 | 20% | `CV_413` (partial) | `phecode-395-both_sexes` |
| Prostate cancer | named cause | `C3_PROSTATE_EXALLC` | 185 (ours) | 20,368 | 226,095 | 21% | `CA_107.2` | `phecode-185-males` |
| Low back pain | flagged | `M13_LOWBACKPAINORANDSCIATICA` | none | 60,099 | 211,520 | 0% | `MS_718.4` (partial) | to build |
| Stroke | named cause, endpoint changed | `I9_STR` | 433.2 (ours) | 34,110 | 207,521 | 3% | `CV_431.1` (partial) | `I9_STR` |
| Osteoarthritis knee | named cause | `M13_ARTHROSIS_KNEE` | none | 61,356 | 205,425 | 28% | none | `M13_ARTHROSIS_KNEE` |
| Gout | named cause | `M13_GOUT` | 274.1 | 12,342 | 199,582 | 35% | `MS_703.1` | `phecode-274.1-both_sexes` |
| Urolithiasis | flagged | `N14_CALCUKIDUR` | 594 | 12,999 | 193,850 | 0% | `GU_585` (partial) | `N14_CALCUKIDUR` |
| Malignant skin melanoma | named cause, small | `C3_MELANOMA_SKIN_EXALLC` | 172.1 (ours, partial) | 5,753 | 184,909 | 23% | `CA_103.1` (partial) | `icd10-C43-both_sexes` |
| Lower extremity peripheral arterial disease | named cause, endpoint changed | `I9_ATHSCLE` | 440 (ours) | 19,807 | 155,330 | 4% | `CV_436.2` (partial) | `I9_ATHSCLE` |
| Gastritis and duodenitis | flagged | `K11_OTHGASTR` | 535 (ours) | 10,062 | 118,341 | 14% | `GI_522.9` (partial) | to build |
| Psoriasis | flagged | `L12_PSORIASIS` | 696.4 | 12,760 | 112,471 | 1% | `DE_664.4` | `L12_PSORIASIS` |
| Osteoarthritis hip | named cause | `M13_ARTHTROSIS_COX` | none | 30,802 | 112,237 | 33% | none | `M13_ARTHTROSIS_COX` |
| Peptic ulcer disease | named cause | `K11_GASTRODUOULC` | 531 | 12,074 | 110,153 | 13% | `GI_513` (partial) | `K11_GASTRODUOULC` |
| Cardiomyopathy and myocarditis | named cause, small | `I9_CARDMYO` | 425 | 7,649 | 108,807 | 24% | `CV_414` | `I9_CARDMYO` |
| Breast cancer | named cause | `C3_BREAST_EXALLC` | 174.1 (female-only form of FinnGen's pair) | 24,270 | 95,212 | 14% | `CA_105.1` | `phecode-174.11-females` |
| Alzheimer's disease and other dementias | named cause, endpoint changed | `F5_DEMENTIA` | none | 24,864 | 94,458 | 1% | `NS_328.1` (partial) | to build |
| Tracheal, bronchus, and lung cancer | named cause | `C3_BRONCHUS_LUNG_EXALLC` | 165.1 | 9,639 | 88,334 | 23% | `CA_102.1` | `icd10-C34-both_sexes` |
| Colon and rectum cancer | named cause | `C3_COLORECTAL_EXALLC` | 153 (ours) | 11,790 | 86,505 | 22% | `CA_101.41` | `C3_COLORECTAL_EXALLC` |
| Paralytic ileus and intestinal obstruction | flagged | `K11_ILEUS` | 560 | 11,750 | 85,258 | 19% | `GI_514.2` (partial) | `phecode-560-both_sexes` |
| Genital prolapse | named cause | `N14_FEMGENPROL` | 618 (ours) | 23,074 | 84,731 | 50% | `GU_623` | `N14_FEMGENPROL` |
| Varicella and herpes zoster | flagged | `AB1_ZOSTER` | 053 | 7,132 | 72,976 | 3% | `ID_052.32` | `AB1_ZOSTER` |
| Pancreatitis | flagged | `K11_ACUTPANC` | 577.1 | 8,446 | 63,078 | 11% | `GI_554.11` | `icd10-K85-both_sexes` |
| Bladder cancer | named cause, small | `C3_BLADDER_EXALLC` | 189.21 | 4,852 | 60,805 | 24% | `CA_108.5` (partial) | `phecode-189.21-both_sexes` |
| Parkinson's disease | named cause | `G6_PARKINSON` | 332 | 5,861 | 57,310 | 0% | `NS_324.11` | `phecode-332-both_sexes` |

**N<sub>eff</sub> from 12,000 to 51,000 (13).**

| Disease | Status | FinnGen endpoint | MVP phecode | FinnGen cases | N<sub>eff</sub>, FinnGen + MVP | Controls FinnGen removed | All of Us phecodeX | UKB phenotype |
|---|---|---|---|---|---|---|---|---|
| Other non-Hodgkin lymphoma | named cause, small | `C3_NONHODGKIN_EXALLC` | 202.2 | 5,225 | 43,944 | 24% | `CA_122.2` | `C3_NONHODGKIN_EXALLC` |
| Kidney cancer | named cause, small | `C3_KIDNEY_NOTRENALPELVIS_EXALLC` | 189.11 | 3,926 | 38,735 | 24% | `CA_108.41` | `phecode-189.11-both_sexes` |
| Interstitial lung disease and pulmonary sarcoidosis | named cause, small | `IPF` | 502 | 2,700 | 33,696 | 1% | `RE_481.4` | `phecode-502-both_sexes` |
| Subarachnoid hemorrhage | named cause, small | `I9_SAHANEUR` | 430.1 (ours, partial) | 6,849 | 29,931 | 8% | `CV_430.1` (partial) | `I9_SAHANEUR` |
| Lip and oral cavity cancer | named cause, small | `C3_ORALCAVITY_EXALLC` | 145 (ours, partial) | 1,614 | 24,396 | 24% | `CA_100.1` | `C3_ORALCAVITY_EXALLC` |
| Thyroid cancer | named cause, small | `C3_THYROID_GLAND_EXALLC` | 193 | 2,859 | 20,780 | 24% | `CA_110.1` | `C3_THYROID_GLAND_EXALLC` |
| Pancreatic cancer | named cause, small | `C3_PANCREAS_EXALLC` | 157 | 3,139 | 19,941 | 24% | `CA_101.8` | `phecode-157-both_sexes` |
| Vascular intestinal disorders | named cause, small | `K11_VASCINT` | 441 | 2,545 | 16,241 | 21% | `GI_517` | `phecode-441-both_sexes` |
| Uterine cancer | named cause, small | `C3_CORPUS_UTERI_EXALLC` | none | 3,490 | 13,744 | 20% | `CA_106.21` | `C3_CORPUS_UTERI_EXALLC` |
| Stomach cancer | named cause, small | `C3_STOMACH_EXALLC` | 151 | 2,296 | 13,724 | 24% | `CA_101.2` | `C3_STOMACH_EXALLC` |
| Esophageal cancer | named cause, small | `C3_OESOPHAGUS_EXALLC` | 150 | 1,277 | 13,284 | 24% | `CA_101.1` | `icd10-C15-both_sexes` |
| Multiple myeloma | named cause, small | `CD2_MULTIPLE_MYELOMA_PLASMA_CELL_EXALLC` | 204.4 (ours) | 1,593 | 12,873 | 24% | `CA_123` | `icd10-C90-both_sexes` |
| Brain and central nervous system cancer | named cause, small | `C3_BRAIN_EXALLC` | 191.11 | 1,894 | 12,321 | 24% | `CA_109.3` | `C3_BRAIN_EXALLC` |

**N<sub>eff</sub> below 12,000 (1).**

| Disease | Status | FinnGen endpoint | MVP phecode | FinnGen cases | N<sub>eff</sub>, FinnGen + MVP | Controls FinnGen removed | All of Us phecodeX | UKB phenotype |
|---|---|---|---|---|---|---|---|---|
| Ovarian cancer | named cause, small | `C3_OVARY_EXALLC` | none | 2,339 | 9,258 | 21% | `CA_106.3` | `phecode-184.11-females` |

"MVP phecode" is FinnGen's published pair unless marked as ours (section 3.6). N<sub>eff</sub> counts FinnGen
and MVP European ancestry; All of Us is not yet in it. "All of Us phecodeX" is the code requested for that
disease (section 3.2). "To build" means FinnGen's table has no UK Biobank phenotype, so the replication
after the freeze defines one.

**The ceiling.** GenomicSEM needs more jackknife blocks than the covariance matrix has elements, and warns
above 1,000 blocks; 43 traits give 991. The plan keeps at most 43 indicators. Whether the ceiling and the
ladder stay is open (asked 15 December; section 5.3).

**Sex-specific diseases.** Six candidates are limited to one sex in every cohort: FinnGen defines the
endpoint in one sex, and MVP's published run analyses these phecodes in the affected sex.

| Sex | Disease | FinnGen cases | MVP cases | N<sub>eff</sub>, FinnGen + MVP | All of Us phecodeX |
|---|---|---|---|---|---|
| Men | Benign prostatic hyperplasia | 41,137 | 138,928 | 483,582 | `GU_602.1` |
| Men | Prostate cancer | 20,368 | 42,997 | 226,095 | `CA_107.2` |
| Women | Breast cancer | 24,270 | 2,053 | 95,212 | `CA_105.1` |
| Women | Genital prolapse | 23,074 | 1,671 | 84,731 | `GU_623` |
| Women | Uterine cancer | 3,490 | none | 13,744 | `CA_106.21` |
| Women | Ovarian cancer | 2,339 | none | 9,258 | `CA_106.3` |

Cervical cancer is the only other sex-specific cause in the ARD list, and the review dropped it as not a
disease of ageing.

Three ways to treat them (decision 13 in section 0):

1. **Ordinary indicators in the one model**, as drafted. LDSC needs neither shared participants nor the same
   sex to estimate a genetic correlation: it correlates SNP effects across the autosomes. The correlations of
   these six with the other diseases are then cross-sex quantities, and the paper says so. In UKB each is
   evaluated in the sex it affects.
2. **Drop them.** The model loses prostate and breast cancer, two of the three best-powered cancers (the third is melanoma).
3. **Sex-specific factors.** A factor needs three indicators (section 5.3). Men have two, and FinnGen has no
   third male-only disease of ageing: its other male-only endpoints with 5,000 cases are phimosis, prostatitis
   and hydrocele. Women have two well-powered diseases; a third depends on uterine cancer passing the power
   rule, and the factor would then rest on one small GWAS. Neither sex has enough.

**Decided on 9 December: option 1.** The six stay as ordinary indicators. The model is refitted without
them as a sensitivity analysis, and the residual correlations within each sex are reported (prostatic
hyperplasia with prostate cancer; the women's four).

**How the review treats the named causes.**

- **The eight arguable ones are in, flagged:** pneumonia, shingles, low back pain, psoriasis, kidney stones,
  gastritis, pancreatitis and ileus. The GBD list is the published definition and the UKB map you approved
  kept them, so my doubts are a reason for a leave-out sensitivity analysis, not for excluding them.
- **Where FinnGen published no MVP pair** we pair MVP ourselves wherever a phecode matches: 12 of the 18
  (section 3.6). Six stay without MVP: knee and hip osteoarthritis, low back pain, dementia (MVP withheld
  it), uterine and ovarian cancer.

**Still out.** The six bad matches ("other neoplasms" had matched genital polyps; liver cancer a biliary
endpoint; edentulism dental disorders; myocarditis sarcoidosis). Fourteen units that are infections, symptoms
or consequences of care (cellulitis and the other skin infections, encephalitis, tetanus, rabies, hepatitis
C, neck pain, pruritus, contact dermatitis, decubitus ulcer, endocarditis, cervical cancer, adverse effects of
treatment). The 11 mixed units and every disease inside them. The seven R and Z codes of the UKB model, which
have no endpoint outside UKB.

**Diseases that are not named causes: none enter (closed on 9 December).** The level-2 remainders of the map
hold about 70 codes with a FinnGen endpoint. Some are classic diseases of ageing: hypertension (154,630
FinnGen cases, MVP pair 401), heart failure (37,653; 428), varicose veins (38,467; 454.1), pulmonary embolism
(12,762; 415.1), aortic aneurysm (9,937; 442.1), non-melanoma skin cancer (28,424; 172.2) and osteoporosis
(10,461; 743.1 by our rule). Others are not: appendicitis, irritable bowel syndrome, cystitis, allergic
rhinitis. In UKB all of them were candidates and low power kept nearly all out (heart failure had h² Z of
2.0). With five to eight times the sample most would pass, so power no longer does the gatekeeping for this
group and a rule has to.

I had put three options: named causes plus the nine remainder diseases of the UKB model; those plus the
seven above as a pre-specified extended model; or every remainder code with an endpoint. Your rule of 9
December is stricter than all three and simpler to state: a named cause, or nothing. You named asthma, lipid
disorders, obesity and hypothyroidism; applying the rule to the other five and to the seven above is my
reading of it. So there is no extended model.

What it costs, and what stays possible:

- A reader will look for hypertension, heart failure, obesity and lipid disorders. The answer is the rule:
  none is a named cause of the age-related list, and no disease was added by hand.
- These diseases can still be outcomes. Section 6 already tests the factor scores against diseases that
  were not indicators, and the 16 dropped here are natural members of that set (my proposal, not decided).
- Their FinnGen and MVP files are set aside in `data/dropped_20261209/`, not deleted.

### 2.5 From draft to frozen map

1. You amend and sign off the review table.
2. The map and the indicator list are frozen with their sha256 before any genetic correlation is computed.

No endpoint is checked in UK Biobank records before the freeze (your rule of 15 December).

## 3. Summary statistics without UKB

### 3.1 What exists

| Source | Public | European N | Phenotypes | GWAS | Controls | Build |
|---|---|---|---|---|---|---|
| FinnGen release 12 | Yes, open bucket | 500,348 | 2,469 endpoints from national registers | REGENIE, log odds ratio | Non-cases minus people with related diagnoses | GRCh38 |
| FinnGen release 13 | Yes | 500,186, same participants | 2,754; cancer endpoints renamed | Same | Same | GRCh38 |
| MVP (Verma et al. 2024), in two analyses (below) | Yes, dbGaP phs002453, no application | Up to 451,195 in the published analysis | 1,243 phecodes released for Europeans; case = two or more codes, control = none. All "mental disorder" phecodes withheld, dementia included | SAIGE, odds ratio and confidence interval | Everyone with no code for that phecode | GRCh38 (checked on rs3094315) |
| All of Us, All by All tables | No: Researcher Workbench, Controlled Tier; export on request (section 3.2) | Not confirmed | phecodeX codes from health records, and other categories | Reported as SAIGE; to be confirmed | Not confirmed | GRCh38 |
| UKB, held out | Pan-UKB European GWAS public; individual-level data local | 420,531 GWAS; 333,000 local | ICD-10 codes and phecodes | SAIGE | Everyone else (ICD-10); up to about 6% removed (phecodes) | GRCh37 |

FinnGen files, all under `storage.googleapis.com/finngen-public-data-r12/`:

| File | Endpoints | Size each | Cohort columns |
|---|---|---|---|
| `meta_analysis/mvp_ukbb/summary_stats_filtered/<EP>_meta_out_filtered.tsv.gz` | 330 | 2.2 GB | `fg_*`, `MVP_EUR_*`, `MVP_AFR_*`, `MVP_HIS_*`, `ukbb_*` |
| `meta_analysis/ukbb/summary_stats/finngen_R12_<EP>_meta_out.tsv.gz` | 864 | 1.7 GB | `FINNGEN_*`, `UKBB_*` |
| `summary_stats/release/finngen_R12_<EP>.gz` | 2,469 | 0.8 GB | FinnGen only |

The UKB columns are the Pan-UKB European GWAS: the case counts in FinnGen's table equal Pan-UKB's
European counts (19,233 for phecode 427.2; 37,672 for 411).

**MVP's two analyses.** MVP ran its whole analysis twice (dbGaP README, copied to `refs/`). The first used
its HARE groups, which combine self-reported race and ethnicity with genetics, and did not analyse
sex-specific phecodes. The second used genetically inferred ancestry (GIA), analysed sex-specific phecodes in
the affected sex, and is the analysis of the published paper. dbGaP holds both. FinnGen's files hold the
first: the MVP sample sizes in FinnGen's table are those of the HARE files (gout: 42,535 cases, against
42,034 in the GIA file), and FinnGen's label for the Hispanic group, HIS, is HARE's. That is why FinnGen
paired no MVP phenotype with prostatic hyperplasia or prostate cancer, and why its breast-cancer pair sets a
both-sex MVP analysis against a female-only FinnGen one. Across the 31 candidates FinnGen paired, the GIA
European group is 1 to 2% smaller than the HARE one.

The two give the same picture. For COPD, which both have, Z statistics correlate 0.988 over 8.4 million
shared variants; at the genome-wide significant variants of the HARE version the effects correlate 0.9955
with a slope of 0.97, and none changes sign (`scripts/mvp_compare_releases.R`).

**Decided on 8 December: the published analysis for every MVP phenotype.** It is one MVP definition
throughout, the one a reader will look up, defined by genetic ancestry as LDSC wants, and it has the
sex-specific diseases. Against the earlier run it costs 1 to 2% of MVP's sample, and all 43 MVP files go
through our script, which reproduces FinnGen's MVP columns exactly (section 3.3) and keeps the strongest SNPs
that FinnGen's columns lose to p-value underflow. FinnGen's own MVP columns are then used only inside
FinnGen's ready-made column, in the sensitivity analysis.

One pairing changes with the decision. For breast cancer FinnGen's pair, phecode 174, is a both-sex analysis,
because the earlier run had no sex-specific phecodes. The published run has the female-only form of the
same phecode (174.1: 2,053 cases, 30,661 controls), which matches FinnGen's female-only endpoint, so I have
switched to it. Say if you would rather keep FinnGen's pair.

**Columns.** `ukbb_*` and everything computed with it (`all_inv_var_meta_*`, `leave_fg_*`, `leave_MVP_*`)
contain UKB and never enter discovery. `leave_ukbb_*` is FinnGen's own inverse-variance meta-analysis of
FinnGen with the MVP ancestry groups, UKB left out. It is kept for the sensitivity analysis only; the main
analysis combines `fg_*` and `MVP_EUR_*` (section 3.3).

One defect found in the pilot: FinnGen recomputed MVP standard errors from p-values, so MVP SNPs whose
p-value underflowed to zero are missing. The lead atrial-fibrillation SNP rs2200733 is an example. At those
SNPs the meta-analysis rests on the other cohorts. We do not refill them.

**Release 12 (decided).** FinnGen's harmonised FinnGen–MVP files exist only for release 12, so release 12
is used throughout, for the FinnGen-alone indicators too. Release 13 has the same participants with a median
6% more cases for our diseases, which inside a FinnGen–MVP analysis is 2–3% of the sample. It is not worth a
second release in the methods.

### 3.2 All of Us: a third cohort, through its Researcher Workbench

**Decided on 8 December:** All of Us European-ancestry GWAS join the meta-analysis. You sent the large
download request on 9 December 2026, for the 47 codes of the current list (you confirmed this the same
day), and had the 47 files on 15 December 2026. They go in `data/allofus/` as delivered, not in `aou/`,
which is part of the repository. This section holds what I could establish, the phenotype list, and what
happens when the data arrive.

**What the resource is.** All of Us ran GWAS of several thousand phenotypes in its sequenced participants,
one per ancestry group, and released them as the "All by All" tables. They sit in the Controlled Tier of the
Researcher Workbench as Hail tables; the public browser shows them and offers no download. Diagnoses are
phecodeX codes built from participants' health records.

I could not read All of Us's own documentation, because its support site refuses automated readers. The
paragraph above rests on a university library's summary of the release (November 2024: "nearly 250,000
participants", "approximately 3,400 phenotypes" in six groups, phecodeX among them) and on search-engine
summaries of the support article, which now places the tables in the "Controlled Tier v8" collection with
"almost 400,000" sequenced participants. Treat the details as unconfirmed until you have read the pages
listed at the end of this section.

**Rules for taking results out.**

- *Read in full* (Data and Statistics Dissemination Policy, version of 12 May 2020): participant-level data
  never leave the Workbench; no count of 1 to 20 participants may be published or distributed, nor any
  statistic from which one can be derived; exceptions "will be rare".
- *From search summaries only:* summary statistics without row-level data may be downloaded, a GWAS file
  being the example given; allele counts below 40 must be censored when results are shared; a download above
  the egress threshold needs a Large Download Request (a summary of the data and a statement that no
  participant-level data are included), and an unannounced large download suspends the account automatically.

**The request** is `aou/allofus_request.md`, with the list alone in `aou/allofus_request_list.tsv`. It is
written to sit inside those rules: the European group only; genome-wide single-variant results; variants
with minor-allele frequency of at least 0.5%, where even a GWAS of 50,000 people has 500 copies of the rarer
allele; allele frequency in the whole analysis sample, never by case status; case and control totals per
phenotype. That is about 10 million variants and 0.25 GB per phenotype, about 12 GB for all 47. The sizes
are my estimate from the FinnGen files.

The list was cut from 61 codes to 47 on 9 December, with the nine dropped candidates and the extended model.
No longer wanted: `NS_333.1`, `EM_236.1`, `EM_239`, `EM_200.12`, `GI_523`, `RE_475` and `CV_439` (sleep
apnoea, obesity, lipid disorders, hypothyroidism, diverticular disease, asthma and haemorrhoids; shoulder
lesions and non-infective gastroenteritis never had a code), and `CV_401`, `CV_424`, `CV_444.11`, `CV_440.3`,
`CV_438.1`, `CA_103.2` and `MS_726.1` (hypertension, heart failure, varicose veins, pulmonary embolism, aortic
aneurysm, non-melanoma skin cancer and osteoporosis). The request that went to All of Us was the 47-code
list, so none of these 14 was asked for.

**The European-group GWAS, not All of Us's own meta-analysis.** All of Us also publishes a meta-analysis
across its ancestry groups for each phenotype. It is not what we take. A meta-analysis of meta-analyses is
sound in itself: with inverse-variance weights and independent cohorts it equals one meta-analysis of all
the parts. The objection is ancestry. Roughly two-fifths of All of Us's sequenced participants are outside
its European group (about 227,000 of almost 400,000 are in it; figures from the earlier look-up and a search
summary, not read at source), so its meta-analysis would break the single-ancestry design far more than
FinnGen's ready-made column, at 11%, would have. Taking the European group also keeps each cohort's result
separate, which the cross-cohort checks need.

**Phenotype matching.** The rule is the one FinnGen used for MVP: overlap of ICD-10 code sets, here between
the FinnGen endpoint and each phecodeX code (`scripts/build_aou_request.py`; phecodeX maps from the authors'
public repository, in `refs/phecodeX/`). phecodeX is published with a WHO ICD-10 map and an ICD-10-CM map.
The WHO map ranks the codes, because FinnGen's definitions and the UKB code frequencies used as weights are
WHO ICD-10. The ICD-10-CM map, which is what All of Us records, decides only where the WHO map cannot carry
the concept. That happened twice: female breast cancer and pulmonary fibrosis. The matches were fixed on
code overlap alone, before any All of Us result was seen.

| | Candidates (49) |
|---|---|
| Close match (overlap ≥ 0.8) | 33 |
| Partial match (0.5 to 0.8) | 14 |
| No phecodeX code | 2 |

**No code (2).** Knee and hip osteoarthritis: phecodeX has one osteoarthritis code for all joints. These two
stay without All of Us.

**Partial matches (14).** Each is the same disease with a wider or narrower boundary.

| Disease | phecodeX code | Overlap | What differs |
|---|---|---|---|
| Ischemic heart disease | `CV_404` Ischemic heart disease | 0.65 | phecodeX codes angina separately (CV_403; a quarter of FinnGen's definition) and adds bypass and angioplasty status codes |
| Benign and in situ intestinal neoplasms | `CA_136.4` Benign neoplasm of colon, rectum, anus and anal canal | 0.52 | phecodeX adds colon, rectal and anal polyps (K63.5, K62.0, K62.1) |
| Non-rheumatic valvular heart disease | `CV_413` Heart valve disorders | 0.52 | phecodeX adds rheumatic and multiple-valve disease (I05-I08) and prosthetic-valve status |
| Peptic ulcer disease | `GI_513` Peptic ulcer | 0.67 | phecodeX adds oesophageal ulcer (K22.1) |
| Stroke | `CV_431.1` Stroke | 0.72 | phecodeX adds subarachnoid haemorrhage (I60) and sequelae of stroke (I69) |
| Alzheimer's disease and other dementias | `NS_328.1` Dementias | 0.64 | phecodeX adds Alzheimer's disease coded G30 and delirium superimposed on dementia |
| Lower extremity peripheral arterial disease | `CV_436.2` Atherosclerosis of the extremities | 0.53 | FinnGen's release 12 endpoint also counts atherosclerosis of the aorta and other arteries (half of its definition); the phecodeX code is the GBD cause itself |
| Low back pain | `MS_718.4` Low back pain | 0.72 | FinnGen's endpoint also counts sciatica (M54.3, M54.4), which phecodeX codes separately (MS_718.5) |
| Urolithiasis | `GU_585` Kidney stone disease | 0.72 | phecodeX adds renal colic (N23) and bladder and urethral stones (N21) |
| Paralytic ileus and intestinal obstruction | `GI_514.2` Intestinal obstruction | 0.53 | phecodeX codes ileus (K56.0, K56.7), volvulus and intussusception separately and adds obstructed hernias; weak match |
| Gastritis and duodenitis | `GI_522.9` Gastritis | 0.65 | FinnGen's endpoint also counts duodenitis (K29.8); phecodeX adds acute and chronic unspecified gastritis |
| Bladder cancer | `CA_108.5` Malignant neoplasm of the bladder | 0.79 | phecodeX adds carcinoma in situ and neoplasm of uncertain behaviour of the bladder (D09.0, D41.4) |
| Subarachnoid hemorrhage | `CV_430.1` Nontraumatic subarachnoid hemorrhage | 0.63 | FinnGen's endpoint also counts unruptured cerebral aneurysm (I67.1, a third of its definition) |
| Malignant skin melanoma | `CA_103.1` Melanomas of skin | 0.73 | phecodeX adds melanoma in situ (D03) |

Many phecodeX cancer codes also count carcinoma in situ, neoplasms of uncertain behaviour and "personal
history of" codes; FinnGen's cancers come from the cancer registry. Six codes are specific to one sex, as
the FinnGen endpoints are. Every match is in `aou/allofus_phecodeX_map.tsv`, and the three best-ranked codes
for each disease under each map are in `aou/phecodeX_match_ranked.tsv`.

**What it adds.** A median N<sub>eff</sub> of 13,448 per disease (951 to 126,762; reflux largest), a median 11% of
each disease's total. All of Us is smaller than FinnGen and MVP, so for the 43 diseases with all three
cohorts the gain is modest. It matters most for the four
that have a phecodeX code and no MVP phenotype: low back pain, dementia, uterine cancer and ovarian cancer. The case and control counts of all 47 are in `map_draft/candidate_cohorts.tsv`.

**When the data arrive.**

1. Align to FinnGen's variants by GRCh38 position and alleles, flipping the effect where reference and
   alternate are swapped. Drop variants whose allele frequency differs from MVP's European frequency by more
   than 0.2, the threshold FinnGen applied to MVP and UKB.
2. Run LDSC on each phenotype alone: h², intercept, and the genetic correlation with FinnGen's GWAS of the
   same disease. The rule of section 3.3 applies: the All of Us GWAS is pooled unless that correlation is
   confidently below 0.8.
3. Meta-analyse (section 3.3).

**Timing (decided 9 December; decision 6 in section 0).** We wait for All of Us, with no cut-off date, so
the covariance matrices, EFA and CFA are run once, on the complete discovery data. Nothing starts until you
say so. I read that as every phase from 3 on (section 5.2), although phases 3 and 4 do not themselves need
All of Us. The fallback I had proposed (build the model on FinnGen and MVP after a set date and keep All of Us
for replication) is not adopted.

**Checked on 15 December** (`data/logs/verify_aou.sh`, `data/logs/aou_verify.tsv`). The 47 files are exactly
the 47 requested codes, European group, data release 8 (from the file names). Each passes gzip integrity,
holds 12.5 million variants with effect-allele frequency between 0.005 and 0.995, a positive standard
error on every row, and one case and one control count throughout. Positions are GRCh38 and the effect
allele is the alternate allele: the known risk alleles have the known direction at TCF7L2 (type 2
diabetes), ABCG2 (gout) and APOE (dementia). Sex-specific phenotypes were run in the affected sex (66,000 to
70,000 men, 104,000 to 106,000 women, against a median of 174,000 for the others).

**Still to confirm with All of Us.**

- The GWAS software, model and covariates.
- Settled: the list holds no phenotypes coded with the original phecodes (version 1.2), so phecodeX is the
  only disease coding All of Us offers.
- How the tables are to be cited.

Pages I could not read, all under `support.researchallofus.org/hc/en-us/articles/`: `27049847988884` (the
All by All tables), `48941559021716` (Large Download Requests), `4407354684052` (Egress Alert Policy),
`8952792258580` (Downloading and Disseminating Genomic Data) and `360043016291` (how to comply with the
dissemination policy).

### 3.3 The discovery GWAS: our own meta-analysis of European-ancestry cohorts

**Decided on 8 December (third revision).** For each disease we meta-analyse the European-ancestry cohorts
ourselves: FinnGen release 12, MVP European ancestry, and All of Us European ancestry once we have it.
FinnGen's ready-made leave-UKB-out column is the sensitivity analysis, not the main one.

**What FinnGen's files hold.** Each file has the per-cohort results (FinnGen; MVP European, African and
Hispanic ancestry; UKB) and FinnGen's inverse-variance meta-analyses of them: all together, and
leave-one-out versions. `leave_ukbb_*` is the one without UKB, and it includes all the MVP groups. There is
no ready-made column for FinnGen with MVP European ancestry only. Eleven of our 31 files have no MVP
Hispanic columns, and six of those no African ones, because MVP ran no GWAS in those groups.

**Why the ready-made column is not the main analysis.** Across the 31 paired candidates, MVP's African- and
Hispanic-ancestry groups supply a median 11% of its effective sample (range 0 to 25%). This is not
population stratification: each group's GWAS was run within its own ancestry and adjusted there, and only
the results were combined. That is standard practice for finding loci, which is what the column was built
for. The difficulty is narrower. LDSC, GenomicSEM and the score methods read a GWAS against the LD pattern
of one population, and a mixed-ancestry GWAS has no single LD pattern.

How much that matters, measured on the four pilot diseases (`scripts/pilot_published_meta.R`; same SNPs and
QC for both; each cell is ready-made column / European-only):

| Disease | Non-European share of N<sub>eff</sub> | Liability h² | h² Z | LDSC intercept | HM3 SNPs with p < 5 × 10<sup>−8</sup> |
|---|---|---|---|---|---|
| Atrial fibrillation | 10% | 0.164 / 0.177 | 16.6 / 16.1 | 1.30 / 1.33 | 7,244 / 7,344 |
| Ischaemic heart disease | 15% | 0.128 / 0.147 | 24.1 / 23.5 | 1.35 / 1.39 | 7,159 / 7,245 |
| Type 2 diabetes | 19% | 0.234 / 0.277 | 26.8 / 26.5 | 1.63 / 1.65 | 20,348 / 19,642 |
| Gout | 24% | 0.142 / 0.175 | 14.9 / 15.1 | 1.21 / 1.23 | 4,073 / 3,823 |

| Genetic correlation (SE) | Ready-made column | European-only |
|---|---|---|
| Atrial fibrillation – ischaemic heart disease | 0.392 (0.021) | 0.392 (0.021) |
| Atrial fibrillation – type 2 diabetes | 0.240 (0.018) | 0.245 (0.019) |
| Atrial fibrillation – gout | 0.252 (0.020) | 0.250 (0.021) |
| Ischaemic heart disease – type 2 diabetes | 0.463 (0.019) | 0.470 (0.020) |
| Ischaemic heart disease – gout | 0.301 (0.020) | 0.302 (0.021) |
| Type 2 diabetes – gout | 0.308 (0.019) | 0.313 (0.019) |

The two versions of the same disease correlate 1.02 to 1.05 (SE 0.04 to 0.06).

- **Structure: no difference.** No correlation moves by more than 0.007, a third of a standard error.
- **Significance: no difference.** h² Z and the number of significant SNPs are within 6%.
- **Heritability: 7–19% lower with the ready-made column**, because European LD scores read the signal of the
  added samples poorly.
- **Downstream.** PRS-CS, LDpred2 and SBayesRC model LD with a European panel, and GenomicSEM's own guidance
  asks for one ancestry throughout, so a reviewer who knows it will ask.

So the ready-made column would have given the same structure. The European-only version costs nothing
extra and leaves nothing about ancestry to explain, which is why it is the main analysis.

**Method.** Fixed-effect inverse-variance weighting at each variant, the formula of FinnGen's own pipeline:

    b = Σ(b_i / se_i²) / Σ(1 / se_i²),    se = 1 / √Σ(1 / se_i²)

over the cohorts that report the variant, with Cochran's Q for heterogeneity. A variant reported by one
cohort keeps that cohort's estimate. Each variant carries the summed N<sub>eff</sub> of the cohorts present.

- **FinnGen** is the `fg_*` columns of FinnGen's files.
- **MVP** is the published analysis from dbGaP for all 43 phenotypes, put on FinnGen's variants by
  `scripts/mvp_align.R`. The script repeats what FinnGen did to MVP for its own files: imputation r² ≥ 0.6,
  the effect expressed for FinnGen's alternate allele, standard errors recomputed from p-values. Checked on
  gout with the MVP version FinnGen used: every one of the 8,514,512 variants with an MVP effect in FinnGen's
  file is reproduced; effects agree with correlation 0.999999 and slope 1.00000; standard errors have a
  median ratio of 1.0000 (1st to 99th percentile 0.996 to 1.004). Two things are done differently on purpose.
  FinnGen's comparison with gnomAD is replaced by a comparison with FinnGen's own allele frequency (0.13% of
  variants differ by more than 0.2 and are dropped). And variants whose MVP p-value underflowed to zero,
  which FinnGen's files lose, are kept with the standard error of the published confidence interval, as MVP's
  metadata advises. At strongly associated variants that standard error is larger than the p-value-based one
  by 7% (prostatic hyperplasia) to 13% (COPD) at the median, so those variants are slightly under-weighted.
- **All of Us** is aligned to FinnGen's variants in the same way (section 3.2).
- **Check of the code.** Given FinnGen's four inputs, it reproduces FinnGen's published leave-UKB-out
  column: median difference in effect 2 × 10<sup>−6</sup> over the first 300,000 rows of the type 2 diabetes
  file. The European-only version has already run for the four pilot diseases. This check was run
  interactively and its script and output were not saved; it is repeated with committed code and a saved
  log when the meta-analysis stage is written.
- **Phenotype pairs.** FinnGen's published pairs for 31 MVP phenotypes (breast cancer in its female-only
  form, section 3.1); by the same overlap rule, our own pairs for 12 more MVP phenotypes (section 3.6) and
  for All of Us (section 3.2).

**Scale.** FinnGen and MVP report log odds ratios from logistic mixed models (REGENIE; SAIGE), which is what
makes the inverse-variance combination valid; All of Us is reported to use SAIGE as well, to be confirmed.
For the liability scale each GWAS is entered with the sum of its cohorts' N<sub>eff</sub>, sample prevalence
0.5 as the wiki prescribes, and the pooled case fraction of those cohorts as the population prevalence.
FinnGen recruits partly through hospital biobanks, so that fraction overstates population prevalence;
standardised loadings and fit do not depend on it.

**Agreement between cohorts (decided 15 December; the rule is my choice, at your request).** Before pooling,
the MVP and All of Us GWAS of each disease are compared with FinnGen's GWAS of the same disease by
bivariate LDSC. A cohort's GWAS is left out of that disease's meta-analysis if the genetic correlation is
confidently below 0.8: its upper 95% confidence limit is below 0.8. FinnGen is the reference because its
endpoint defines every indicator. One rule for MVP and All of Us replaces the earlier 0.7 and 0.80 figures.
A cut on the estimate alone would drop small cohorts by chance (standard errors of 0.1 to 0.3 for small
diseases), and a small cohort carries little weight in the meta-analysis anyway. 0.8 rather than 0.7
because well-matched pairs in the pilot sat at 0.79 to 0.91 and pass this rule. Also reported for every
disease: the heterogeneity p-values, and h² and intercept in each cohort.

**MVP standard errors (open, asked 15 December).** MVP publishes odds ratios, 95% confidence intervals and
P values to four significant digits, and no standard errors or betas. We follow FinnGen and take the
standard error from the effect and its P value, which loses the variants whose odds ratio prints as 1 (0.2
to 1.5% per file) and is imprecise near 1. The confidence interval gives the standard error to within a
fraction of a percent at every variant.

**Ancestry and LD.** Finnish LD differs from the 1000 Genomes European panel (99 of whose 503 samples are
Finnish). Genetic correlations are less sensitive to that than heritabilities. The standing check is the
model refitted in FinnGen alone.

**Sex.** MVP is about 90% male, so for sex-limited diseases FinnGen carries nearly all the weight.

### 3.4 Pilot: four endpoints in FinnGen and MVP

HM3 SNPs for atrial fibrillation, ischaemic heart disease, type 2 diabetes and gout were streamed from
FinnGen's files (1,196,172 SNPs each; MVP present at 95%) and analysed with GenomicSEM's LDSC, each cohort
separately. Script `scripts/pilot_cross_cohort_rg.R`; outputs in `pilot/`. Exploratory. Run on 8 December,
before the All of Us files arrived: that is the only reason All of Us is not in these tables. The same
per-cohort checks with All of Us are phase 3.

**Heritability and LDSC behaviour** (liability scale with K = cohort case fraction; intercept ratio =
(intercept − 1)/(mean χ² − 1)).

| Disease | Cohort | N<sub>eff</sub> | Case fraction | h² | h² Z | Mean χ² | Intercept | Intercept ratio |
|---|---|---|---|---|---|---|---|---|
| Atrial fibrillation | FinnGen | 203,091 | 0.20 | 0.168 | 16.2 | 1.74 | 1.22 | 0.29 |
| | MVP | 249,258 | 0.17 | 0.207 | 12.8 | 2.25 | 1.31 | 0.25 |
| Ischaemic heart disease | FinnGen | 279,825 | 0.17 | 0.097 | 15.7 | 1.65 | 1.21 | 0.33 |
| | MVP | 379,365 | 0.34 | 0.198 | 17.8 | 2.57 | 1.48 | 0.30 |
| Gout | FinnGen | 47,507 | 0.04 | 0.133 | 8.9 | 1.27 | 1.07 | 0.25 |
| | MVP | 153,948 | 0.10 | 0.200 | 13.2 | 2.23 | 1.29 | 0.24 |
| Type 2 diabetes | FinnGen | 275,022 | 0.17 | 0.201 | 17.7 | 2.27 | 1.39 | 0.31 |
| | MVP | 402,913 | 0.36 | 0.338 | 19.4 | 3.77 | 1.76 | 0.28 |

**The same disease in FinnGen and MVP**: rg (SE) 0.80 (0.06) for atrial fibrillation, 0.91 (0.05) for
ischaemic heart disease, 0.79 (0.06) for gout and 0.90 (0.05) for type 2 diabetes.

**Different diseases within one cohort**: rg (SE).

| Pair | FinnGen | MVP | Controls FinnGen removes (first, second disease) |
|---|---|---|---|
| Atrial fibrillation – ischaemic heart disease | 0.49 (0.03) | 0.34 (0.03) | 42%, 0% |
| Atrial fibrillation – gout | 0.43 (0.04) | 0.21 (0.03) | 42%, 35% |
| Atrial fibrillation – type 2 diabetes | 0.33 (0.03) | 0.21 (0.03) | 42%, 3% |
| Ischaemic heart disease – gout | 0.40 (0.04) | 0.32 (0.03) | 0%, 35% |
| Ischaemic heart disease – type 2 diabetes | 0.38 (0.03) | 0.52 (0.03) | 0%, 3% |
| Gout – type 2 diabetes | 0.36 (0.04) | 0.33 (0.03) | 35%, 3% |

What this shows:

1. **FinnGen is higher wherever atrial fibrillation is involved**, by 0.12 to 0.22, which is what removing
   42% of its controls predicts (section 3.5).
2. **FinnGen also differs where controls are not the reason**: ischaemic heart disease and diabetes
   correlate 0.38 there and 0.52 in MVP.
3. **The same disease is not identical across cohorts.** FinnGen against MVP gives 0.79 to 0.91.
4. **LDSC intercepts are large in both cohorts**: a quarter to a third of the excess χ². Intercepts between
   cohorts that share nobody also reach 0.13 (diabetes, FinnGen with MVP). Sample overlap cannot produce
   that, and confounding shared between Finland and US veterans is unlikely. So part of these intercepts is
   genetic signal that the 1000 Genomes LD scores do not capture at these sample sizes. Three consequences:
   an intercept cannot serve as an overlap check; GenomicSEM's default genomic control, which multiplies
   standard errors by the square root of the intercept, would shrink MVP Z statistics by up to a quarter, so
   the factor GWAS is reported with and without it; and Finnish LD scores, built from FinnGen's public LD
   files, become a planned analysis to measure how much of FinnGen's intercept is LD mismatch.
5. **MVP loses 29% of HM3 SNPs to an imputation r² ≥ 0.9 filter**, leaving 0.80 million. The published files
   are filtered at 0.6 and keep 1.16 million, which is what the main analysis uses; 0.9 is a sensitivity
   analysis.

### 3.5 FinnGen's control exclusions

**Decided on 8 December: no correction.** The rest of this section is the record of why, and of what is
given up.

**The problem.** FinnGen's control-definition file (public, in `refs/`) removes from each endpoint's
controls everyone with a related diagnosis: any cardiovascular disease for atrial fibrillation, any
arthropathy for knee osteoarthritis and gout, any cancer for each cancer. The published GWAS therefore
contrasts cases with chapter-free controls. To first order,

    reported effect = effect against everyone else + w × effect of having another disease in the chapter

where w is the share of non-cases removed. Each endpoint becomes partly a proxy for its chapter, and
genetic correlations within a chapter rise. A factor model would then find chapter factors because of how
controls were defined.

**Size.** For the 63 matched endpoints, w has a median of 0.20. It is under 0.02 for 12 of them (ischaemic
heart disease, renal failure, hernia, Parkinson's disease, psoriasis among them), 0.02–0.10 for 10,
0.10–0.25 for 33 and above 0.25 for 8.

**Simulation** (400,000 people, 400 SNPs, w = 0.42 as for atrial fibrillation). The correlation between SNP
effects on the target disease and on a second disease in the chapter was 0.50 with everyone-else controls
and 0.73 with chapter-free controls.

**A correction from published files.** FinnGen also publishes the GWAS of most chapter endpoints with the
same control group: `FG_CVD`, `M13_ARTHROPATHIES`, `K11_OESSTODUO`, `J10_LOWCHRON`, `C3_CANCER_EXALLC`,
`K11_INTESTOTH`, `L12_DERMATITISECZEMA`. With b<sub>A</sub> the reported effect for disease A, b<sub>E</sub>
the effect for its chapter endpoint E, p = n<sub>A</sub>/n<sub>E</sub> and w as above,

    b_A(everyone-else controls) ≈ b_A × (1 + w·p/(1 − p)) − b_E × w/(1 − p)

with a standard error from the two published standard errors and their error correlation
√[(1/n<sub>E</sub> + 1/n<sub>C</sub>)/(1/n<sub>A</sub> + 1/n<sub>C</sub>)]. In the simulation the corrected
effects matched the everyone-else effects with slope 0.999 and r 1.0000, and the correlation returned to 0.50.

**The correction on real data.** Applied to FinnGen atrial fibrillation with `FG_CVD`
(`scripts/pilot_control_correction.R`; b = 1.145 b<sub>A</sub> − 0.567 b<sub>E</sub>):

| | FinnGen as released | FinnGen corrected | MVP |
|---|---|---|---|
| rg, atrial fibrillation – ischaemic heart disease | 0.49 (0.03) | 0.39 (0.03) | 0.34 (0.03) |
| rg, atrial fibrillation – type 2 diabetes | 0.33 (0.03) | 0.23 (0.03) | 0.21 (0.03) |
| rg of FinnGen atrial fibrillation with MVP's | 0.80 (0.06) | 0.84 (0.07) | |
| h² of atrial fibrillation, liability scale | 0.168 | 0.120 | 0.207 |

The correlations move towards MVP's, whose controls are everyone else, and the corrected correlations are
within 1.2 standard errors of MVP's. The corrected and released GWAS correlate 0.97, so the correction
removes a component; it does not replace the trait.

**What the correction buys, and what it does not.** Measured on the same diseases, with FinnGen and MVP
pooled (`scripts/pilot_pooling.R`):

| Atrial fibrillation GWAS | Mean χ² | HM3 SNPs with p < 5 × 10<sup>−8</sup> | h² Z | rg with ischaemic heart disease | rg with type 2 diabetes |
|---|---|---|---|---|---|
| FinnGen as released | 1.74 | 1,846 | 16.2 | 0.49 | 0.33 |
| FinnGen corrected | 1.70 | 2,089 | – | 0.39 | 0.23 |
| MVP | 2.25 | 3,691 | 12.8 | 0.34 | 0.21 |
| FinnGen as released + MVP | 2.76 | 6,016 | 13.7 | 0.40 | 0.25 |
| FinnGen corrected + MVP | 2.75 | 6,066 | 13.0 | 0.35 | 0.20 |

- **Significance: nothing.** Pooled signal changes by under 1%.
- **Fit: probably nothing, possibly worse.** Fit cannot be measured on four diseases. What moves is a handful
  of correlations, by about 0.05 once MVP is pooled in, which is two standard errors. Uncorrected data would
  if anything fit a model with chapter-like domains better, because the artefact has the shape of a factor.
- **Pooling alone** removes more than half of the inflation (0.49 to 0.40, against 0.34 in MVP) with no
  bespoke method. (These rows used an imputation r² ≥ 0.9 filter on MVP; without it the pooled value is 0.39,
  section 3.3.)

So the correction buys validity, not fit or power, and most of that validity comes free with pooling: pool
with MVP wherever a pair exists, state FinnGen's control definition in the methods, and report domain
factors that rest on indicators without MVP with that caveat.

The cost of leaving it out falls on the diseases that lose many controls and have little or no MVP data
(as the cohorts stand on 9 December): knee and hip osteoarthritis (28% and 33% of non-cases removed, no MVP;
gout shares their exclusion set), genital prolapse (50%; MVP supplies 7% of its sample), and breast, uterine
and ovarian cancer (14%, 20% and 21%; MVP supplies 8% for breast cancer and nothing for the other two; all
cancers share one exclusion set). A musculoskeletal or cancer domain factor found there cannot be told from
the shared-control artefact, and the paper would say so.

**If the correction is ever wanted** (a reviewer's request, say), it is one supplementary analysis. It is
not possible for valve disease, cardiomyopathy and dementia, whose chapter endpoints (`I9_OTHHEART`,
`F5_ORGANIC`) were not released; `DIABETES_FG` is missing too, but type 2 diabetes loses only 3% of its
controls.

### 3.6 Which GWAS represents each indicator

Each indicator's GWAS is the meta-analysis of section 3.3 over the European-ancestry cohorts that have a
matched phenotype (`map_draft/candidate_cohorts.tsv`).

| Cohorts with a matched phenotype | Candidates |
|---|---|
| FinnGen, MVP and All of Us | 43 |
| FinnGen and All of Us | 4: low back pain, dementia, uterine cancer, ovarian cancer |
| FinnGen alone | 2: knee osteoarthritis, hip osteoarthritis |

**MVP.** FinnGen paired 31 of the candidates with an MVP phecode. For the other 18 we pair MVP ourselves
(your decision of 8 December), by the rule used for All of Us: the phecode with the largest ICD-10 overlap
with the FinnGen endpoint, accepted from an overlap of 0.5 if it is the same disease, partial matches
flagged. FinnGen's own 31 published pairs score between 0.34 and 1.00 on this measure (median 0.99; eight
below 0.8), so the rule is no looser than what FinnGen published. Twelve of the 18 have a match, worth
1.29 million N<sub>eff</sub> between them (`map_draft/mvp_own_pairs.tsv`; sample sizes of MVP's published
analysis):

| Disease | MVP phecode | Overlap with FinnGen's definition | MVP European N<sub>eff</sub> | FinnGen N<sub>eff</sub> |
|---|---|---|---|---|
| Benign prostatic hyperplasia | 600 Hyperplasia of prostate | 1.00 | 353,799 | 129,783 |
| Chronic obstructive pulmonary disease | 496 Chronic airway obstruction | 0.84 | 310,710 | 91,172 |
| Malignant skin melanoma | 172.1 Melanomas of skin, dx or hx | 0.73 | 162,242 | 22,667 |
| Prostate cancer | 185 Cancer of prostate | 0.96 | 153,997 | 72,098 |
| Stroke | 433.2 Occlusion of cerebral arteries | 0.82 | 80,694 | 126,827 |
| Lower extremity peripheral arterial disease | 440 Atherosclerosis | 0.97 | 79,352 | 75,978 |
| Gastritis and duodenitis | 535 Gastritis and duodenitis | 0.85 | 79,027 | 39,314 |
| Colon and rectum cancer | 153 Colorectal cancer | 0.93 | 40,769 | 45,736 |
| Lip and oral cavity cancer | 145 Cancer of mouth | 0.73 | 17,968 | 6,428 |
| Multiple myeloma | 204.4 Multiple myeloma | 0.85 | 6,528 | 6,345 |
| Genital prolapse | 618 Genital prolapse | 0.97 | 6,333 | 78,398 |
| Subarachnoid hemorrhage | 430.1 Subarachnoid hemorrhage | 0.66 | 2,943 | 26,988 |

- **Partial matches (3).** Melanoma: the phecode counts a recorded history of melanoma as well as a
  diagnosis. Oral cancer. Subarachnoid haemorrhage: FinnGen's endpoint also counts unruptured aneurysm, and
  MVP has 737 cases.
- **Sex-specific (3).** Prostatic hyperplasia, prostate cancer and prolapse exist only in MVP's published
  analysis, which is why FinnGen, working from the earlier one, had no pair for them (section 3.1).

**No MVP phenotype (6).** Knee and hip osteoarthritis (the phecodes do not separate joints), low back pain (the only phecode is back pain at any level, overlap 0.47), dementia (MVP
withheld every phecode of the mental-disorders category), and uterine and ovarian cancer (not in MVP's
release).

Every indicator's cohorts, its sample size in each, the overlap of each pairing and the share of controls
FinnGen removed go into the supplementary table. The model is also refitted with FinnGen alone for every
indicator (the FinnGen columns of the same files) and without the FinnGen-only indicators that lose more
than 10% of their controls, so the effect of data source and control definition on the structure is shown,
not hidden.

### 3.7 Other sources considered

Besides All of Us (section 3.2), none matches FinnGen and MVP for European-ancestry disease GWAS without
UKB. Looked up on 8 December (section 8); I have not re-checked each entry myself.

| Source | European-ancestry N | Status |
|---|---|---|
| Global Biobank Meta-analysis Initiative | Varies | Leave-UKB-out files are public for 14 endpoints, but they pool ancestries, East Asian biobanks included. Only appendectomy has a European-only leave-UKB-out file |
| GERA (Kaiser) | 56,637 | Public; 22 broad conditions |
| PLCO Atlas | 100,448 | Public; cancers |
| Michigan Genomics Initiative | 51,583 | On request, with a data-use agreement |
| Disease consortia | Varies | Trait-by-trait harmonisation; several include UKB |

They remain options for diseases that FinnGen and MVP cover badly (dementia, the cancers), at the cost of a
second kind of data source.

## 4. Download plan and disk

**Constraints.** `/mnt/sdg` is the only disk I can write to: 1.1 TB free of 7.3 TB (84% used). `/mnt/sdb`
(3.4 TB, empty) and `/mnt/sdh` are not writable by this account.

**Principle.** Stream, cut to the columns and SNPs we use, and write only that. `scripts/fetch_slim.sh` does
this and refuses to start with less than 300 GB free. The pilot ran it on four files for HM3 SNPs (2.2 GB
in, 50 MB out each, about three minutes) and on one file for all common SNPs (11.0 million variants, 0.42 GB
kept, 4.4 minutes, 14 MB of memory).

| Item | Files | Transferred | Kept | Status and note |
|---|---|---|---|---|
| Reference tables | 20 | 20 MB | 20 MB | Done, in `refs/`; the phecodeX maps were added on 8 December |
| FinnGen–MVP files, paired candidates | 31 | 64 GB | 18 GB | Done. Streamed, about 2 GB each. Kept: variants with FinnGen minor-allele frequency ≥ 0.5%, 27 columns (FinnGen, the MVP groups, UKB for replication, FinnGen's leave-UKB-out meta-analysis), about 0.6 GB each |
| FinnGen + UKB files, candidates without an MVP pair | 15 | 27 GB | 5 GB | Done. FinnGen columns for discovery, UKB columns for replication |
| FinnGen's own files, where no UKB pair exists | 3 | 2 GB | 1 GB | Done. Low back pain, dementia, gastritis |
| All of Us, European group | 47 phenotypes | about 12 GB | about 12 GB | On request through the Workbench (section 3.2); the size is my estimate |
| MVP from dbGaP, published (GIA) analysis | 44 | 26 GB | 26 GB, and 7 GB aligned | Done. Only each file's byte range inside dbGaP's 35 to 780 GB archives is fetched (`scripts/fetch_mvp.py`). The 43 phenotypes in use (31 paired by FinnGen, breast cancer in its female-only form; 12 paired by us) and FinnGen's both-sex breast-cancer pair. All 43 are aligned to FinnGen's variants (`data/mvp_aligned/`). These are the MVP data of the main analysis (decision 8) |
| MVP from dbGaP, earlier (HARE) analysis | 10 | 6 GB | 6 GB | Done. The nine of our own pairings that exist in it, and gout, which validated the script |
| Set aside on 9 December | 53 | | 16 GB | FinnGen and MVP files of the nine dropped candidates and the seven extended-model diseases, moved to `data/dropped_20261209/`. Nothing reads them |
| Finnish LD scores | 22 | 150 GB | 0.1 GB | Optional sensitivity analysis (section 3.4, point 5); reduced to one number per SNP while streaming |
| **Total** | | **About 125 GB transferred for the files in use; All of Us and the optional LD scores to come** | **62 GB in use; 16 GB set aside** | |

Working space on top: GenomicSEM inputs 25 GB, SNP tables 10 GB, GWAS output 6 GB, score weights and
evaluation up to 70 GB (the old run used 61 GB). Peak about 150 GB, leaving about 1 TB free.

**Done on 8 December.** All 58 files of the list as it then stood (49 are in use now) were streamed three at a time, in about an hour and a half of transfer
over two runs. The first run stopped at 47: eleven FinnGen–MVP files have no MVP Hispanic columns, and six of
those no African ones. The script now writes absent columns as missing, and the eleven were fetched again.
Every file passes a gzip test and has the expected columns and 11.02 to 11.05 million variants
(`data/logs/verify.tsv`). Not checked: the bucket's md5, which would need the raw file on disk. Sentinel SNPs
were checked on the type 2 diabetes file only (the TCF7L2 locus); the others are checked in phase 3.

**Space.** Done on 8 December: 82 GB of reformatted Neale sex-specific downloads removed from
`GSEM/output/male` and `female`, leaving 1.2 TB free. Keep `GSEM/output/bothsex/munge` (139 GB): it holds the Pan-UKB ICD-10 GWAS already prepared for
GenomicSEM (the raw files in `GSEM/sumstats` are gone), and the UKB replication reuses it.

## 5. Pipeline

### 5.1 Layout and code reuse

- **This folder** holds the config, map, manifests, slimmed summary statistics, outputs, logs and write-up.
  The plan, the write-ups (`methods.md`, `results.md`), the scripts and the phenotype tables are tracked in
  the GSEM repository under `nonukb/` on branch `fin-first`, and this folder links to them. Data, reference
  downloads and pilot outputs are not tracked.
- **Code** stays in the GSEM repository: branch `fin-first` from `postgwas-build`, checked out as a git
  worktree in `code/` here (created 8 December from commit a606fd7; the main checkout had another session's
  uncommitted changes and running jobs, which the worktree does not include and did not disturb). The pipeline is launched from that worktree with `--config` pointing at this
  folder's config, whose paths are absolute. Reference panels and tools are read from `GSEM/reference` and
  `GSEM/tools` in place.
- **One generalisation.** `--sex` currently accepts four fixed keys. It becomes a dataset key defined in
  the config: `discovery` (section 3.6), `fg` (FinnGen alone) and `ukb`.

| Stage | Reused as is | Changed or new |
|---|---|---|
| Map | `GWAS/R/codemap_lib.R`, the review-page workflow, `scripts/build_draft_crosswalk.py` | Participant-level overlap check in UKB |
| Fetch | `scripts/fetch_slim.sh`, `scripts/fetch_all.sh` with `data/manifest.tsv`; `scripts/fetch_mvp.py` (all run on 8 December) | `scripts/mvp_align.R` aligns MVP files to FinnGen's variants; the same step for the All of Us export |
| Meta-analysis | The inverse-variance code of `scripts/pilot_published_meta.R` | New small stage: one GWAS per indicator from its cohorts' columns (section 3.3), with Cochran's Q and per-SNP N<sub>eff</sub> from the cohorts present |
| Munge | `R/01_munge.R`: liftover to GRCh37, per-SNP N<sub>eff</sub>, build and polarity checks, N<sub>eff</sub> floor | Reads the meta-analysed GWAS, never a column that contains UKB |
| LDSC | `R/02_ldsc.R`: full, odd and even matrices; h² table | Pre-smoothing and the adaptive threshold removed; prevalence from the manifest |
| EFA | `R/03_efa.R` | `paLDSC` for the number of factors |
| CFA | `R/04_cfa.R`, model builders in `R/utils.R` | All candidate models on the same indicators; ML alongside DWLS; identification check |
| Replication | `subset_covstruc()`, `usermodel` | New small stage; `localSRMD` for invariance |
| SNP table | `R/07_sumstats.R` | None |
| Factor GWAS | `R/07b_gwas_smoke.R`, `run_userGWAS_chunked()` | Fast estimator with validation (section 5.4) |
| Post-GWAS | `R/12`–`R/30` | Allele and frequency annotation from the discovery data; fine-mapping reference (section 5.5) |
| Scores and evaluation | `R/29_prs.R`, `R/31_prs_eval*.R`, `R/32_figures*.R` | New target sample and outcomes (section 6) |

### 5.2 Phases, checks and time on 10 CPUs

Long jobs are started detached and pinned to 10 cores with BLAS threads set to 1, as before.

| Phase | Work | Check before moving on | Wall-clock |
|---|---|---|---|
| 0 | Worktree (done), config, record software versions | Tests pass on the branch (baseline: 3 failing expectations in two tests) | 0.5 day |
| 1 | Sign off the review and freeze the map (sections 2.4 and 2.5) | Signed off and hashed | 1–2 days, mostly review |
| 2 | Stream the candidates' FinnGen files; fetch MVP's and align them (done 8–9 December: 49 candidates, 43 with MVP). All of Us: 47 files received and checked on 15 December; to be aligned (section 3.2) | Integrity, row count, header, sentinel SNPs | Done for FinnGen and MVP; All of Us checked, not yet aligned |
| 3 | Per indicator and cohort: h² and intercept; the rg between cohorts for the same disease; share of controls FinnGen removed | Entry floor and power rule of section 5.3; checks of section 3.3 | 1 day |
| 4 | Meta-analyse each indicator's cohorts after the agreement rule (sections 3.3 and 3.6) | The code reproduces FinnGen's published column; no indicator contains another; pairs with rg > 0.9 resolved by the rule of section 5.3 | 2 hours |
| 5 | Multivariable LDSC: full, odd, even, for `discovery` and `fg` (`ukb` only after the freeze); the entry rule of section 5.3. Starts only when the discovery data are complete (section 3.2, timing) | No smoothing above 0.025 | 0.5 day |
| 6 | EFA on odd chromosomes, CFA on even, model choice and freeze; then the consistency refits and the UK Biobank replication | Section 5.3 | 0.5 day |
| 7 | `userGWAS` on 22,000 SNPs; validate the closed-form estimator on the new model | Section 5.4 | 0.5 day |
| 8 | Factor GWAS, all SNPs | Failed fits under 0.1%; Q<sub>SNP</sub> calibrated | About an hour with the closed form; otherwise section 5.4 |
| 9 | QC filters, factor LDSC, loci, annotation, partitioned heritability, MAGMA, TWAS | Positive-control loci | 2–3 days |
| 10 | Score weights: clumping and thresholding, PRS-CS, LDpred2-auto, SBayesRC | — | 2–3 days |
| 11 | Evaluation in UKB (section 6) | — | 2 days |
| 12 | Figures, methods, results | — | 1–2 days |

**Hold (your word, 9 December).** Phases 3 to 12 wait until you say to begin. The All of Us files arriving
(15 December) does not lift the hold.

About three weeks elapsed, most of it review, post-GWAS and evaluation, not counting any wait for All of Us. More CPUs shorten phases 3, 9 and
10, which scale with cores.

### 5.3 Structure: rules fixed in advance

As implemented in `R/03_efa.R`, `R/04_cfa.R` and `R/utils.R` on 15 December (tests in
`tests/testthat/test-model-choice.R`). Nothing is carried over from the 2026 model.

- **Indicators.** The signed-off candidates of section 2.4 (49 in the draft) whose meta-analysed GWAS has
  N<sub>eff</sub> ≥ 5,000, summed over its cohorts, and that pass the power rule; one per disease.
- **Power rule** (open: you asked on 15 December whether to replace it with h² Z ≥ 4 and a
  positive-definite check). As written: the lowest rung of Z ≥ 4, 5, 6, 7, 8, 10 at which, on the
  odd-chromosome matrix, the retained indicators give a positive-definite matrix without smoothing above
  0.025, every candidate model converges with no residual on its bound, and no more than 43 remain.
- **Near-duplicates** (decided 15 December). Where two retained diseases correlate above 0.9 (full-genome
  matrix), keep the one with the stronger age trend in the GBD list (larger Mann–Kendall τ); if the τ are
  equal, the larger N<sub>eff</sub>. Pairs are resolved from the highest rg down.
- **Number of factors.** Parallel analysis on the standardized odd-chromosome matrix, the rule of
  GenomicSEM's `paLDSC` (`n_factors_pa`: 500 null matrices keeping the heritabilities, covariances zero,
  noise from V; count of leading eigenvalues above the null 95th percentile). `paLDSC` itself only plots.
- **EFA.** On the odd-chromosome matrix, promax rotation. A trait joins the general set at a one-factor
  loading ≥ 0.30, and a domain at a loading ≥ 0.40 that is at least 1.3 times its next largest; a domain
  needs at least three traits.
- **Candidate models, all on the same indicators** (the general set). One common factor; correlated
  factors; hierarchical (needs three domains); bifactor. In the correlated and hierarchical models a trait
  without a domain loads on the domain of its largest EFA loading; in the bifactor it loads on the general
  factor only. That placing is my proposal, not yet confirmed.
- **CFA.** On the even-chromosome matrix by DWLS (ML as a sensitivity analysis, not yet coded). A model is
  admissible if it converges, no residual sits on its bound and no standardized loading exceeds 1. Among
  admissible models take the simplest whose fit is acceptable (CFI ≥ 0.90, SRMR ≤ 0.10), moving to a more
  complex one only for a significant χ² difference (P < 0.05) and a CFI gain of at least 0.01
  (`select_model()`). Open: the model χ² is inflated by the estimated sampling covariance matrix
  (simulated 1.8- to 3-fold at the expected sizes), so the χ² clause is nearly always met (asked 15 December).
- **Freeze.** The chosen model, whatever its type, is refitted on the full-genome matrix and its
  specification saved (`model_spec.rds`, `model_locked_full.rds`) before the factor GWAS.
- **Consistency checks, not replications.** The frozen model refitted to the `fg` matrix, to MVP alone for
  the paired indicators and to All of Us alone for indicators whose All of Us GWAS reach h² Z ≥ 4. They
  share participants with discovery.
- **Replication, in UK Biobank only, after the freeze.** The frozen model refitted to Pan-UKB GWAS (section
  2.2): fit, the correlation of loadings with discovery, `localSRMD`. Every frozen factor is reported,
  whatever this shows.
- **No discriminant check** (dropped 15 December).

### 5.4 Factor GWAS on 10 CPUs

`userGWAS` costs about 5.6 core-seconds per SNP: on 10 cores about 8 days for 1.2 million HM3 SNPs and 7
weeks for 8 million.

It does not need to. With the measurement model fixed, as `userGWAS` does by default, the only free
parameters per SNP are its effects on the factors. The DWLS estimate is then a weighted regression of the
SNP's k trait effects on the loading matrix; the standard error is a sandwich built from the LDSC intercept
matrix; and Q<sub>SNP</sub>, as GenomicSEM 0.0.5 computes it, is the residual of each factor's indicators
against their sampling covariance. The closed form (`scripts/check_fast_factor_gwas.R`) agreed with `userGWAS` in a
software test (Z statistics correlated above 0.9999) at about 0.0004 core-seconds per SNP: about an hour on
one core for 8 million SNPs. It is validated afresh on the frozen model before use (below); no number from
that test enters this analysis.

So the factor GWAS no longer sets the schedule. For the new model:

1. Run `userGWAS` on 20,000 random SNPs and the 2,000 strongest (about 3.5 hours on 10 cores).
2. Use the closed form for all SNPs if, for every factor, estimates agree with slope 1.00 ± 0.02, Z
   statistics correlate above 0.999 and Q<sub>SNP</sub> p-values agree on which SNPs pass 5 × 10<sup>−8</sup>.
3. Otherwise fall back to `userGWAS` on HM3 SNPs first (enough for LDSC and scores), then the rest.

What the closed form does not give is the per-SNP smoothing check, which only matters when the SNP-augmented
covariance matrix is not positive definite. Those SNPs are identified by an eigenvalue test and sent to
`userGWAS`.

### 5.5 What changes downstream because discovery is not UKB

- **Build.** FinnGen is GRCh38. It is lifted to GRCh37 at the munge stage (existing function), so every
  downstream reference stays as it is.
- **Alleles and frequencies.** Taken from the discovery data, not from Pan-UKB.
- **Clumping and Q<sub>SNP</sub> partners.** 1000 Genomes Europeans, as now.
- **Fine-mapping.** The UKB in-sample LD we used is not valid for a FinnGen and MVP GWAS. SuSiE is run only
  for a FinnGen-only factor GWAS, with FinnGen's public LD queried remotely; for the meta-analysed GWAS loci are
  described by clumping. I would leave this until the factors exist.
- **Score LD panels.** The UKB-based panels for PRS-CS, LDpred2 and SBayesRC remain valid: they carry LD,
  not phenotypes.
- **Comparator scores.** mvAge, lifespan, healthspan and mvARD were trained on UKB, so they cannot be
  compared with ours in UKB Europeans. That comparison stays in the South Asian and Black samples.

### 5.6 UK Biobank: only after the freeze (your rule of 15 December)

This is a new model. No result, threshold, factor or file of the 2026 UK Biobank analysis is an input, and
UK Biobank enters only to replicate and evaluate the frozen model.

- No UK Biobank individual-level data are touched before the model and the score weights are frozen.
- UK Biobank summary statistics are used only to replicate the frozen model, never to choose indicators,
  thresholds, the number of factors or which factors to report.
- The code enforces it: the settings file (`config/pipeline.yaml`) has no UK Biobank discovery input;
  `assert_no_ukb_discovery()` stops the pipeline for the UK Biobank GWAS sets, for the 2026 analysis's
  folder and for UK Biobank columns in the discovery settings; the munge refuses any input file holding a
  UK Biobank column (`tests/testthat/test-no-ukb-discovery.R`).
- The ICD-10 overlap that matches phenotypes across cohorts weights each code by its frequency in UK Biobank
  hospital records (aggregate counts from the GWAS project). Without the weights the picks go wrong (MVP
  stroke would become intracerebral haemorrhage, low back pain sciatica; myeloma and gastritis would lose
  MVP). You accepted this use on 15 December.
- Reference panels built from UK Biobank genotypes (PRS-CS's and LDpred2's LD matrices) are used for the
  score weights after the freeze; they carry LD, not phenotypes.

## 6. Evaluation in UKB

**Samples.** The 333,000 European-ancestry participants with imputed genotypes on disk, reduced to an
unrelated set, split once into 20% for any tuning and 80% for testing. The South Asian (8,764) and Black
(7,033) samples as before.

**Structure, from GWAS.** Section 5.3.

**Scores against outcomes**, all from fields already in our extract:

| Outcome | Model | Purpose |
|---|---|---|
| Each indicator disease, defined by FinnGen's published UKB rules | Logistic and Cox | Does a factor score predict its own diseases, and how does it compare with the single-disease score built from the same discovery data? |
| ARD diseases that were not indicators | Logistic | Does the general factor predict age-related disease it was never fitted to? This is the strongest test of a general liability |
| Number of GBD ARD causes (the phenotype built for the GWAS project) | Negative binomial | Primary outcome, as before |
| New causes after the baseline visit | Negative binomial, Cox | Prediction, not description |
| All-cause mortality | Cox | |
| Injuries (chapter S); non-age-related diseases | Same | Negative controls |

Primary analysis (LDpred2-auto confirmed 15 December): factor score from LDpred2-auto, which needs no tuning, against the count of GBD
causes in the European test set, adjusted for age, age², sex, genotyping array and 10 principal components.
Sensitivity analyses keep the adjustment for hospital contact introduced in November.

## 7. Risks and open questions

- **The general factor may shrink.** Administrative codes carried the highest loadings in UKB. If a factor
  built from diseases is weaker, that is a finding, and the design is what lets us say so.
- **FinnGen's controls.** Without the correction, a domain factor built from FinnGen-only indicators that
  share an exclusion set (osteoarthritis with gout; the cancers) is reported with that caveat.
- **MVP coverage.** No dementia, few women. Forty-three of the 49 candidates have MVP (31 paired by FinnGen,
  12 by us); six do not, so sample size and control definition differ between indicators.
- **Two MVP analyses.** The main analysis uses MVP's published run throughout. FinnGen's ready-made column,
  kept for the sensitivity analysis, is built on the earlier run, so that comparison differs in MVP version as
  well as in ancestry mix.
- **Sex-specific diseases.** Six indicators are limited to one sex (section 2.4). Their correlations with the
  other indicators are estimated across sexes, and neither sex has enough of them for a factor of its own.
- **All of Us.** The files are complete and correctly oriented (section 3.2), but I could not read its
  documentation at source, so its GWAS model and covariates are not confirmed. Its phenotypes come from the
  health records of a volunteer cohort, and 14 of the 47 matches are partial.
- **Structure that follows the data source.** The cohorts differ in how a case and a control are defined,
  in sex mix (MVP is about 90% men) and in LD (Finnish against United States European), and each disease
  draws on them in different proportions. Diseases that lean on the same cohort share its peculiarities,
  which a factor model can mistake for shared genetics. The checks are the model refitted in each cohort
  alone, the comparison of factor membership with cohort mix, and replication in UK Biobank. You accepted
  this as a limitation on 15 December.
- **No discriminant check** (dropped 15 December). Without non-age-related diseases in the model, nothing in
  the genetic model tests whether the general factor is about ageing rather than health-care contact or
  general disease liability. That rests on the candidates' external definition and on the evaluation's
  negative controls (injuries).
- **People in both MVP and All of Us.** Both recruit in the United States, and I believe the Veterans
  Affairs system also enrols for All of Us (from memory, not checked). The meta-analysis treats cohorts as
  independent, so shared participants would make standard errors slightly too small. LD-score regression
  absorbs most of that in its intercept, and I cannot measure the overlap from summary statistics.
- **Our own pairings.** The All of Us matches and 12 of the MVP ones are ours, not FinnGen's. The rule is
  FinnGen's, the overlaps are reported, and each pairing is tested by the genetic correlation between
  cohorts.
- **No lipid disorders, obesity or hypertension.** None is a named cause, so none is an indicator. A
  metabolic domain, if the data hold one, rests on type 2 diabetes, gout and chronic kidney disease, and the
  model describes diseases, not the risk states that precede them.
- **Compute.** If the closed-form estimator fails its check on the frozen model, the all-SNP GWAS takes
  weeks at 10 CPUs.
- **UKB phecode controls.** Pan-UKB phecodes remove up to about 6% of controls (4% for atrial fibrillation);
  its ICD-10 phenotypes remove none. Where both exist the ICD-10 version is preferred for replication.

## 8. What I verified today, and where

| Claim | Source |
|---|---|
| Release 12 against 13 for the primary set | The two manifests; FinnGen's DF13-versus-DF12 changelog and DF13 control file (finngen.fi) |
| FinnGen file layout, column names, sizes | Bucket listings and file headers of `finngen-public-data-r12` and `-r13` |
| What FinnGen's leave-UKB-out columns contain | Header and first 300,000 rows of the type 2 diabetes file, reproduced from the per-cohort columns; ancestry shares from `refs/FinnGen_R12_MVP_UKBB_mapping.tsv` |
| Ready-made column against European-only pooling | `scripts/pilot_published_meta.R`; outputs in `pilot/ldsc_published/` |
| Other biobanks (section 3.7) | Delegated look-up on 8 Dec: the GBMI download manifest, GERA, PLCO and Michigan pages. Not re-checked by me |
| All of Us dissemination policy | The policy PDF (version of 12 May 2020), read in full |
| All of Us All by All tables: contents, access, download rules | Not read at source: `support.researchallofus.org` refuses automated readers. A university library's summary of the November 2024 release and search-engine summaries of the support articles (section 3.2) |
| phecodeX maps | `github.com/PheWAS/PhecodeX`, downloaded 8 Dec into `refs/phecodeX/`, with the copy of the map that the PheTK package ships |
| All of Us phenotype matches | `scripts/build_aou_request.py`; every match read against the phecodeX labels and code lists |
| MVP phecodes for the unpaired diseases | Same script; counts from `refs/mvp_gwphewas_GIA_counts_20240719.tsv` |
| MVP's two analyses, and which one FinnGen used | dbGaP README (`refs/mvp_gwphewas_README_20240719.txt`); sample sizes in the HARE and GIA gout files against `refs/FinnGen_R12_MVP_UKBB_mapping.tsv` |
| Our MVP processing reproduces FinnGen's | `scripts/mvp_align.R --validate` on gout with the HARE file |
| The two MVP analyses agree | `scripts/mvp_compare_releases.R` on COPD |
| Sex-specific diseases | FinnGen's sex flag for each endpoint; the share of women among UKB carriers of each unit's codes; MVP's counts table; FinnGen's manifest for other single-sex endpoints |
| MVP files inside dbGaP's archives | Tables of contents in `refs/mvp_toc_GIA/` and `refs/mvp_toc_HARE/`; each file's tar header read before download; size and gzip test after (`data/mvp/fetch_mvp.log`) |
| Sample-size floor | LDSC wiki FAQ, re-read 15 Dec: "As a rule of thumb, LD Score regression tends to yield very noisy results when applied to datasets with fewer than ~5k samples" |
| Our meta-analysis reproduces FinnGen's (type 2 diabetes, 300,000 variants; median difference in effect 2 × 10<sup>−6</sup>) | Run interactively on 8 Dec; script and output not saved. To repeat with committed code when the meta-analysis stage is written |
| Our MVP processing reproduces FinnGen's MVP columns (gout, 8,514,512 variants; effect r 0.999999, slope 1.00000) | `scripts/mvp_align.R --validate` on the HARE file; log not saved. To repeat with a saved log |
| A pair we made points the same way in both cohorts (BPH, COPD: same sign at 98.3% and 93.5% of FinnGen-significant variants) | Run interactively on 9 Dec; script not saved |
| MVP's published standard errors | None published: the dbGaP files hold odds ratio, 95% CI and P value to four significant digits (header of `Phe_053.EUR.GIA`; README) |
| Model discovery and choice code, UK Biobank guard (15 Dec) | `tests/testthat/test-model-choice.R` and `test-no-ukb-discovery.R`, 81 checks pass; full suite 210 tests, 696 checks, 3 failures in two tests, the same as before the change |
| χ² inflation from an estimated sampling covariance | GenomicSEM 0.0.5 source (`usermodel` χ² = residuals × V⁻¹ × residuals; `ldsc` blocks = (k+1)(k+2)/2+1 above 18 traits); simulation 15 Dec: 3.0-fold (LDSC on 49, model on 43), 1.8-fold (model on 35), 6- to 8-fold (LDSC on the model's traits only) |
| The 17 causes of the list without an ICD-10 list | `GWAS/codelist/unmappable_causes_bothsex.csv`; list criteria (q < 0.05, trend in ≥ 95% of countries) from `causes_bothsex.csv` |
| The downloaded FinnGen files | `data/logs/verify.tsv`: gzip test, row count and column count of each of the 58 fetched on 8 December, of which 49 are in use |
| FinnGen pairing rules and tables | `refs/README_mvp_ukbb.txt`, `refs/FinnGen_R12_MVP_UKBB_mapping.tsv`, `refs/finngen_R12_meta_analysis_mapping_with_definitions.tsv` |
| FinnGen endpoint and control definitions | DF12 and DF13 files from finngen.fi/en/researchers/clinical-endpoints, in `refs/` |
| Release 13: same participants, +5.7% cases | `refs/finngen_R13_manifest.tsv` against `refs/finngen_R12_manifest.tsv`, 589 endpoints with ≥ 5,000 cases |
| MVP access, counts, case definition, withheld phecodes | dbGaP `phs002453/analyses` listing, README and data dictionary (`refs/mvp_gwphewas_GIA_counts_20240719.tsv`); NCBI Insights notice of 22 Jul 2024 |
| Old-run figures in section 1 | `GSEM/output/bothsex/ldsc`, `efa`, `cfa`; `GSEM/docs`; GWAS log of 31 Jul 2026 |
| GenomicSEM guidance | `GSEM/reference/nihms-1522525.pdf`; wiki pages 2, 2.1, 3, 5, 8 |
| `paLDSC` and `localSRMD` available | Installed GenomicSEM 0.0.5 |
| Disk | `df` on 8 Dec 2026 |

Not verified, to check in phase 0: the REGENIE version and covariates of FinnGen release 12; and whether
the Phecode Map 1.2 copy I took from the PheWAS R package matches the one on `phewascatalog.org`, which
refused automated download. For All of Us: everything listed at the end of section 3.2, and whether its
phecodeX phenotypes were built from the same map files as the public repository.

**Files in this folder**

| Path | Content |
|---|---|
| `PLAN.md` | This plan |
| `methods.md`, `results.md` | The analysis as it now stands, in the form of a paper's Methods and Results |
| `map_draft/gbd_unit_crosswalk_draft.tsv` | One row per GBD unit: FinnGen endpoint, MVP phecode, UKB phenotype, sample sizes |
| `map_draft/crosswalk_draft_summary.txt` | Counts quoted in section 2 |
| `map_draft/indicator_review_draft.tsv` | The review of section 2.4: verdict and reason for each of the 103 units |
| `scripts/build_indicator_review.py` | Holds the verdicts and builds that table |
| `code/` | Git worktree of the GSEM repository on branch `fin-first` |
| `scripts/build_draft_crosswalk.py` | Builds the crosswalk table |
| `scripts/fetch_slim.sh`, `scripts/fetch_all.sh` | Stream and slim one FinnGen file; loop over `data/manifest.tsv` |
| `data/manifest.tsv`, `data/slim/`, `data/logs/verify.tsv` | The FinnGen downloads: list of the 49 candidates, slimmed files (23 GB), checks |
| `data/dropped_20261209/` | FinnGen and MVP files of the 16 diseases dropped on 9 December (16 GB), set aside |
| `scripts/build_aou_request.py` | Our own pairings: matches the candidates to All of Us phecodeX codes (files in `aou/`) and the unpaired ones to MVP phecodes |
| `map_draft/mvp_own_pairs.tsv`, `map_draft/candidate_cohorts.tsv` | Our MVP pairings with overlap and reason; every candidate's cohorts and sample sizes |
| `scripts/fetch_mvp.py`, `data/mvp/` | Fetches single MVP files out of dbGaP's archives; the files |
| `scripts/mvp_align.R`, `data/mvp_aligned/` | Puts an MVP file on FinnGen's variants as FinnGen did; validation mode; the aligned files |
| `aou/allofus_request.md`, `aou/allofus_request_list.tsv`, `aou/allofus_request_codes.txt` | The All of Us phenotype list (47 codes): as a document to send, as a table and as codes alone |
| `aou/allofus_phecodeX_map.tsv`, `aou/phecodeX_match_ranked.tsv` | Every match with its overlap, what differs and the MVP options; the ranked alternatives |
| `scripts/pilot_published_meta.R` | The comparison of section 3.3 |
| `scripts/pilot_cross_cohort_rg.R` | The pilot of section 3.4 |
| `scripts/sim_control_exclusion.R`, `scripts/pilot_control_correction.R`, `scripts/pilot_pooling.R` | Simulation and real-data pilots of section 3.5 |
| `scripts/check_fast_factor_gwas.R` | The check of section 5.4 |
| `refs/` | Public definition and mapping tables used above; phecodeX maps in `refs/phecodeX/` |
| `pilot/` | Pilot extracts (HM3 SNPs), LDSC outputs and logs |
