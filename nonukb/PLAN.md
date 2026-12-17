# Rerunning the age-related-disease Genomic SEM outside UK Biobank, with UK Biobank held out

Plan, 8 December 2026, last revised 16 December after your last answers, when you said to start (decisions 8, 9 and 22 to 30). The methods as they now stand are in
`methods.md` and the results in `results.md`; this plan keeps the reasoning, the options considered and the
decisions. Status: started on 16 December at your word, on 30 cores, with every rule below fixed and coded first. It was
stopped before the factor analysis for your review of the matches, and restarted after it (section 5.2). Before the start nothing had been run except the look-ups in section 8, the draft code map and review in `map_draft/`, the All of Us
phenotype list in `aou/`, pilots on four diseases (sections 3.3, 3.4, 3.5 and 5.4) and the downloads of
section 4.

Your five requests map to sections as follows: (a) the design and the guidance behind it, section 1; (b) non-UKB summary
statistics and whether they can be pooled, section 3; (c) the map, section 2; (d) downloads and disk,
section 4; (e) the pipeline end to end, sections 5 and 6.

Abbreviations: UKB, UK Biobank; ARD, age-related disease; GBD, Global Burden of Disease; MVP, Million
Veteran Program; LDSC, LD-score regression; rg, genetic correlation; N<sub>eff</sub>, effective sample size
4·cases·controls/(cases + controls); PRS, polygenic score; HM3, HapMap3 SNP set.

## 0. Summary

**Aim.** Estimate the factor structure of age-related disease and run the factor GWAS in data with no UKB
participants. Then test both in UKB, where we hold individual-level data for 333,000 European-ancestry
participants plus the South Asian and Black samples.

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
5. **There are 41 diseases, chosen by one rule and not by hand** (decided 16 December: GBD's main disease level; no
   infection, no symptom or sign, no disease defined by an exposure; section 2.3). Every other non-communicable disease whose incidence rises with age, in at least 95% of
   countries, is in if a FinnGen phenotype matches it and the cohorts together reach N<sub>eff</sub> 5,000. The h² Z
   measured on the data then decides (section 5.3).
6. **All of Us is in hand for all 40 diseases that use it** (16 December). Nothing more needs downloading.
7. **The factor GWAS takes about an hour on one core, not weeks.** A closed-form estimator agreed with
   `userGWAS` in a software test at a tiny fraction of the cost, and is validated afresh on the frozen model
   before use (section 5.4). Ten CPUs are enough for the whole plan.

**Design.**

| Step | Data | Purpose |
|---|---|---|
| 1. Map | GBD ARD cause → ICD-10 → FinnGen endpoint → MVP phecode (FinnGen's published pairs), All of Us phecodeX (our pairs, same rule) and UKB phenotype | One indicator per disease, frozen before any genetic correlation is examined |
| 2. Discover | Our own inverse-variance meta-analysis of European-ancestry cohorts for each disease: FinnGen release 12; MVP European ancestry for 37 of the 41 diseases (25 paired by FinnGen, 12 by us); All of Us European ancestry for 39. Thirty-six have all three cohorts, four have two and one has FinnGen alone. The agreement rule (section 3.3) then left All of Us out of hernia and stomach cancer. Exploratory factor analysis on odd chromosomes, confirmatory on even | Structure |
| 3. Replicate | The frozen model refitted in UKB (our own GWAS), after the freeze; refits in FinnGen alone and in MVP alone are consistency checks, not replications | Structure holds in a cohort that played no part in discovery |
| 4. Factor GWAS | The discovery data | SNP effects on each factor |
| 5. Evaluate | UKB individual-level data: scores against each disease, ARD count, new-onset disease, mortality, negative controls | Held-out prediction |

FinnGen's 41 files, MVP's 37 and All of Us's 39 are on disk and aligned to FinnGen's variants (section 4).

**What it buys.** Large discovery samples before All of Us is counted: N<sub>eff</sub> of 654,000 for ischaemic
heart disease, 672,000 for type 2 diabetes and 449,000 for atrial fibrillation. The evaluation sample rises from 15,800 (South Asian and Black) to 333,000 plus those 15,800.

**Decisions: where they stand.**

| # | Decision | Status |
|---|---|---|
| 1 | Indicator unit | Decided: one indicator per disease |
| 2 | FinnGen control exclusions | Decided: no correction (section 3.5) |
| 3 | FinnGen release | Decided: 12, the release of FinnGen's harmonised FinnGen–MVP files (section 3.1) |
| 4 | Meta-analysis | Decided: our own, inverse-variance weighted, European-ancestry cohorts only. FinnGen's ready-made column is the sensitivity analysis (section 3.3) |
| 5 | All of Us | Decided: a third cohort, for 40 diseases. All files are in hand, aligned and checked (16 December); none is still to download (section 3.2) |
| 6 | What happens if All of Us is late | Closed: we waited for it (9 December), it arrived (15 and 16 December), and you said to start on 16 December |
| 7 | MVP for the diseases FinnGen did not pair | Decided: added. Twelve of the 18 can be paired by the rule used for All of Us, worth 1.29 million N<sub>eff</sub>; six have no MVP phenotype (section 3.6). Files downloaded and aligned |
| 8 | Which MVP analysis | Decided: the published, genetic-ancestry analysis for all 38 MVP phenotypes, through our own script. FinnGen's MVP columns are not used in the main analysis (section 3.1). Breast cancer takes MVP's women-only analysis in place of FinnGen's both-sex pair: you asked for both sexes unless there was good reason, and there is (`mapping.md` section 4) |
| 9 | Which diseases enter | Decided (16 December): option B, GBD's main disease level, non-communicable causes, with your exclusions wherever GBD files them (a fourth came later: decision 35): no infectious disease; no symptom or sign, diseases only; no disease defined by an exposure, such as silicosis, coal workers' lung, pressure ulcer or contact dermatitis (the last two after the first models, decisions 32 and 33). One rule and no hand-picking: 48 candidates, 41 above the sample-size floor (sections 2.3 and 2.4) |
| 10 | Diseases inside the map's remainders (hypertension, heart failure and others) | Closed by the rule of row 9: none enter and there is no extended model. The rule is yours; applying it to the seven extended-model diseases is my reading of it (section 2.4) |
| 11 | Code | Done: branch `fin-first`, worktree in `code/`, sharing the existing R library. Baseline test run there: 613 expectations pass, 3 fail in two tests, one of them a known failure |
| 12 | Disk and downloads | Done: 82 GB of reformatted, downloaded Neale sex-specific summary statistics deleted from `GSEM/output/male` and `female`; their LDSC, EFA and CFA outputs and prepared SNP tables are kept (4.9 GB). Your REGENIE sex-specific ARD GWAS in `GWAS/` was never involved. Current files: section 4 |
| 13 | Sex-specific diseases | Decided (9 December): kept as ordinary indicators. Two for men and four for women are too few for sex-specific factors; the model is refitted without the six as a sensitivity analysis (section 2.4) |
| 14 | UK Biobank | Decided (15 December): a new model. UK Biobank enters only to replicate and evaluate the frozen model; no result, threshold, factor or file of the 2026 UK Biobank analysis is an input. Enforced in code: settings file, `assert_no_ukb_discovery()`, munge header check, tests (section 5.6) |
| 15 | Who picks the factors | Decided (15 December): the EFA and CFA on FinnGen, MVP and All of Us; the chosen model is frozen and every frozen factor is reported, whatever UK Biobank shows. The 2026 model's domains are gone from the code; the model is chosen by the rule of section 5.3 |
| 16 | Agreement between cohorts | Decided (15 December; the rule is my choice, at your request): a cohort's GWAS of a disease is pooled unless its rg with FinnGen's is confidently below 0.8 (upper 95% limit < 0.8); one rule for MVP and All of Us (section 3.3) |
| 17 | Near-duplicate diseases | Decided (15 December): above rg 0.9 keep the one with the stronger age trend in the GBD list (larger Mann–Kendall τ), then the larger N<sub>eff</sub> (section 5.3) |
| 18 | Discriminant check with three non-age-related diseases | Decided (15 December): dropped (section 7) |
| 19 | Scores | Decided (15 December): LDpred2-auto is the primary score; the FinnGen score check is off, since FinnGen is discovery data |
| 20 | Sample size | Decided (15 December): one N<sub>eff</sub> per disease, the sum over its cohorts; not per variant |
| 21 | Cohort mix | Decided (15 December): that cohorts' shares differ between diseases is a limitation, stated in the methods |
| 23 | Peripheral arterial disease | Decided (16 December): FinnGen release 13 `I9_PAD` with MVP 443.9, in place of general atherosclerosis (section 2.3) |
| 24 | The matches | Decided (16 December): MVP's pulmonary arterial hypertension rejected, so the disease falls below the floor; All of Us left out of intestinal obstruction; melanoma on MVP 172.11; upper digestive disease on FinnGen alone. You then reviewed all 44 matches one by one on the review page, before any factor model: All of Us is left out of contact dermatitis, pruritus is dropped as a symptom, and the other 42 stand (section 2.2) |
| 22 | The last four, and the start | Decided (16 December): the two matches of row 24; the four steps if fit falls short, with the noise correction as the second (section 5.3); diseases that share too little with the rest leave by the frailty paper's rule, and there is no model if fewer than six are left; start, on 30 cores |
| 26 | Mapping rules | Decided (16 December): a match needs 0.5 overlap, and 75% of the FinnGen phenotype must lie inside the GBD cause; both published code lists of a group are scored; within a cohort no two diseases share more than one diagnosis code; a refit with close matches only (0.8 or more) is a sensitivity analysis (sections 2.2 and 2.3) |
| 27 | Model rules | Decided (16 December): entry at h² Z ≥ 4 with a check that the matrix is valid; as many factors as eigenvalues above 1, each disease in the domain it loads on most at 0.30 or more, and out of it if its residual hits zero (section 5.3) |
| 28 | MVP standard errors | Decided (16 December): FinnGen's method, from the effect and its P value (section 3.3) |
| 29 | UK Biobank replication | Decided (16 December): our own GWAS, after the freeze, on FinnGen's definitions (section 2.2) |
| 30 | GBD release | Confirmed (16 December): GBD 2021 |
| 25 | Mapping record | Decided (16 December): the maps used and every judgement about a bad match or an implausible code are documented in `mapping.md`, and kept so |
| 31 | Refits | Decided (16 December), on your condition that they take under a day; together about an hour. They need no factor GWAS and cannot change the model. (a) The frozen model in FinnGen alone and in MVP alone, not in All of Us alone, where 13 of 40 GWAS reach h² Z 4. (b) The model without five diseases a reviewer may not accept as chronic diseases of ageing: intestinal obstruction, pressure ulcer, psoriasis, kidney stones and thyroid cancer. The list is fixed here, before any model is seen. (Pressure ulcer has since left the list altogether: decision 32) |
| 32 | After the first models | Decided (16 December, 15:42), after no candidate met the limits (best: bifactor of 20 diseases, CFI 0.849, SRMR 0.086 on the even chromosomes). (a) Pressure ulcer is excluded under the existing rule against diseases defined by an exposure, here pressure; 42 diseases remain. (b) A disease may belong to more than one domain, as in the frailty paper (section 5.3, rule 4). (c) The limits stay. If the model does not reach a CFI of 0.90, it comes back to you before anything else runs |
| 33 | The model | Decided (16 December, about 16:05). (a) The limits are CFI of at least 0.85 and SRMR of at most 0.08, and the bifactor model of the second run (19 diseases, 0.882 and 0.077) is locked; then the factor GWAS and the refits of decision 31. (b) The write-ups give CFI and SRMR without reference to a threshold, because the model search was exploratory; they therefore call it exploratory too, and leave the test of the model to UK Biobank. (c) Contact dermatitis is excluded under the rule against diseases defined by an exposure; 41 diseases remain, and the model is the same. (d) The domains are named Cardio-Renal-Metabolic, Smoking-related, Structural & Arrhythmic Cardiac, and Other |
| 34 | Heterogeneity in the domains | Decided (16 December, 20:43; my proposal, which you accepted): a domain's GWAS is also cleared of the SNPs that are heterogeneous across all 19 diseases when every factor is estimated together, not only across its own (section 5.4) |
| 35 | Procedures | Decided (16 December, about 19:00): codes that describe a medical procedure or its after-effects, such as past treatment and implants, are excluded, as a fourth criterion beside infections, symptoms and exposures. It changes nothing on the present list |
| 36 | What counts as age-related | Decided (16 December, evening): our scan of GBD's 285 causes (levels 2 to 4) is the single source of truth, and every choice has to fit it. No other definition and no other data on incidence by age |
| 37 | Liver disease | Decided (16 December, evening): GBD's three age-related liver diseases are out, since each is named by the exposure that caused it |
| 38 | Own entry, and the anchor | Decided (16 December, evening). (a) The strict rule: a disease needs its own GBD entry, at level 3 or 4, that passes the scan. Belonging to a catch-all category that passes is not enough, so hypothyroidism, obesity and high cholesterol stay out. (b) FinnGen stays the anchor: the six diseases that pass, have no FinnGen phenotype and could have come from MVP (pancreatitis, leukaemia, liver cancer, larynx cancer, the myelodysplastic and myeloproliferative group, sarcoma) are not added. Both describe the list as it was built, so nothing is refitted: 41 diseases |
| 39 | The general factor's GWAS | Decided (16 December, 20:43; my proposal, which you accepted: "yes, do it"): the variant acts on the general factor alone; the domains are estimated with all factors together, as before. The model, the data and the estimator stay. Then the post-GWAS analyses (section 5.4) |
| 40 | The factor GWAS's solver | Decided (16 December, 21:44): the results of the direct solution are kept, with no `userGWAS` rerun. The methods say what it is and why Genomic SEM's own analytic option was not used: unreleased and called alpha, it leaves out a variant's contribution to the covariances among diseases and agreed less well with `userGWAS` on the same 21,995 variants (`checks/analytic_option_comparison.tsv`) |
| 41 | Post-GWAS and benchmarking | Decided (16 December, about 21:50): every post-GWAS analysis of the UK Biobank model, and its benchmarking against other scores (mvAge and others), is run again for the new model in this folder. The old results are marked stale where they are, not moved. Written up as a plan first (section 9) |
| 48 | More benchmarks | Decided (17 December, about 01:15): all six of section 9.5 are added ("all of it"). They are fixed in this plan, in a dated commit, before any UK Biobank participant data are read; there is no formal preregistration |
| 47 | The strand bug | Decided (16 December, about 23:10): keep the fix at the heterogeneity-filter step (commit f30cf6b); no rebuild from the source files. The model never used a re-signed variant; the variants the bug dropped (about 0.2% of the GWAS, near centromeres and in duplicated sequence) are a stated gap. v2 of the handover is final (section 9.3) |
| 42 | Fine-mapping LD (P1) | Decided (16 December, about 22:10): the same UK Biobank reference panel as the old run, 50,000 unrelated White British participants for SuSiE and a nested 20,000 for COJO (seed 20261108). Genotypes only, no phenotypes; allowed before the freeze because fine-mapping feeds neither the scores nor the benchmarking. For our discovery the LD is out-of-sample |
| 43 | UKB-PPP protein QTLs (P2) | Decided (16 December, about 22:10): used for the lookups and colocalisation. Needs a new Synapse token from you |
| 44 | Comparator scores (P3) | Decided (16 December, about 22:10): refreshed here, in coordination with the MR-PheWAS session so that nothing is done twice or overwritten |
| 45 | Where scores are compared (P4) | Decided (16 December, about 22:10): UK Biobank Europeans first, then South Asian, then Black participants, every comparator in every group. Comparators whose GWAS included UK Biobank have an in-sample advantage in the European group, noted with each result |
| 46 | Ageing-outcome MR (P5) | Decided (16 December, about 22:10): a full refresh with the new results, done by whichever session owns it, without doubling the MR-PheWAS session's work. Agreed with that session at 22:15: it owns the whole ageing-outcome analysis, including the general factor's genetic correlations with the ageing GWAS (its Table 4), and starts when this session hands over the general factor's GWAS (section 9.3) |

## 1. The design, and the guidance behind it

Sources: Grotzinger et al. 2019 (Nat Hum Behav; "G19" below) and the GenomicSEM wiki ("wiki", cloned 8 December).

| # | Choice | Guidance |
|---|---|---|
| 1 | Nothing from UK Biobank in discovery, so that it can test the model | G19 re-estimated its model on GWAS without the target cohort "to prevent overlap between discovery and target samples" |
| 2 | Disease phenotypes from three health systems; no symptom or administrative code | LDSC intercepts absorb sample overlap, not a heritable tendency to be admitted and coded. Negative controls and a test for hospital contact are in the evaluation (section 6) |
| 3 | One indicator per GBD cause, so that no two are versions of one disease | Wiki: a Heywood case gives estimates "that could not exist in the population" |
| 4 | Indicators fixed from the GBD list and the map, with the power rules written down first; coverage of the list is reported | G19: the choice of phenotypes depends on "the researcher's objectives" |
| 5 | The covariance matrix is not smoothed beforehand. If making it valid moves a covariance by more than one standard error, the weakest disease leaves (section 5.3) | Wiki: a smoothing change above 0.025 "may be cause for concern" and "often occurs when low powered traits are included"; rerun without them |
| 6 | 991 jackknife blocks (section 2.4) | Wiki: above 18 traits the block count rises automatically |
| 7 | One rule for the number of factors, fixed beforehand, on the odd-chromosome matrix (section 5.3) | Wiki recommends `paLDSC`, which draws its null from the sampling covariance matrix; the rule used is that of the closest published analysis |
| 8 | Exploratory analysis on odd chromosomes, confirmatory on even; then replication in another cohort | Wiki describes odd and even as "a hold-out sample". It guards against sampling noise, not against anything the cohorts and their records share, hence the replication |
| 9 | All candidate models on the same indicators by DWLS, with ML as a sensitivity analysis; residual correlations inspected | G19: compare "competing models of the same data"; WLS can be "dominated by ... the most well powered GWASs" |
| 10 | Every factor must be identified before the GWAS, which is first checked on 22,000 SNPs | — |
| 11 | The model is chosen by fit. Q<sub>SNP</sub> is reported for every factor, and loci are counted with and without the SNPs that fail it | G19 used Q<sub>SNP</sub> to choose between models (69 hits under one factor, 20 under three) |
| 12 | The factor's scale is chosen in the settings and results are reported on both scales | Wiki: do not use `std.lv = TRUE` if N̂ is needed |
| 13 | FinnGen's files are already filtered at imputation r² ≥ 0.6 and LDSC uses HM3 SNPs only | G19: INFO ≥ 0.9 |
| 14 | N<sub>eff</sub> summed over cohorts with sample prevalence 0.5; population prevalence is the pooled case fraction of the cohorts behind each GWAS (section 3.3). Standardised results do not depend on it | Wiki: prevalence from epidemiological studies; sum of N<sub>eff</sub> with sample prevalence 0.5 |
| 15 | A closed-form estimator that reproduces `userGWAS` (section 5.4), so that a factor GWAS takes about an hour | — |

## 2. The map

The maps, their versions, how they fit each biobank's guidance and every judgement are in `mapping.md`.

### 2.1 The chain and its published links

```
GBD ARD cause
  └─ ICD-10 codes ............ IHME cause-to-ICD map; our approved code map (sha256 bdee89d1…, 103 units)
       ├─ ICD-10 3-character code ... Pan-UKB "icd10" phenotype (replication)
       └─ FinnGen endpoint ......... FinnGen DF12 endpoint definitions (ICD-10 rules per endpoint)
            ├─ MVP phecode ......... FinnGen_R12_MVP_UKBB_mapping.tsv (330 pairs; Phecode Map 1.2)
            ├─ All of Us phecodeX .. map_draft/candidate_cohorts.tsv (our pairs, same overlap rule)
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

### 2.2 From FinnGen phenotypes to the other cohorts

**One language: ICD.** Every phenotype here is a list of ICD codes. FinnGen and UK Biobank record the WHO's ICD-10. MVP
and All of Us record the US versions (ICD-9-CM, then ICD-10-CM) and publish GWAS of ready-made groups of those codes,
phecodes and phecodeX. So the task is to pick, for each FinnGen phenotype, the group whose codes overlap it most, from
0.5 (`scripts/match_cohorts.py`). OMOP is not the bridge. All of Us stores its records in OMOP, but phecodeX is defined
by ICD codes, and going through OMOP's SNOMED concepts would add a second translation. PheTK, a published tool for
phecodes on All of Us, works from the ICD codes too (Tran et al. 2024, doi:10.1093/bioinformatics/btae719), and All of
Us's own methods name phecodeX and a minimum of two codes (section 3.2).

**Two code lists per group.** Each group is published with a WHO ICD-10 list and an ICD-10-CM list. Both are compared
with the FinnGen phenotype's list at four characters, and the larger overlap counts. Neither is enough alone. The WHO
list misfiles some codes: unspecified knee osteoarthritis sits under "arthropathy NOS", so MVP's osteoarthritis scores
0.23 there and 1.00 on the US list. The US list adds "history of" codes to most cancers.

**Sub-codes are folded in, not dropped.** A three-character code stands for all its sub-codes. US codes run to seven
characters. They are brought to four, and a four-character code then counts by the share of its most detailed sub-codes
that belong to the group: history of pancreatic cancer (Z85.07) brings in its share of Z85.0, not all of it. No FinnGen
definition among the 50 goes deeper than four characters. The weak point is that the share counts sub-codes equally,
not by how often each is used.

**One-sex diseases** are matched to an analysis of that sex. This changes breast cancer only: women-only in both US
cohorts (MVP 174.11, All of Us `CA_105.1`). Its 0.50 in All of Us is low because half of the US breast cancer
codes are for men.

**How our bar compares.** FinnGen accepted a pair only if the two code lists were identical or more than 90% of its
participants were shared. All of Us, matching its phenotypes to UK Biobank's, asked for r² of at least 0.8 between them in
the same people. Both tests need participant data. Our 0.5 on the code lists is a lower bar. What supports it: our rule
picks FinnGen's own phecode for 306 of the 327 published pairs that can be scored (`checks/mapping_finngen_pairs.tsv`),
and every match still has to pass the genetic correlation between cohorts (section 3.3). As a sensitivity analysis the
model is refitted with close matches only (29 of MVP's 38 and 30 of All of Us's 40 reach 0.8).

**The weights hid one bad match.** Codes are weighted by hospital counts, and fungal skin infection is rare in hospital and
common in US clinics. So All of Us's "Infection of the skin" scored 0.91 for bacterial skin disease although it holds
ringworm and nail fungus. Re-scoring every match at US code frequencies keeps 32 of 38 (MVP) and 38 of 40 (All of Us);
I read the differences one by one (`mapping.md` section 3). So that it cannot recur, no two diseases may share more than
one diagnosis code within a cohort (decided 16 December). A single shared code is allowed because it can name both
diseases, as the code for diabetic kidney disease does.

**Your decisions on the matches (16 December).** Each was reviewed for what the group counts beyond the FinnGen phenotype,
what it misses, and its cases and prevalence in each cohort. The full record is `mapping.md` section 4.

| Disease | Decision and reason |
|---|---|
| Intestinal obstruction | All of Us left out (decided). Its "Intestinal obstruction" shares ten codes with our hernia phenotype, because it counts hernias with obstruction. It also counts ulcers with obstruction, and leaves out ileus. Keeping it would count the same people as cases of two diseases and raise the correlation between them artificially. It was 12% of the sample; FinnGen and MVP give N<sub>eff</sub> 85,258 |
| Pulmonary arterial hypertension | Out (decided, on your condition that it stays only if well powered without MVP). MVP has it in 3,900 per million, national registries in about 50 (Leber et al. 2021, doi:10.1177/2045894020977300), and in VA hospitals these codes alone identified the true disease 16% of the time (Gillmeyer et al. 2021, doi:10.1016/j.chest.2020.12.010). FinnGen and All of Us together give 2,472, below the floor |
| Breast cancer | Women only, in all three cohorts. FinnGen's GWAS is in women, and All of Us analyses a disease in one sex when over 90% of its cases are of that sex. Men could come only from MVP, at most about 570 of 33,000 cases. MVP's both-sex analysis sets mostly female cases against controls who are 93% men, which overstates its sample |
| Contact dermatitis | All of Us left out (decided). Its group includes the old US code 692.9, "contact dermatitis and other eczema, unspecified cause": 7.5% of its participants against 0.69% in FinnGen. At FinnGen's three lead regions its effects are 0.03 of FinnGen's, where the median match shows 0.63 and the next lowest 0.31. The agreement rule could not settle it (genetic correlation 0.65, SE 0.24). FinnGen alone gives N<sub>eff</sub> 13,706, probably too weak to enter the model |
| Pruritus | Dropped (decided): a symptom, not a disease. The rule now covers every symptom (section 2.3) |
| Melanoma | MVP 172.11 (decided). The broader 172.1 also counts "history of" codes and gives 10.4% of MVP against 1.1% of FinnGen. The two tie on the WHO list, and the rule now settles a tie by the other list, which favours 172.11. It changes no other disease's match |
| Upper digestive disease | FinnGen alone (decided). It is the only cohort with one phenotype for the whole disease (gastritis 30%, reflux 27%, other oesophageal disease 19%, dyspepsia 8%, ulcers 7%). The others have pieces: MVP oesophageal disease (covers 46%), gastritis (30%) and ulcers (7%); All of Us reflux (27%), gastritis (24%) and ulcers (10%). Adding MVP's oesophageal disease (189,441 cases) would turn it into mostly reflux. FinnGen alone gives N<sub>eff</sub> 259,389 |

**UK Biobank, after the freeze only** (your rule of 15 December). There we hold each participant's diagnoses, so nothing
has to be matched: the FinnGen phenotype's own ICD-10 list is applied, and anyone with any of its codes is a case.
However many small codes the list has (median 9, at most 73), they give one disease. UK Biobank and Finland both
record WHO ICD-10. What cannot be reproduced is FinnGen's use of drug records (ten of the diseases).

**The replication GWAS is our own (decided 16 December).** Pan-UKB's published GWAS are of single 3-character codes or
phecodes, and 15 of the phenotypes span several 3-character codes. FinnGen's published UK Biobank counterparts cover
only part of the list and mix definitions. So we run our own GWAS in UK Biobank on the definitions above, and one
definition serves the replication and the score evaluation: about 41 REGENIE runs, or 19 for the diseases of the model, after the freeze.

### 2.3 The rule (decided 16 December: option B, GBD's main disease level, and your four exclusions)

One rule replaces the hand review of 8 December and its 103 verdicts. `scripts/build_indicator_list.py` applies it
and writes `map_draft/indicator_list.tsv`.

| Step | Left |
|---|---|
| GBD causes tested for an age trend in incidence (`map_draft/gbd_causes.tsv`) | 285 |
| Trend significant (one-sided Mann–Kendall, q < 0.05) | 155 |
| Trend present in at least 95% of 204 countries | 123 |
| Non-communicable (drops pneumonia, shingles, four other infections and adverse effects of treatment) | 116 |
| Not an infection (below) | 112 |
| Not a symptom or sign (below) | 109 |
| Not defined by an exposure (below) | 99 |
| A disease or subtype, not a broad group | 92 |
| Not one of GBD's "other" categories | 87 |
| Subtypes folded into their disease at GBD's main level (level 3) | 58 |
| GBD publishes ICD-10 codes | 58 |
| A FinnGen phenotype matches | 48 |
| N<sub>eff</sub> ≥ 5,000 over the cohorts | 41 |

A listed subtype stands for itself only where its level-3 cause is not on the list or is an "other" category
(benign prostatic hyperplasia, kidney stones, genital prolapse, contact dermatitis, colorectal polyps).

**Your four exclusions (16 December), applied to GBD's whole list wherever it files them.**

1. **No infectious disease.** GBD's communicable branch holds pneumonia, shingles and four more. It files three others by organ:
   bacterial skin disease (with its subtype cellulitis), fungal skin disease and endocarditis, which GBD defines as infective.
   The test is infection, not "chronic", which would need a judgement for stroke or kidney stones.
2. **No symptom or sign, diseases only.** Pruritus, low back pain and neck pain. Pruritus was on the list until your review.
   The two pains had already failed the 75% rule below.
3. **No disease defined by an exposure.** Pneumoconiosis: silicosis, asbestosis, coal workers' lung and the rest. No FinnGen
   phenotype had matched it. After the first models you added pressure ulcer (pressure) and then contact dermatitis (contact), decisions 32 and 33,
   and then liver disease by cause (decision 37).
4. **No medical procedure or its after-effects** (decision 35). GBD files them as injuries, so none was on the list.

**Its own entry, from one anchor (decision 38).** A disease is on the list only if GBD has an entry for it, at level 3 or 4, and that entry passes. A
passing catch-all says nothing about its members: the scan gives hypothyroidism and goitre the same answer. And a disease needs a FinnGen phenotype; MVP and
All of Us add participants to FinnGen's diseases, not diseases of their own.

**One phenotype per cause.** A cause can hold many small ICD-10 codes (median 9, at most 126). They are never
analysed singly. The FinnGen phenotype whose codes overlap the cause's most is taken (intersection over union,
codes weighted by how often they are recorded), and anyone with any of its codes is a case. Two thresholds:

- overlap of at least 0.5, the same as for MVP and All of Us;
- at least 75% of what the phenotype counts belongs to the cause, so a wider condition cannot stand in for it.
  Set after seeing the matches and before any genetic result; you accepted both on 16 December. It removes tooth loss
  and liver cancer. The phenotypes kept are 75% (upper digestive disease) to 100% inside their cause.

FinnGen's variants of a phenotype (primary care added, controls narrowed) are not used. Two departures, both in
the script with their reason and both decided: acute kidney injury (N17) is left out of GBD's chronic kidney disease
list; and peripheral arterial disease.

**Peripheral arterial disease (decided 16 December).** Until then it rested on general atherosclerosis
(`I9_ATHSCLE`, I70), which captured 23% of the cause and was 38% something else. Release 12 has no phenotype for
the disease. Its best match by code (I73) holds 3,153 cases, because Finnish hospitals code the disease I70.2.
Release 13 has `I9_PAD`, 22,244 cases in the same participants, capturing 68% of the cause and 88% inside it. MVP
changes with it, from atherosclerosis (440) to peripheral vascular disease (443.9; N<sub>eff</sub> 143,468 against
79,352), and All of Us from limb atherosclerosis (`CV_436.2`) to `CV_448.9`.

### 2.4 The diseases

**Analysed (41).** 36 have a phenotype in all three cohorts, four in two, and upper digestive disease in
FinnGen only. N<sub>eff</sub> is before the agreement rule, which takes All of Us out of hernia and stomach cancer.

| Disease (GBD name) | FinnGen phenotype | Cases | Cause captured / within | MVP phecode | All of Us code | N<sub>eff</sub> |
|---|---|---|---|---|---|---|
| Diabetes mellitus | `T2D` | 82,878 | 0.74 / 0.98 | 250.2 | `EM_202.2` | 756,552 |
| Ischemic heart disease | `I9_IHD` | 84,088 | 1.00 / 1.00 | 411 | `CV_404` | 729,024 |
| Osteoarthritis | `M13_ARTHROSIS` | 101,454 | 1.00 / 0.91 | 740 (ours) | `MS_708` | 830,546 |
| Inguinal, femoral, and abdominal hernia | `K11_HERNIA` | 73,682 | 1.00 / 0.93 | 550 | `GI_520` | 546,504 |
| Benign and in situ intestinal neoplasms | `CD2_BENIGN_COLORECANI` | 29,048 | 0.50 / 1.00 | 208 | `CA_136.4` | 529,496 |
| Benign prostatic hyperplasia | `N14_PROSTHYPERPLA` | 41,137 | 1.00 / 1.00 | 600 (ours) | `GU_602.1` | 528,507 |
| Atrial fibrillation and flutter | `I9_AF` | 63,532 | 1.00 / 1.00 | 427.2 | `CV_416.2` | 498,462 |
| Chronic obstructive pulmonary disease | `J10_COPD` | 24,138 | 0.98 / 1.00 | 496 (ours) | `RE_474` | 446,058 |
| Chronic kidney disease | `N14_CHRONKIDNEYDIS` | 12,787 | 0.71 / 0.96 | 585.3 | `GU_582.2` | 316,929 |
| Non-rheumatic valvular heart disease | `I9_VHD` | 28,602 | 1.00 / 1.00 | 395 | `CV_413` | 273,931 |
| Gallbladder and biliary diseases | `K11_CHOLELITH` | 49,834 | 0.68 / 1.00 | 574.1 | `GI_550.1` | 273,813 |
| Stroke | `C_STROKE` | 53,492 | 0.52 / 1.00 | 433.2 (ours) | `CV_431` | 301,337 |
| Upper digestive system diseases | `K11_OESSTODUO` | 76,563 | 0.98 / 0.75 | none | none | 259,389 |
| Prostate cancer | `C3_PROSTATE_EXALLC` | 20,368 | 1.00 / 1.00 | 185 (ours) | `CA_107.2` | 244,583 |
| Urolithiasis | `N14_CALCUKIDUR` | 12,999 | 0.72 / 1.00 | 594 | `GU_585` | 234,631 |
| Lower extremity peripheral arterial disease | `I9_PAD` (release 13) | 22,244 | 0.68 / 0.88 | 443.9 (ours) | `CV_448.9` | 246,707 |
| Gout | `M13_GOUT` | 12,342 | 1.00 / 1.00 | 274.1 | `MS_703.1` | 219,114 |
| Cardiomyopathy and myocarditis | `I9_CARDMYO` | 7,649 | 0.85 / 1.00 | 425 | `CV_414` | 130,728 |
| Psoriasis | `L12_PSORIASIS` | 12,760 | 0.99 / 1.00 | 696.4 | `DE_664.4` | 130,284 |
| Breast cancer | `C3_BREAST_EXALLC` | 24,270 | 1.00 / 1.00 | 174.11 (ours) | `CA_105.1` | 118,245 |
| Genital prolapse | `N14_FEMGENPROL` | 23,074 | 1.00 / 1.00 | 618 (ours) | `GU_623` | 101,549 |
| Alzheimer's disease and other dementias | `F5_DEMENTIA` | 24,864 | 0.58 / 0.95 | none | `NS_328.1` | 100,242 |
| Paralytic ileus and intestinal obstruction | `K11_ILEUS` | 11,750 | 1.00 / 1.00 | 560 | none | 85,258 |
| Tracheal, bronchus, and lung cancer | `C3_BRONCHUS_LUNG_EXALLC` | 9,639 | 1.00 / 1.00 | 165.1 | `CA_102.1` | 95,139 |
| Colon and rectum cancer | `C3_COLORECTAL_EXALLC` | 11,790 | 0.96 / 1.00 | 153 (ours) | `CA_101.41` | 93,557 |
| Bladder cancer | `C3_BLADDER_EXALLC` | 4,852 | 1.00 / 1.00 | 189.21 | `CA_108.5` | 66,136 |
| Parkinson's disease | `G6_PARKINSON` | 5,861 | 0.89 / 1.00 | 332 | `NS_324.11` | 62,468 |
| Malignant skin melanoma | `C3_MELANOMA_SKIN_EXALLC` | 5,753 | 1.00 / 1.00 | 172.11 (ours) | `CA_103.1` | 77,006 |
| Non-Hodgkin lymphoma | `C3_NONHODGKIN_EXALLC` | 5,225 | 0.98 / 1.00 | 202.2 | `CA_122.2` | 50,874 |
| Kidney cancer | `C3_KIDNEY_NOTRENALPELVIS_EXALLC` | 3,926 | 0.93 / 1.00 | 189.11 | `CA_108.41` | 42,748 |
| Interstitial lung disease and pulmonary sarcoidosis | `IPF` | 2,700 | 0.54 / 1.00 | 502 | `RE_481.4` | 39,771 |
| Thyroid cancer | `C3_THYROID_GLAND_EXALLC` | 2,859 | 1.00 / 1.00 | 193 | `CA_110.1` | 27,401 |
| Lip and oral cavity cancer | `C3_ORALCAVITY_EXALLC` | 1,614 | 0.77 / 1.00 | 145 (ours) | `CA_100.1` | 26,184 |
| Pancreatic cancer | `C3_PANCREAS_EXALLC` | 3,139 | 1.00 / 1.00 | 157 | `CA_101.8` | 21,752 |
| Vascular intestinal disorders | `K11_VASCINT` | 2,545 | 1.00 / 1.00 | 441 | `GI_517` | 20,408 |
| Uterine cancer | `C3_CORPUS_UTERI_EXALLC` | 3,490 | 1.00 / 1.00 | none | `CA_106.21` | 17,101 |
| Brain and central nervous system cancer | `C3_BRAIN_EXALLC` | 1,894 | 0.94 / 1.00 | 191.11 | `CA_109.3` | 15,467 |
| Multiple myeloma | `C3_MULT_MYELOMA_EXALLC` | 1,608 | 0.84 / 1.00 | 204.4 (ours) | `CA_123` | 14,931 |
| Stomach cancer | `C3_STOMACH_EXALLC` | 2,296 | 1.00 / 1.00 | 151 | `CA_101.2` | 14,683 |
| Esophageal cancer | `C3_OESOPHAGUS_EXALLC` | 1,277 | 1.00 / 1.00 | 150 | `CA_101.1` | 14,235 |
| Ovarian cancer | `C3_OVARY_EXALLC` | 2,339 | 1.00 / 1.00 | none | `CA_106.3` | 12,418 |

**Below the sample-size floor (7).** They are candidates by the rule and too rare to estimate, All of Us included:
malignant neoplasm of bone and articular cartilage (N<sub>eff</sub> 3,952), motor neuron disease (N<sub>eff</sub> 3,889), cervical cancer (N<sub>eff</sub> 3,498), pulmonary arterial hypertension (N<sub>eff</sub> 2,472, without MVP), eye cancer (N<sub>eff</sub> 2,212), mesothelioma (N<sub>eff</sub> 1,765), nasopharynx cancer (N<sub>eff</sub> 607).

**On the list, with no matching phenotype (10).**

| Cause | Why |
|---|---|
| Edentulism | no FinnGen phenotype matches it; the nearest, Other disorders of teeth and supporting structures, overlaps 0.65 with 65% inside the cause |
| Endocrine, metabolic, blood, and immune disorders | no FinnGen phenotype matches it; the nearest, Disorders of lipoprotein metabolism and other lipidaemias, overlaps 0.40 with 100% inside the cause |
| Gallbladder and biliary tract cancer | no FinnGen phenotype matches it; the nearest, Malignant neoplasm of intrahepatic ducts, biliary tract and gallbladder, excluding all cancers (controls excluding all cancers), overlaps 0.30 with 30% inside the cause |
| Larynx cancer | no FinnGen phenotype matches it; the nearest, Malignant neoplasm of head and neck, excluding all cancers (controls excluding all cancers), overlaps 0.17 with 17% inside the cause |
| Leukemia | no FinnGen phenotype matches it; the nearest, Lymphoid leukaemia (controls excluding all cancers), overlaps 0.50 with 100% inside the cause |
| Liver cancer | no FinnGen phenotype matches it; the nearest, Malignant neoplasm of intrahepatic ducts, biliary tract and gallbladder, excluding all cancers (controls excluding all cancers), overlaps 0.54 with 54% inside the cause |
| Myelodysplastic, myeloproliferative, and other hematopoietic neoplasms | no FinnGen phenotype matches it; the nearest, Myeloproliferative diseases (CML excluded), overlaps 0.39 with 95% inside the cause |
| Neuroblastoma and other peripheral nervous cell tumors | no FinnGen phenotype matches it; the nearest, Malignant neoplasm, excluding all cancers (controls excluding all cancers), overlaps 0.00 with 0% inside the cause |
| Pancreatitis | no FinnGen phenotype matches it; the nearest, Other diseases of pancreas, overlaps 0.44 with 100% inside the cause |
| Soft tissue and other extraosseous sarcomas | no FinnGen phenotype matches it; the nearest, Malignant neoplasm, excluding all cancers (controls excluding all cancers), overlaps 0.00 with 0% inside the cause |

**What option B changed.** Out: pneumonia and shingles (communicable), low back pain (a symptom), and other infections and pancreatitis (no
FinnGen phenotype overlaps GBD's definition by half with enough of it inside). Merged: knee and hip osteoarthritis;
reflux, gastritis and ulcer; subarachnoid haemorrhage into stroke. In: contact dermatitis
and pressure ulcer, which have since left under the exposure rule.

**What it costs.** Upper digestive disease rests on FinnGen alone: no MVP or All of Us phenotype covers half of it.
Reflux by itself had large GWAS in both.

**Sex-specific diseases.** Six, kept as ordinary indicators (decision 13): benign prostatic hyperplasia and
prostate cancer; breast, uterine and ovarian cancer and genital prolapse. LDSC needs neither shared participants
nor the same sex. The model is refitted without them as a sensitivity analysis.

**The ceiling.** Genomic SEM warns when the LD-score step needs more than 1,000 jackknife blocks. The regressions were run on 43 diseases, before the last two exclusions, and needed
991; in simulation, with 44, about 32 pass the heritability cut and 24 stay in the model (section 5.3).

### 2.5 From draft to frozen map

1. Your answers are in the scripts with their reasons, and the tables are regenerated (done 16 December).
2. The list was frozen on 16 December before any genetic correlation was computed, and again the same day after your review,
   which came after the agreement between cohorts was known and before any correlation between diseases was seen: sha256 of `map_draft/candidate_cohorts.tsv` and
   `indicator_list.tsv` in `checks/frozen_map.sha256`. Every run checks it.

No phenotype is checked in UK Biobank records before the freeze (your rule of 15 December).

## 3. Summary statistics without UKB

### 3.1 What exists

| Source | Public | European N | Phenotypes | GWAS | Controls | Build |
|---|---|---|---|---|---|---|
| FinnGen release 12 | Yes, open bucket | 500,348 | 2,469 endpoints from national registers | REGENIE, log odds ratio | Non-cases minus people with related diagnoses | GRCh38 |
| FinnGen release 13 | Yes | 500,186, same participants | 2,754; cancer endpoints renamed | Same | Same | GRCh38 |
| MVP (Verma et al. 2024), in two analyses (below) | Yes, dbGaP phs002453, no application | Up to 451,195 in the published analysis | 1,243 phecodes released for Europeans; case = two or more codes, control = none. All "mental disorder" phecodes withheld, dementia included | SAIGE, odds ratio and confidence interval | Everyone with no code for that phecode | GRCh38 (checked on rs3094315) |
| All of Us, All by All tables | No: Researcher Workbench, Controlled Tier; export on request (section 3.2) | 227,273, up to 176,523 with diagnoses | phecodeX, two or more codes for a case, from US health records | SAIGE 1.4.8, odds ratio and standard error | Everyone who is not a case; the affected sex only where over 90% of cases are of one sex | GRCh38 |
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
sex-specific diseases. Against the earlier run it costs 1 to 2% of MVP's sample, and all the MVP files go
through our script, which reproduces FinnGen's MVP columns exactly (section 3.3) and keeps the strongest SNPs
that FinnGen's columns lose to p-value underflow. FinnGen's own MVP columns are then used only inside
FinnGen's ready-made column, in the sensitivity analysis.

One pairing changes with the decision. For breast cancer FinnGen's pair, phecode 174, is a both-sex analysis,
because the earlier run had no sex-specific phecodes. The published run has women-only phecodes, which match
FinnGen's women-only endpoint, so our own match is used there (174.11: 1,919 cases, 30,790 controls). Settled on
16 December: women only in every cohort (section 2.2).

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
download request on 9 December 2026, for the 47 codes of the list as it then was (you confirmed this the same
day), had those files on 15 December and twelve more on 16 December. They go in `data/allofus/` as delivered, not in `aou/`,
which is part of the repository. This section holds what I could establish, the phenotype list, and what
happens when the data arrive.

**What the resource is.** All of Us ran GWAS of several thousand phenotypes in its sequenced participants,
one per ancestry group, and released them as the "All by All" tables. They sit in the Controlled Tier of the
Researcher Workbench as Hail tables; the public browser shows them and offers no download. Diagnoses are
phecodeX codes built from participants' health records.

**How they were made** (read at source on 16 December: Lu et al. 2026, medRxiv, doi:10.64898/2026.05.08.26350964, and its
supplement). Diseases are phecodeX, from the phecode authors' repository. A case has at least two codes. Phenotypes with
at least 200 cases in a group were analysed, and where more than 90% of cases were of one sex, only that sex was. GWAS
were run within six genetic-similarity groups, after removing outliers (227,273 people in the European-like group), with
SAIGE 1.4.8, adjusted for age, age², sex, their interactions and 20 principal components. Two phecodeX phenotypes failed
their quality control; neither is ours. The version of phecodeX is not stated: their code list fits 1.0 and not 1.1.
The support site itself still refuses automated readers.

**Rules for taking results out.**

- *Read in full* (Data and Statistics Dissemination Policy, version of 12 May 2020): participant-level data
  never leave the Workbench; no count of 1 to 20 participants may be published or distributed, nor any
  statistic from which one can be derived; exceptions "will be rare".
- *From search summaries only:* summary statistics without row-level data may be downloaded, a GWAS file
  being the example given; allele counts below 40 must be censored when results are shared; a download above
  the egress threshold needs a Large Download Request (a summary of the data and a statement that no
  participant-level data are included), and an unannounced large download suspends the account automatically.

**The requests.** Two, of 47 codes (9 December) and 12 codes (16 December), both delivered: 59 files, of which 40 are in
use. Motor neuron disease (308 cases) and bone cancer (342) stay under the sample-size floor even with All of Us. The files
hold the European group only, variants with minor-allele frequency of at least 0.5%, allele frequency in the whole
sample and never by case status, and case and control totals. Nothing else is needed: I ran the matching rule at
overlaps from 0.35 to 0.5, and with your cut-offs no other file is called for.

**The European-group GWAS, not All of Us's own meta-analysis.** All of Us also publishes a meta-analysis
across its ancestry groups for each phenotype. It is not what we take. A meta-analysis of meta-analyses is
sound in itself: with inverse-variance weights and independent cohorts it equals one meta-analysis of all
the parts. The objection is ancestry. Roughly two-fifths of All of Us's sequenced participants are outside
its European group (about 227,000 of almost 400,000 are in it; figures from the earlier look-up and a search
summary, not read at source), so its meta-analysis would break the single-ancestry design far more than
FinnGen's ready-made column, at 11%, would have. Taking the European group also keeps each cohort's result
separate, which the cross-cohort checks need.

**Phenotype matching.** By the rule of section 2.2. Of the 41 diseases, 29 match closely (overlap ≥ 0.8), 10 partly, and
two not at all: upper digestive disease and intestinal obstruction. The runners-up are in `map_draft/match_ranked.tsv`.

**When the data arrive.**

1. Align to FinnGen's variants by GRCh38 position and alleles, flipping the effect where reference and
   alternate are swapped. Drop variants whose allele frequency differs from MVP's European frequency by more
   than 0.2, the threshold FinnGen applied to MVP and UKB.
2. Run LDSC on each phenotype alone: h², intercept, and the genetic correlation with FinnGen's GWAS of the
   same disease. The rule of section 3.3 applies: the All of Us GWAS is pooled unless that correlation is
   confidently below 0.8.
3. Meta-analyse (section 3.3).

**Timing (decided 9 December; decision 6 in section 0).** We wait for All of Us, with no cut-off date, so
the covariance matrices, EFA and CFA are run once, on the complete discovery data. You said to start on 16 December, with
everything in hand. The fallback I had proposed (build the model on FinnGen and MVP after a set date and keep All of Us
for replication) is not adopted.

**Checked on 15 and 16 December** (`data/logs/verify_aou.sh`, `data/logs/aou_verify.tsv`). The 59 files are exactly
the 59 requested codes, European group, data release 8 (from the file names). Each passes gzip integrity,
holds 12.5 million variants with effect-allele frequency between 0.005 and 0.995, a positive standard
error on every row, and one case and one control count throughout. Positions are GRCh38 and the effect
allele is the alternate allele: the known risk alleles have the known direction at TCF7L2 (type 2
diabetes), ABCG2 (gout) and APOE (dementia). Sex-specific phenotypes were run in the affected sex (66,000 to
70,000 men, 104,000 to 106,000 women, against a median of 174,000 for the others).

A search summary says All of Us withdrew some phecode results of the previous release (7), because cases had been
counted as controls in personal- and family-history phenotypes. Our files are all release 8, and none is a history
phenotype.

**Not stated in their methods:** which version of phecodeX they used, and whether a person with a single code is left in
the controls.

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
- **MVP** is the published analysis from dbGaP for all 38 phenotypes, put on FinnGen's variants by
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
- **Phenotype pairs.** FinnGen's published pairs for 26 MVP phenotypes; by the overlap rule, our own pairs for 12 more
  (section 3.6) and for All of Us (section 3.2).

**Scale.** FinnGen and MVP report log odds ratios from logistic mixed models (REGENIE; SAIGE), which is what
makes the inverse-variance combination valid; All of Us used SAIGE as well (section 3.2).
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
diseases), and a small cohort carries little weight in the meta-analysis anyway. For the same reason a cohort too small for its
correlation to be estimated at all stays in. The limit is Fieller's, which allows for the error of both
heritabilities: in simulation the usual limit (estimate plus 1.96 standard errors) dropped cohorts too often when a disease is
weak, 3 to 8% of the time at a true correlation of 0.8 against 2 to 4%. Chosen on 16 December, before any real comparison. 0.8 rather than 0.7
because well-matched pairs in the pilot sat at 0.79 to 0.91 and pass this rule. Also reported for every
disease: the heterogeneity p-values, the slope of each cohort's effects on FinnGen's at FinnGen's lead variants
(FinnGen's own check for mismatched phenotypes), and h² and intercept in each cohort.

**MVP standard errors (decided 16 December: FinnGen's method).** MVP publishes odds ratios, 95% confidence intervals and P
values to four significant digits, and no standard errors. We follow FinnGen and take the standard error from the effect
and its P value, and from the interval only where P is printed as zero. I had advised using the interval throughout, and
withdrew that after comparing the two in seven MVP files. They agree at almost every variant (median ratio 1.00 to 1.01),
but at strong signals (|Z| > 4) in the large GWAS the interval is wider than the P value implies: 8% for osteoarthritis,
10% for prostate cancer, 13% for ischaemic heart disease, 21% for type 2 diabetes. Using it would weaken MVP's best
findings and contradict its published P values. The cost of FinnGen's method is that variants whose odds ratio is printed
as 1 (0.2 to 1.5% per file) have no MVP estimate and rest on the other cohorts.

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

The meta-analysis of section 3.3 over the cohorts with a matched phenotype (table in section 2.4;
`map_draft/candidate_cohorts.tsv`).

**MVP (37 of 41).** FinnGen's published pair is used for 25. For the other 12 we take the phecode with the largest
ICD-10 overlap, from 0.5 (section 2.2). One match was turned down by hand, pulmonary arterial hypertension. Stroke's partner (433.2) is ischaemic stroke only, an
overlap of 0.54. The agreement rule of section 3.3 tests every pair on the data.

**No MVP (4).** Upper digestive disease (no phecode overlaps by half), dementia (MVP withheld
its mental-disorder phecodes), uterine and ovarian cancer (not released).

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

`/mnt/sdg` is the only writable disk (900 GB free on 16 December). Files are streamed, cut to the columns and variants
in use, and checked for integrity, columns and row count.

| Item | In use | Kept | Note |
|---|---|---|---|
| FinnGen | 41 files | 20 GB | `data/slim/`. Those added on 16 December are FinnGen's own files, with no UK Biobank column; peripheral arterial disease is release 13 |
| MVP, published (GIA) analysis | 37 files | 23 GB, and 6 GB aligned | `data/mvp/`, `data/mvp_aligned/`. Byte ranges inside dbGaP's archives (`scripts/fetch_mvp.py`) |
| All of Us, European group | 39 of 59 files | 13 GB | `data/allofus/`; aligned in `data/aou_aligned/` |
| Not in use | | 38 GB | Files of diseases no longer on the list, kept; nothing reads them |

Working space for GenomicSEM inputs, SNP tables, GWAS output and scores: about 150 GB at peak.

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
| Map | `GWAS/R/codemap_lib.R`'s approved code map | `scripts/code_sets.py`, `build_indicator_list.py`, `match_cohorts.py` |
| Fetch | `scripts/fetch_slim.sh`, `scripts/fetch_all.sh` with `data/manifest.tsv`; `scripts/fetch_mvp.py` (all run on 8 December) | `scripts/mvp_align.R` aligns MVP files to FinnGen's variants; the same step for the All of Us export |
| Meta-analysis | | `R/01a_meta.R` (alignment, agreement between cohorts, inverse-variance combination, Cochran's Q, the manifest), `scripts/aou_align.R`, `scripts/check_cohorts.R`, `scripts/run_meta.R` |
| Munge | `R/01_munge.R`: liftover to GRCh37, per-SNP N<sub>eff</sub>, build and polarity checks, N<sub>eff</sub> floor | Reads the meta-analysed GWAS, never a column that contains UKB |
| LDSC | `R/02_ldsc.R`: full, odd and even matrices; h² table | Pre-smoothing and the adaptive threshold removed (16 December); the entry rules of section 5.3; prevalence from the manifest |
| EFA | `R/03_efa.R` | The factor rules of section 5.3 |
| CFA | `R/04_cfa.R`, model builders in `R/utils.R` | All candidate models on the same indicators; the refit rule; the check that a model is admissible; the steps if fit falls short (section 5.3) |
| Replication | `subset_covstruc()`, `usermodel` | New small stage; `localSRMD` for invariance |
| SNP table | `R/07_sumstats.R` | None |
| Factor GWAS | `R/07b_gwas_smoke.R`, `run_userGWAS_chunked()` | Fast estimator with validation (section 5.4) |
| Post-GWAS | `R/12`–`R/30` | Allele and frequency annotation from the discovery data; fine-mapping reference (section 5.5) |
| Scores and evaluation | `R/29_prs.R`, `R/31_prs_eval*.R`, `R/32_figures*.R` | New target sample and outcomes (section 6) |

### 5.2 Phases, checks and time

The times were estimated for 10 CPUs; you allowed 30 on 16 December. Long jobs are started detached, with BLAS threads set to 1.
Phases 3 to 8 run as one chain, `scripts/run_discovery.sh`, from a committed version that is written to the log.

| Phase | Work | Check before moving on | Wall-clock |
|---|---|---|---|
| 0 | Worktree (done), config, record software versions | Tests pass on the branch (baseline: 3 failing expectations in two tests) | 0.5 day |
| 1 | Sign off the review and freeze the map (sections 2.4 and 2.5) | Signed off and hashed | 1–2 days, mostly review |
| 2 | Fetch and align the cohorts' files (section 4) | Integrity, row count, header, sentinel SNPs | Done on 16 December |
| 3 | Per indicator and cohort: h² and intercept; the rg between cohorts for the same disease; share of controls FinnGen removed | Entry floor and power rule of section 5.3; checks of section 3.3 | 1 day |
| 4 | Meta-analyse each indicator's cohorts after the agreement rule (sections 3.3 and 3.6) | The code reproduces FinnGen's published column; no indicator contains another; pairs with rg > 0.9 resolved by the rule of section 5.3 | 2 hours |
| 5 | Multivariable LDSC: full, odd, even, for `discovery` and `fg` (`ukb` only after the freeze); the entry rule of section 5.3. Starts only when the discovery data are complete (section 3.2, timing) | The entry rules of section 5.3, a valid matrix among them | 0.5 day |
| 6 | EFA on odd chromosomes, CFA on even, model choice and freeze; then the consistency refits and the UK Biobank replication | Section 5.3 | 0.5 day |
| 7 | `userGWAS` on 22,000 SNPs; validate the closed-form estimator on the new model | Section 5.4 | 0.5 day |
| 8 | Factor GWAS, all SNPs | Failed fits under 0.1%; Q<sub>SNP</sub> calibrated | About an hour with the closed form; otherwise section 5.4 |
| 9 | QC filters, factor LDSC, loci, annotation, partitioned heritability, MAGMA, TWAS | Positive-control loci | 2–3 days |
| 10 | Score weights: clumping and thresholding, PRS-CS, LDpred2-auto, SBayesRC | — | 2–3 days |
| 11 | Evaluation in UKB (section 6) | — | 2 days |
| 12 | Figures, methods, results | — | 1–2 days |

**Started** on 16 December at your word, **stopped** the same day before the exploratory factor analysis so that you could review the
matches, and **restarted** at 14:15 with the final 43 diseases, from phase 4 (the comparison of phase 3 does not change). Nobody had
seen a factor, a model or, beyond the four-disease pilot of 8 December, a correlation between two diseases.

About three weeks elapsed, most of it review, post-GWAS and evaluation, not counting any wait for All of Us. More CPUs shorten phases 3, 9 and
10, which scale with cores.

### 5.3 Structure: rules fixed in advance

Coded in `R/02_ldsc.R`, `R/03_efa.R`, `R/04_cfa.R` and `R/utils.R` and tested on 16 December, before the
analysis began (tests in `tests/testthat/test-model-choice.R`). No cut-off comes from the 2026 model. The guide is the closest published
analysis, a nested Genomic SEM of 30 frailty traits by a group that includes the method's developer (Foote et al. 2025,
doi:10.1038/s41588-025-02269-0; its supplement read in full on 16 December).

**Which diseases are modelled**

1. **Entry** (decided 16 December). h² Z ≥ 4, and a positive heritability on both halves of the genome. The frailty paper
   uses the same cut. Then a check that the matrix is valid: if making the odd or the even matrix positive definite moves
   a genetic covariance by more than one standard error (Genomic SEM's own measure of smoothing), the disease with the
   lowest Z leaves, one at a time. In simulation at our sample sizes it never had to.
2. **Near-duplicates** (decided 15 December). Of two diseases with rg above 0.9, the one with the stronger age trend stays
   (larger Mann–Kendall τ), or the larger N<sub>eff</sub> if the trends are equal; the most correlated pair first.
3. **Diseases that share too little with the rest** (decided 16 December). A disease whose mean genetic correlation with the others, on the odd chromosomes, is 0.10 or less leaves
   before factors are sought. This is the frailty paper's rule. The diseases removed are listed as a finding, and the
   factor is described as one of the diseases that remain. If fewer than six remain there is no model: six is two domains
   of three, and three diseases fit one factor perfectly whatever the data.
   - *Why not drop those that load weakly on the general factor.* That keeps whatever makes a general factor look general.
     In simulations with no general factor at all it produced a false one in 75% of runs; the frailty rule did in 8%.
   - *What the frailty rule costs.* With a general factor it leaves about 24 of 32 diseases. If the truth were separate
     groups with nothing in common, it would leave 3, and fewer than six in 20 of 24 runs: we would report no model
     where one of separate groups might have fitted.

**Structure**

4. **Factors and domains** (decided 16 December; the second sentence changed the same day, decision 32). On the odd chromosomes, as many
   factors as there are eigenvalues above 1, with promax rotation. Each disease joins every domain it loads on at 0.30 or more in size, so that
   it can belong to more than one; a domain needs three diseases. This is what the frailty paper does, and it cites a simulation in which leaving out
   a substantial second loading inflated the general factor and the usual fit indices did not show it. Until the first models were fitted a disease
   joined only the domain of its largest loading. That was my proposal, stricter than the paper I said we were following, and I had not pointed it out.
5. **Candidate models** (decided), all on the same diseases, fitted on the even chromosomes by DWLS: one factor;
   correlated factors; hierarchical (needs three domains); bifactor. A disease without a domain goes to that of its
   largest loading in the correlated and hierarchical models, and loads on the general factor only in the bifactor.
   Maximum likelihood is a sensitivity analysis.
6. **Refit** (decided). In the bifactor model a disease whose residual variance hits zero leaves its domains, keeps the
   general factor, and the model is refitted.
7. **Admissible** (decided): the model converges, no residual is at zero and no standardized loading exceeds 1.
   - *Completed on 16 December, before any real model was fitted (my addition, for you to confirm).* The rules did not say where.
     A model must be admissible on the even chromosomes, where it is chosen, and on the full genome, where it is frozen; fit is
     judged on the even chromosomes only. The refit of rule 6 counts a residual at zero in either. In a hierarchical model the rule
     covers the domains too: a domain that the general factor explains completely has no residual, and its loading has no finite
     value. On made-up data such a model was chosen on the even half and could not be fitted on the full genome.

**Fit** (decided and coded 16 December)

The limits are those of the Genomic SEM paper (Grotzinger et al. 2019, doi:10.1038/s41562-019-0566-x): CFI of 0.90 and
above is acceptable and 0.95 good; SRMR below 0.10 is acceptable and below 0.05 good. It warns that CFI can be low when
many correlations are near zero even if the model describes them well, and that SRMR is too high when the GWAS are small.
The frailty model reports 0.93 and 0.07. Among admissible models that meet the limits the simplest is taken, unless a
more complex one gains at least 0.01 in CFI. χ² is reported and decides nothing. If none meets them, the steps are:

- **Step 1.** The published limits: CFI ≥ 0.90 and SRMR ≤ 0.10. If met, nothing more is done.
- **Step 2.** If only CFI misses, it is recomputed with both χ² divided by their expected inflation,
  (blocks − 1) / (blocks − entries − 2), and must reach 0.90. The error matrix is estimated from about 1,000 blocks of the
  genome for 300 to 950 distinct entries, which inflates every χ². The formula is published (Hartlap et al. 2007,
  doi:10.1051/0004-6361:20066170) and corrections of the kind exist for structural equation models (Bentler and Yuan
  1999, doi:10.1207/s15327906mb340203). Using it here is my addition: I have not seen it in a Genomic SEM paper. Both
  values are reported.
- **Step 3.** If that misses too, one retry with entry at h² Z ≥ 6 and every other rule the same.
- **Step 4.** If that fails, there is no model. The genetic correlations are reported, with the finding that these diseases
  do not fit a shared-factor model, and no factor GWAS is run.

**After the choice**

- **Freeze.** The chosen model, whatever its type, is refitted on the full-genome matrix and its
  specification saved (`model_spec.rds`, `model_locked_full.rds`) before the factor GWAS.
- **Consistency checks, not replications** (`R/04b_refits.R`, `scripts/refit_checks.R`). The frozen model refitted in FinnGen
  alone and in MVP alone, which share participants with discovery. Not in All of Us alone: too few of its GWAS are strong enough
  (decision 31).
- **Sensitivity analyses.** The frozen model refitted with close phenotype matches only (0.8 or more); with FinnGen's published
  FinnGen–MVP column in place of our two for the diseases FinnGen paired; with MVP variants at imputation r² of at least 0.9; by
  maximum likelihood; without the six one-sex diseases; and without the five contested diseases of decision 31.
- **Replication, in UK Biobank only, after the freeze.** The frozen model refitted to our own UK Biobank GWAS (section
  2.2): fit, the correlation of loadings with discovery, `localSRMD`. Every frozen factor is reported,
  whatever this shows.
- **No discriminant check** (dropped 15 December).

**What happened** (16 December)

| Time | Rules | Best candidate on the even chromosomes | Outcome |
|---|---|---|---|
| 15:16 | As fixed before the start, 43 diseases; entry at h² Z ≥ 4 | Bifactor of 20 diseases: CFI 0.849 (0.855 corrected for noise), SRMR 0.086 | CFI misses |
| 15:16 | The one retry, entry at h² Z ≥ 6 | Bifactor of 18 diseases: CFI 0.821 (0.825), SRMR 0.074 | CFI misses; nothing locked, no factor GWAS |
| 15:55 | Decision 32: 42 diseases, several domains allowed; entry at h² Z ≥ 4 | Bifactor of 19 diseases: CFI 0.882 (0.887), SRMR 0.077. All four candidates are now admissible | CFI misses |
| 15:55 | The one retry, entry at h² Z ≥ 6 | Bifactor of 17 diseases: CFI 0.850 (0.853), SRMR 0.073 | CFI misses; back to you |

A refit written separately from the pipeline gives the same numbers, and the genetic correlations show the patterns known from the
literature, so neither the code nor a data file explains it. I then explored on the odd chromosomes only, which the even ones can still test
(`scripts/explore_misfit.R`, `checks/misfit_odd_half.md`). The first bifactor falls short there too (0.865), so the misfit is
structure and not chance. Intestinal obstruction and pressure ulcer each account for 12% of it. No alternative reached 0.90 there; the best was every
loading of 0.30 or more kept, without the five contested diseases (0.896, SRMR 0.059). The published procedure in full, with domains that correlate
with each other, has no valid solution on our data. Decision 32 followed.

*After the second run* (`scripts/explore_variations.R`, `checks/variations_odd_half.txt`; odd chromosomes only). The model just tested reaches 0.894 there. A
loading cut-off of 0.25 gives 0.896, leaving out intestinal obstruction 0.896, and both together 0.893. Letting the domains correlate has no valid solution, or
one with a loading above 1. So no variation I tried gives a valid model at 0.90, and the threshold is what is left to decide. My
proposal, made before the second run: accept a model with CFI of at least 0.85 and SRMR of at most 0.08, and report that 0.90 was the limit set first and was missed. Decision 33 followed.

*What the Genomic SEM authors say about the limits.* CFI of 0.90 and SRMR of 0.10 are their "acceptable" level; they advise weighing the indices
together, and warn that CFI can be low when many correlations are near zero (Grotzinger et al. 2019). In the same paper a model with CFI 0.848 and SRMR 0.212
is called adequate, one with 0.893 and 0.109 good, and both went on to a factor GWAS. The frailty paper calls 0.89 and 0.07 a good fit. The externalizing GWAS
(Karlsson Linnér et al. 2021, doi:10.1038/s41593-021-00908-3) preregistered CFI above 0.9 and SRMR below 0.08; every model of its 11 traits failed, and it kept the
limits and cut the traits to the seven that loaded at least 0.50 on one factor (0.957, 0.079).

**What the rules do on data whose structure we know** (simulation, with one domain per disease, the rule until decision 32; no real genetic data; `scripts/sim_disease_number.R`).
The 44 candidates of that morning have their real sample sizes. Heritabilities (median 5%) and loadings are assumed, so the numbers
compare rules; they do not predict our result.

*The rules above, and two other ways of treating diseases that share little* (`checks/sim_weak_diseases.tsv`; 24 runs
each). In the first truth there is a general factor that three diseases in ten barely share; in the second there is none,
only separate groups. A run passes if an admissible nested model meets the limits by the step named.

| Truth | Diseases that share little | Enter / in the model | CFI, usual / corrected | SRMR | Pass at step 1 | By step 2 | By step 3 | Passes and looks general |
|---|---|---|---|---|---|---|---|---|
| A general factor | Remove those with mean rg ≤ 0.10 (our rule) | 32 / 24 | 0.88 / 0.93 | 0.07 | 33% | 75% | 92% | 92% |
| A general factor | Remove those loading below 0.30 on one factor | 32 / 22 | 0.89 / 0.93 | 0.07 | 42% | 79% | 92% | 92% |
| A general factor | Keep all | 32 / 32 | 0.75 / 0.88 | 0.07 | 0% | 38% | 58% | 12% |
| No general factor | Remove those with mean rg ≤ 0.10 (our rule) | 32 / 3 | 0.97 / 0.98 | 0.05 | 4% | 4% | 8% | 8% |
| No general factor | Remove those loading below 0.30 on one factor | 32 / 7 | 1.00 / 1.00 | 0.06 | 79% | 79% | 83% | 75% |
| No general factor | Keep all | 32 / 32 | 0.78 / 0.87 | 0.08 | 4% | 33% | 42% | 0% |

Enter, in the model, CFI and SRMR are medians at h² Z ≥ 4; CFI and SRMR are over runs with at least six diseases left (4 of
24 in the fourth row, 20 in the fifth). "Looks general" means that at least three quarters of the diseases load 0.30 or
more on the general factor: right in the first truth, a false finding in the second. With every disease kept, three in
ten barely load by design, so few runs can reach it.

*Is 40 or more diseases too many?* (`checks/sim_disease_number.tsv`; 24 runs each, 16 for the well-powered sets). Each
cell gives two values, for weaker and stronger loadings, or one where they agree: medians over runs, or the share of runs.

| | 20, all well powered | 43, all well powered | Our 44, no heritability cut | Ours, h² Z ≥ 4 | Ours, h² Z ≥ 6 |
|---|---|---|---|---|---|
| Diseases in the model | 20 | 43 | 42 | 32 / 33 | 28 / 29 |
| Typical error of a genetic correlation | 0.04 | 0.04 | 0.21 / 0.22 | 0.08 / 0.09 | 0.06 / 0.07 |
| Domain memberships recovered, our rules | 88% / 71% | 100% | 73% | 82% / 87% | 83% / 87% |
| The same, the earlier rule | 47% / 0% | 100% | 0% | 0% | 59% / 0% |
| CFI of the exactly right model, usual | 0.85 / 0.93 | 0.76 / 0.92 | 0.79 / 0.88 | 0.89 / 0.94 | 0.92 / 0.96 |
| The same, corrected | 0.94 / 0.98 | 0.98 / 1.00 | 1.00 | 0.99 / 1.00 | 0.98 / 1.00 |
| Runs in which our model passes the usual limits | 12% / 69% | 0% / 69% | 0% / 12% | 12% / 79% | 33% / 83% |
| The same, CFI corrected | 81% / 94% | 69% / 94% | 79% / 100% | 83% / 100% | 92% / 100% |
| Runs in which one factor, the wrong model, passes with CFI corrected | 6% | 6% / 19% | 0% / 29% | 0% / 4% | 0% |

1. **The number is not the problem.** With 43 well-powered diseases at least 89% of the memberships are found in every
   run. With 20 the domains are small and more are missed.
2. **Weak diseases are, and nesting does not cure them.** Without a heritability cut the typical error of a genetic
   correlation is 0.21; with Z ≥ 4 it is 0.08. A stricter cut finds no more of the structure and costs about four
   diseases, but the model then fits more often, hence step 3.
3. **The earlier rule for counting factors would have missed the structure.** Parallel analysis with a 95th-percentile bar
   finds one factor at our power: no domain is formed in 37 of 48 runs at Z ≥ 4.
4. **The published limits can reject the right model:** at Z ≥ 4 in 17 of 24 runs with the weaker loadings and 3 of 24 with
   the stronger, never because of SRMR; hence step 2. SRMR alone does not tell the models apart: one factor passes 0.10 in
   every run.
5. **The correction is less reliable when almost every candidate is in the model.** With 42 or 43 diseases, one factor, the
   wrong model, passes the corrected limit in up to 29% of runs: the blocks of the genome then barely outnumber the
   entries of the matrix. With about 32, at Z ≥ 4, it passes in 0 to 4%.

What this cannot show: whether the real data have such a structure. It says only that these rules would find it.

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
   statistics correlate above 0.999 and Q<sub>SNP</sub> p-values agree on which SNPs pass 5 × 10<sup>−8</sup> (a SNP whose two
   p-values are within 10% of each other may fall on either side). Coded in `R/08a_fast_gwas.R` on 16 December; in tests it
   matches `userGWAS` for all four model types.
3. Otherwise fall back to `userGWAS` on HM3 SNPs first (enough for LDSC and scores), then the rest.

The per-SNP smoothing that `userGWAS` does when the SNP-augmented covariance matrix is not positive definite is reproduced for the SNPs
that need it (one of 7.2 million).

**What the check found (16 December, 17:12).** On 21,995 SNPs of the locked model the closed form came close (slopes 1.002 to 1.016, Z
statistics correlated at 0.9998 or above), but for the four domains 3 to 8 SNPs fell on the other side of the Q<sub>SNP</sub> line, so it failed
and nothing more ran. The cause: a SNP also adds a little to the covariances between the diseases. `userGWAS` counts that and the closed form did not, which
makes no difference when the model fits perfectly, as in the earlier tests. A few Newton steps from the closed form now add it. On the same SNPs the slopes become 1.0000 and
the Q<sub>SNP</sub> hits are the same for every factor, and in made-up data the result is never a worse solution than that of `userGWAS`, which stops at a loose
tolerance. The criteria above are unchanged, and the check is repeated on a new random draw.

**Heterogeneity in the domains (16 December, after the factor GWAS; my proposal, decided at 20:43: decision 34).** The plan was to drop from each factor the SNPs that
fail that factor's own Q<sub>SNP</sub>. In a bifactor model this misses something. A SNP that acts on one disease pushes the general factor, and to cancel that in the diseases it does not
affect, the model pushes the other domains the opposite way. A domain's own Q<sub>SNP</sub> looks only at its own diseases, where the cancelling works, so nothing shows. *SLC2A9*, whose lead variant is at Z = 51 for gout and
below 4 for every other disease, came out as a Smoking-related locus (Z = −13) with no heterogeneity. The general factor's Q<sub>SNP</sub> covers all 19 diseases and does show it. So a domain also loses the SNPs that are heterogeneous for the
general factor, with their LD partners. This can only remove loci. Both counts are kept.

**The general factor's GWAS does not measure the general factor well (16 December, 20:30, found in reviewing the loci; my proposal, decided at 20:43: decision 39).** The factor GWAS
estimates a variant's effects on all five factors at once, as the Genomic SEM tutorial does. That tells the general factor apart from the domains mainly by the diseases that belong to
no domain. In the frailty paper these are half of the traits; here they are two of 19, colorectal polyps and kidney cancer, and polyps has by far the larger sample.

| The general factor's GWAS | All factors at once (as run) | General factor alone (trial) |
|---|---|---|
| Genetic correlation with the factor the model describes (at most 0.88 for any weights) | 0.68 | 0.82 |
| Share of its genetic signal from the general factor / the domains / single diseases | 43 / 0 / 57% | 68 / 20 / 12% |
| Largest single disease | colorectal polyps, 21% | type 2 diabetes, 4% |
| Mean gap between its LD-score correlation with a disease and that disease's loading | 0.15 | 0.08 |
| Correlation with the four domains' GWAS (0 in the model) | −0.37 to −0.51 | −0.03 to 0.22 |
| Effective sample size | 9,532 | 39,086 |
| Loci / without heterogeneity | 76 / 26 | 335 / 194 |
| Of those, *P* < 0.05 / < 5 × 10<sup>−8</sup> whichever disease is left out | 24 / 0 | 194 / 74 |

As run, it has a correlation of 0.32 with ischaemic heart disease (loading 0.57) and −0.06 with prostate enlargement (loading 0.20); every disease is in `checks/general_factor_readings.tsv`.
The trial has a weakness too: it leans towards the diseases with the largest GWAS (ischaemic heart disease 0.77 against a loading of 0.57, type 2 diabetes 0.73 against 0.47). Maximum likelihood with the
general factor alone comes closer to the modelled factor (0.88) but with a standard error 1.4 times as large, and it would be a second estimator to explain. The choice rests on the first five rows, which do not depend on
how many loci come out. The domains stay as they are: they need the general factor in the same regression, and of four other ways to estimate them none was better on every check.

**How it is run (decision 39).** Both fits come from the same frozen model and the same variants: all five factors at once, as before, and the general factor alone. The general
factor's GWAS and its *Q*<sub>SNP</sub> come from the second; the domains', from the first. The first fit's *Q*<sub>SNP</sub> over all 19 diseases is kept for every variant and clears the
domains (decision 34), so their results do not change. The second fit has its own check against `userGWAS`, with only the general factor regressed on the variant, on the same
20,000 random variants and its own 2,000 strongest, by the criteria above.

### 5.5 What changes downstream because discovery is not UKB

- **Build.** FinnGen is GRCh38. It is lifted to GRCh37 at the munge stage (existing function), so every
  downstream reference stays as it is.
- **Alleles and frequencies.** Taken from the discovery data, not from Pan-UKB.
- **Clumping and Q<sub>SNP</sub> partners.** 1000 Genomes Europeans, as now.
- **Fine-mapping.** UKB in-sample LD is not valid for a GWAS of FinnGen, MVP and All of Us. SuSiE is run only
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
unrelated set, split once into 20% for any tuning and 80% for testing; and the South Asian (8,764) and Black
(7,033) samples.

**Structure, from GWAS.** Section 5.3.

**Scores against outcomes**, all from fields already in our extract:

| Outcome | Model | Purpose |
|---|---|---|
| Each indicator disease, defined by the FinnGen phenotype's ICD-10 list (section 2.2) | Logistic and Cox | Does a factor score predict its own diseases, and how does it compare with the single-disease score built from the same discovery data? |
| ARD diseases that were not indicators | Logistic | Does the general factor predict age-related disease it was never fitted to? This is the strongest test of a general liability |
| Number of GBD ARD causes (the phenotype built for the GWAS project) | Negative binomial | Primary outcome |
| New causes after the baseline visit | Negative binomial, Cox | Prediction, not description |
| All-cause mortality | Cox | |
| Injuries (chapter S); non-age-related diseases | Same | Negative controls |

Primary analysis (LDpred2-auto confirmed 15 December): factor score from LDpred2-auto, which needs no tuning, against the count of GBD
causes in the European test set, adjusted for age, age², sex and 10 principal components (the genotyping array is not in the extract; section 9.5).
A sensitivity analysis adjusts for hospital contact.

## 7. Risks and open questions

- **FinnGen's controls.** Without the correction, a domain factor built from FinnGen-only indicators that
  share an exclusion set (osteoarthritis with gout; the cancers) is reported with that caveat.
- **MVP coverage.** Four of the 41 diseases have no MVP phenotype, dementia and upper digestive disease among them, and MVP
  is about 90% men.
- **Two MVP analyses.** The main analysis uses MVP's published run throughout. FinnGen's ready-made column,
  kept for the sensitivity analysis, is built on the earlier run, so that comparison differs in MVP version as
  well as in ancestry mix.
- **Sex-specific diseases.** Six indicators are limited to one sex (section 2.4). Their correlations with the
  other indicators are estimated across sexes, and neither sex has enough of them for a factor of its own.
- **All of Us.** Its phenotypes come from the health records of a volunteer cohort, and 10 of the 40 matches are partial.
- **Structure that follows the data source.** The cohorts differ in how a case and a control are defined,
  in sex mix (MVP is about 90% men) and in LD (Finnish against United States European), and each disease
  draws on them in different proportions. Diseases that lean on the same cohort share its peculiarities,
  which a factor model can mistake for shared genetics. The checks are the model refitted in FinnGen
  alone and in MVP alone, the comparison of factor membership with cohort mix, and replication in UK Biobank. You accepted
  this as a limitation on 15 December.
- **No discriminant check** (dropped 15 December). Without non-age-related diseases in the model, nothing in
  the genetic model tests whether the general factor is about ageing rather than health-care contact or
  general disease liability. That rests on the candidates' external definition and on the evaluation's
  negative controls (injuries).
- **People in both MVP and All of Us.** Both recruit in the United States, and I believe the Veterans
  Affairs system also enrols for All of Us (from memory, not checked). The meta-analysis treats cohorts as
  independent, so shared participants would make standard errors slightly too small. LD-score regression
  absorbs most of that in its intercept, and I cannot measure the overlap from summary statistics.
- **Our own pairings.** The All of Us matches and 12 of the MVP ones are ours, not FinnGen's. The measure is FinnGen's; the
  bar is lower, because theirs needs participant data (section 2.2). Every overlap is reported, and each pairing is
  tested by the genetic correlation between cohorts.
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
| The whole chain, from the cohorts' files to the factor GWAS, returns a known answer: made-up GWAS of 13 diseases in three cohorts, real variants and LD scores; the right model, domains and diseases, loadings within 0.02, and a fast factor GWAS that matches `userGWAS` | `scripts/check_pipeline_known_answer.R`; `checks/pipeline_known_answer.log` (16 Dec) |
| How many diseases the model can carry; what the factor and fit rules do | `scripts/sim_disease_number.R`; `checks/sim_disease_number.tsv` and `checks/sim_weak_diseases.tsv` (16 Dec). Simulated data |
| How a published nested Genomic SEM of 30 traits was built | Foote et al. 2025, doi:10.1038/s41588-025-02269-0, full text (PubMed Central) read 16 Dec |
| How All of Us made its GWAS: phenotypes, case definition, software, covariates, quality control | Lu et al. 2026, medRxiv doi:10.64898/2026.05.08.26350964: supplement read at source on 16 Dec, main text through a delegated reading |
| Which phecodeX version All of Us used | Its code list (`refs/allofus/meta_phenos.txt`) against the 1.0 and 1.1 files of `github.com/PheWAS/PhecodeXVocabulary` (16 Dec): one code found only in 1.0, none found only in 1.1 |
| Our matching rule against FinnGen's published pairs; codes added, left out and shared; matches at US code frequencies | `scripts/check_mapping.py`; `checks/mapping_*.tsv` (16 Dec) |
| How MVP defined cases | dbGaP README in `refs/`: two or more codes, given for the earlier run; its list of what changed in the published run does not mention the case definition. Verma et al. 2024 (doi:10.1126/science.adj1182) gives no code count in its main text |
| All of Us download rules | Search-engine summaries of its support articles; the site refuses automated readers |
| phecodeX maps | `github.com/PheWAS/PhecodeX`, downloaded 8 Dec into `refs/phecodeX/`, with the copy of the map that the PheTK package ships |
| MVP's two analyses, and which one FinnGen used | dbGaP README (`refs/mvp_gwphewas_README_20240719.txt`); sample sizes in the HARE and GIA gout files against `refs/FinnGen_R12_MVP_UKBB_mapping.tsv` |
| Our MVP processing reproduces FinnGen's | `scripts/mvp_align.R --validate` on gout with the HARE file |
| The two MVP analyses agree | `scripts/mvp_compare_releases.R` on COPD |
| Sex-specific diseases | FinnGen's sex flag for each endpoint; the share of women among UKB carriers of each unit's codes; MVP's counts table; FinnGen's manifest for other single-sex endpoints |
| MVP files inside dbGaP's archives | Tables of contents in `refs/mvp_toc_GIA/` and `refs/mvp_toc_HARE/`; each file's tar header read before download; size and gzip test after (`data/mvp/fetch_mvp.log`) |
| Sample-size floor | LDSC wiki FAQ, re-read 15 Dec: "As a rule of thumb, LD Score regression tends to yield very noisy results when applied to datasets with fewer than ~5k samples" |
| Our meta-analysis code reproduces FinnGen's published meta-analysis from its inputs (type 2 diabetes, 11,031,264 variants; effect r 0.9999987, median ratio of standard errors 1.00000) | `scripts/check_meta_known_answer.R`; `checks/meta_reproduces_finngen_T2D.log`, 16 Dec |
| Our MVP processing reproduces FinnGen's MVP columns (gout, 8,514,512 variants; effect r 0.999999, slope 1.00000) | `scripts/mvp_align.R --validate`; `checks/mvp_align_reproduces_finngen_gout.log`, 16 Dec |
| A pair we made points the same way in both cohorts (BPH, COPD: same sign at 98.3% and 93.5% of FinnGen-significant variants) | Run interactively on 9 Dec; script not saved |
| All 90 aligned MVP and All of Us files sit on FinnGen's variants. At FinnGen's lead regions (3,417 comparisons) 89.4% of effects point the same way (MVP 91.8%, All of Us 87.2%), and 15 point the other way with *P* < 0.05 | `checks/aligned_files.tsv` (16 Dec) |
| MVP's published standard errors | None published: the dbGaP files hold odds ratio, 95% CI and P value to four significant digits (header of `Phe_053.EUR.GIA`; README) |
| Entry, near-duplicate, factor and refit code; UK Biobank guard (16 Dec) | `tests/testthat/test-model-choice.R` and `test-no-ukb-discovery.R`; on a simulated structure the EFA and CFA stages recover it and lock the right model. Full suite: 220 tests, 791 checks, 3 failures in two tests that also failed before this analysis began |
| χ² inflation from an estimated sampling covariance | GenomicSEM 0.0.5 source (`usermodel` χ² = residuals × V⁻¹ × residuals; `ldsc` blocks = (k+1)(k+2)/2+1 above 18 traits); simulation 15 Dec: 3.0-fold (LDSC on 49, model on 43), 1.8-fold (model on 35), 6- to 8-fold (LDSC on the model's traits only) |
| The 17 causes of the list without an ICD-10 list | `GWAS/codelist/unmappable_causes_bothsex.csv`; list criteria (q < 0.05, trend in ≥ 95% of countries) from `causes_bothsex.csv` |
| The downloaded FinnGen files | `data/logs/verify.tsv`: gzip test, row count and column count of the 58 fetched on 8 December, 36 of them in use; the 12 of 16 December were checked the same way |
| FinnGen pairing rules and tables | `refs/README_mvp_ukbb.txt`, `refs/FinnGen_R12_MVP_UKBB_mapping.tsv`, `refs/finngen_R12_meta_analysis_mapping_with_definitions.tsv` |
| FinnGen endpoint and control definitions | DF12 and DF13 files from finngen.fi/en/researchers/clinical-endpoints, in `refs/` |
| Release 13: same participants, +5.7% cases | `refs/finngen_R13_manifest.tsv` against `refs/finngen_R12_manifest.tsv`, 589 endpoints with ≥ 5,000 cases |
| MVP access, counts, case definition, withheld phecodes | dbGaP `phs002453/analyses` listing, README and data dictionary (`refs/mvp_gwphewas_GIA_counts_20240719.tsv`); NCBI Insights notice of 22 Jul 2024 |
| GenomicSEM guidance | `GSEM/reference/nihms-1522525.pdf`; wiki pages 2, 2.1, 3, 5, 8 |
| `paLDSC` and `localSRMD` available | Installed GenomicSEM 0.0.5 |
| Disk | `df` on 8 Dec 2026 |

Not verified, to check in phase 0: the REGENIE version and covariates of FinnGen release 12; and whether
the Phecode Map 1.2 copy I took from the PheWAS R package matches the one on `phewascatalog.org`, which
refused automated download.

**Files in this folder**

| Path | Content |
|---|---|
| `PLAN.md` | This plan |
| `methods.md`, `results.md` | The analysis as it now stands, in the form of a paper's Methods and Results |
| `map_draft/gbd_causes.tsv`, `map_draft/indicator_list.tsv` | GBD's 285 causes with their age trend; the 63 diseases the rule leaves, each with its phenotype or the reason it has none |
| `scripts/build_indicator_list.py`, `scripts/code_sets.py` | The rule; the code lists and the overlap measure |
| `code/` | Git worktree of the GSEM repository on branch `fin-first` |
| `scripts/fetch_slim.sh`, `scripts/fetch_all.sh` | Stream and slim one FinnGen file; loop over `data/manifest.tsv` |
| `data/manifest.tsv`, `data/slim/`, `data/logs/verify.tsv` | The FinnGen downloads: list of diseases, slimmed files, checks |
| `data/dropped_20261209/` | FinnGen and MVP files of the 16 diseases dropped on 9 December (16 GB), set aside |
| `scripts/match_cohorts.py`, `map_draft/candidate_cohorts.tsv` | MVP and All of Us partners; every disease's cohorts and sample sizes |
| `scripts/aou_align.R`, `scripts/run_meta.R`, `code/R/01a_meta.R` | All of Us on FinnGen's variants; the meta-analysis (not run) |
| `code/nonukb/checks/` | Logs of the known-answer checks |
| `scripts/fetch_mvp.py`, `data/mvp/` | Fetches single MVP files out of dbGaP's archives; the files |
| `scripts/mvp_align.R`, `data/mvp_aligned/` | Puts an MVP file on FinnGen's variants as FinnGen did; validation mode; the aligned files |
| `aou/allofus_request.md`, `aou/allofus_request_codes.txt` | The request of 16 December, twelve codes (delivered) |
| `mapping.md`, `scripts/check_mapping.py`, `checks/mapping_*.tsv` | The mapping record: maps, guidance, judgements; its checks |
| `scripts/sim_disease_number.R`, `checks/sim_disease_number.tsv`, `checks/sim_weak_diseases.tsv` | The simulation of section 5.3 and its two tables |
| `map_draft/match_ranked.tsv` | The four best-ranked MVP and All of Us codes for each disease, scored on both code lists |
| `map_draft/review_suggestions.tsv`, `map_draft/review_decisions.tsv` | My suggestion for each match, with the reason; your answers from the review page (16 December) |
| `checks/aligned_files.tsv` | Checks of every aligned MVP and All of Us file |
| `scripts/pilot_published_meta.R` | The comparison of section 3.3 |
| `scripts/pilot_cross_cohort_rg.R` | The pilot of section 3.4 |
| `scripts/sim_control_exclusion.R`, `scripts/pilot_control_correction.R`, `scripts/pilot_pooling.R` | Simulation and real-data pilots of section 3.5 |
| `scripts/check_fast_factor_gwas.R` | The check of section 5.4 |
| `refs/` | Public definition and mapping tables used above; phecodeX maps in `refs/phecodeX/` |
| `pilot/` | Pilot extracts (HM3 SNPs), LDSC outputs and logs |

## 9. Next: post-GWAS analyses and benchmarking, again for the new model

**What you asked (16 December, 21:44 to about 21:52).**
1. Keep the factor GWAS as run. The methods say in two sentences what the direct solution is, and why Genomic SEM's own analytic option was not used (decision 40).
2. Find every post-GWAS analysis done for the 2026 UK Biobank ARD-GSEM, and plan to run them again for the new model.
3. More important: the benchmarking of our scores against other scores (mvAge and others). Find it (probably in `/mnt/sdg/robert/ardmr/GSEM`), mark that model's results stale, and redo it here (decision 41).
4. Old results stay where they are, marked stale; nothing is moved out of `GSEM`. Fresh results go in this folder.
5. Write it up as a plan first.

**What still holds.**
- Nothing of the old model's results, thresholds, factors or files enters this analysis. Its folders are read for one purpose, now allowed: to list what was done and how, so that it can be run again. No number is carried over.
- UK Biobank individual-level data are not touched until the model and the score weights are frozen. The score weights come from the new factor GWAS; the benchmarking, which needs UK Biobank participants, comes after the freeze.
- Scores trained in UK Biobank (mvAge, lifespan, healthspan, mvARD) share participants with it (section 5.5). The design of the benchmarking has to deal with that (step 4).
- At most 30 cores; temporary files on `/mnt/sdg`; long jobs detached, from committed code.

**Steps.** Ticked here as they are done, with the commit.

| # | Step | What it produces | Status |
|---|---|---|---|
| 1 | Methods: the direct solution, and why not Genomic SEM's analytic option | `methods.md` (Factor GWAS); `checks/analytic_option_comparison.tsv` | Done |
| 2 | Inventory of the old work, read-only: every post-GWAS analysis and the benchmarking, in `GSEM` and wherever else they ran (`results/`, `ARD-Mendelian-Randomization`): code, settings, write-ups, outputs | Section 9.1: one row per analysis, with what it did, its inputs and where its code and outputs are | Done |
| 3 | Mark stale in place: a `STALE.md` note in each folder of the old model's results and write-ups; the memory notes marked. This analysis's own superseded outputs (`first_run`, `second_run`, `gwas_first_attempt_1733`, `gwas_all_at_once_20261216`) go into `output/bothsex_meta/stale/`, with a note | The folders marked, listed in section 9.1 | Done 21:55 (notes in `GSEM/output`, `GSEM/docs`, `results/mr_phewas/0-Ageing-GWAS`; `output/bothsex_meta/stale/`) |
| 4 | Rerun plan: for each analysis, keep, adapt or drop for the new model, and why; inputs that change (LD panels, fine-mapping, UK Biobank use); order and time; decisions for you, marked as proposals | Section 9.2; decisions P1 to P5 | Done; P1 to P5 open |
| 5 | Run: (a) the post-GWAS stages now running (VCF, factor LD-score regression, MAGMA, partitioned heritability, TWAS), then the others kept in step 4; (b) score weights; (c) freeze; (d) UK Biobank replication and benchmarking | Outputs in this folder; `methods.md` and `results.md` kept current | (a) restarted 22:37 after the strand fix (commit f30cf6b); release files, score weights for the factors and the seven comparators, then single-cell enrichment queued behind it in that order (17 December, 01:46, commit dc2b2fd) |

**Running now.** `run_discovery.sh gwas loci postgwas`, started at 20:57 from commit 57614b4: the factor GWAS with the general factor alone (decision 39) and its check against `userGWAS`, then loci, then VCF, factor LD-score regression, MAGMA, partitioned heritability and TWAS.

### 9.1 Inventory of the old work (step 2, done 16 December, 22:05)

Read from my notes of the old build, `GSEM/docs/methods.md` (design only) and folder listings; no result was read or carried
over. Everything ran in `/mnt/sdg/robert/ardmr/GSEM` (branch `postgwas-build`), outputs in `GSEM/output/bothsex/<stage>/`, on
three factors of the UK Biobank model. The comparator runs finished on 10 December. Outside `GSEM` one analysis reads its
outputs: the ageing-outcome analysis of the MR project (`ageing_outcomes.tsv`). `GSEM-finn-ukb-mvp` holds only a readme.

| # | Analysis | What it did | Code (same in this repository) | Status for the new model |
|---|---|---|---|---|
| 1 | Heterogeneity filter | *Q*<sub>SNP</sub> hits and their LD partners removed | `R/13_qc_filters.R` | Redone in the run of 20:57 (decisions 34, 39) |
| 2 | Loci and annotation | Clumping; Ensembl VEP | `R/16_loci.R`, `R/18_annotate.R` | Run of 20:57 |
| 3 | Release files | GWAS-VCF per factor | `R/09_write_vcf.R`, `R/14_split_vcf.R` | VCF in the run of 20:57; splitting to add |
| 4 | MR instruments | Instruments per factor in the MR project's format | `R/17_mr_export.R` | To run |
| 5 | Factor LD-score regression | Intercepts, heritability, genetic correlations between factors and with the diseases | `R/12_factor_ldsc.R` | Run of 20:57 |
| 6 | Partitioned heritability | Tissue annotations from GTEx | `R/26_sldsc.R` | Run of 20:57 |
| 7 | Gene and gene-set analysis | MAGMA: genes, gene sets, tissues | `R/25_magma.R` | Run of 20:57 |
| 8 | TWAS | FUSION, GTEx v8 weights, 49 tissues | `R/27_twas.R` | Run of 20:57 |
| 9 | Single-cell enrichment | scDRS and MAGMA, 177 cell types | `R/28_scdrs.R` | To run |
| 10 | Fine-mapping and conditional analysis | SuSiE and GCTA-COJO with LD from the UK Biobank genotypes, which were the discovery sample | `R/19_ld_panel.R`, `R/20_finemap.R`, `R/21_cojo.R` | Decision P1: there is no in-sample LD for our discovery |
| 11 | QTL lookup and colocalisation | eQTL Catalogue, eQTLGen, UKB-PPP protein QTLs (Synapse token); ABF and SuSiE-coloc on credible sets | `R/22_qtl_lookup.R`, `R/23_coloc.R` | Follows P1; UKB-PPP is decision P2 |
| 12 | Gene prioritisation | Combines 7, 8, 10 and 11 | `R/24_gene_priority.R` | After 10 and 11 |
| 13 | Score weights | C+T, PRS-CS, LDpred2-auto, SBayesRC, with the published LD panels | `R/29_prs.R` | To run on the new factors, then the freeze |
| 14 | Comparator weights (the benchmark) | The same four methods for seven published scores: mvAge, parental lifespan, longevity beyond the 90th and 99th percentiles, healthspan, GrimAge acceleration, mvARD | `R/29_prs_external.R`; inputs in `GSEM/extdata` | Decision P3 |
| 15 | Evaluation and benchmarking | UK Biobank South Asian (8,764) and Black (7,033) participants: count of indicator diagnoses (negative binomial), cause count, death, injuries; FinnGen summary-level check | `R/31_prs_eval*.R` | After the freeze, by section 6 (decision P4). The FinnGen check is dropped: FinnGen is discovery data (decision 19) |
| 16 | Figures and summaries | Nature-format figures; factor summary | `R/30_postgwas_plots.R`, `R/32_figures*.R`, `R/11_factor_summary.R` | New report scripts: `R/32_*` names the old factors |
| 17 | Write-ups | `GSEM/docs/methods.md`, `results.md`, `legends/` | | Stale; ours are in `nonukb/` |
| 18 | One-sex models and their comparison | `GSEM/output/male`, `female`, `comparison` | | Stale; not redone (decision 13 keeps one-sex diseases as indicators) |
| 19 | Ageing-outcome MR and genetic correlations with ageing GWAS (MR project) | `results/mr_phewas/0-Ageing-GWAS`: the ARD factor as an outcome, and its correlations with mvAge, lifespan and others | `ARD-Mendelian-Randomization` | Its ARD rows are stale; decision P5 |

### 9.2 Rerun plan (step 4)

**Order.** Each phase starts when the one before has passed its checks; all outputs go to this folder.

| Phase | What | Needs | Time on our 30 cores | UK Biobank data |
|---|---|---|---|---|
| A | Factor GWAS, loci, VCF, factor LD-score regression, MAGMA, partitioned heritability, TWAS (rows 1–3, 5–8) | Running since 20:57 | This evening and night | None |
| B | Splitting the VCF, MR instruments, scDRS (rows 3, 4, 9); handover of the general factor's GWAS to the MR session (section 9.3) | A | About a day (scDRS is the long one) | None |
| C | Score weights for the five factors, four methods (row 13); comparator weights (row 14) | A; P3 | 2 to 3 days, the comparators in parallel | None (published LD panels only) |
| D | **Freeze**: checksums of the model, the factor GWAS and every score weight, committed before any UK Biobank participant is read | C | Minutes | None |
| E | UK Biobank: replication GWAS of the 19 diseases and refit of the frozen model (decision 29); evaluation and benchmarking (row 15) | D; P4 | 2 to 3 days | Yes, from here on |
| F | Fine-mapping, QTL colocalisation and gene prioritisation, as decided in P1 and P2 (rows 10–12); figures; write-ups | E for anything that uses UK Biobank genotypes | 1 to 2 days | Only if P1 says so |

**Decisions for you (my proposals).**
- **P1, fine-mapping.** SuSiE and COJO need LD from the people in the GWAS. For a meta-analysis of FinnGen, MVP and All of Us no
  such panel exists, and UK Biobank genotypes may not be read before the freeze. Proposal: report the clumped loci now, and after
  the freeze fine-map with UK Biobank Europeans as an out-of-sample reference, keeping only regions that pass SuSiE's check for LD
  mismatch. Simpler alternative: no fine-mapping, with colocalisation done per locus (ABF needs no LD).
- **P2, UKB-PPP protein QTLs.** They are UK Biobank summary statistics. They choose nothing in the model, but the hold-out rule
  allows UK Biobank only for replication. Proposal: use them after the freeze; until then, expression QTLs only. They also need your
  Synapse token again.
- **P3, comparator weights.** They do not depend on any ARD model, but they are files of the old run, which this analysis does not
  reuse. Proposal: recompute them here with the committed code (about two days, alongside phase C).
- **P4, who is compared where.** Our scores can now be tested in UK Biobank Europeans too, since discovery left them out. A comparator
  whose GWAS included UK Biobank (to be checked for each; probably mvAge, lifespan, healthspan and mvARD) would be scored on people it
  was trained on, so it is compared with ours only in the South Asian and Black participants. A comparator free of UK Biobank is
  compared in all three groups.
- **P5, the ageing-outcome MR.** Its ARD rows need the new general factor. Proposal: the genetic correlations go in phase B here; the
  MR itself is rerun in the MR project once phase A is final, with its outputs archived first, as you asked on 9 December.

**Marking stale (step 3).** `STALE.md` notes go into `GSEM/output/` and `GSEM/docs/` (nothing in `GSEM` is moved, edited or committed)
and into `results/mr_phewas/0-Ageing-GWAS/` (for its ARD rows); my memory notes on the old build are marked stale. In this folder,
the superseded outputs `first_run`, `second_run`, `gwas_first_attempt_1733` and `gwas_all_at_once_20261216` move into
`output/bothsex_meta/stale/`, with a note.

### 9.3 Who does what (agreed with the MR-PheWAS session, 16 December, 22:15)

| Work | Owner | Where it writes |
|---|---|---|
| Factor GWAS, all post-GWAS analyses (rows 1–16), MR instrument export, score weights for our factors and the seven comparators, freeze, UK Biobank replication and benchmarking, fine-mapping and colocalisation, write-ups | This session | `/mnt/sdg/robert/ardmr/GSEM-fin-first-then-ukb` only |
| The ageing-outcome analysis (row 19), rerun in full: MR on 11 ageing outcomes, Tables 1–4 (Table 4 = LD-score correlations, including the general factor's with the ageing GWAS), the two Manhattans, its write-ups | MR-PheWAS session | `results/mr_phewas/0-Ageing-GWAS` only (plus a pointer line in `results/mr_phewas/methods.md`) |
| The 19-batch MR-PheWAS | Nobody | It never reads the ARD factor or the comparators, so it needs no refresh |

**Handover.** An immutable copy of the general factor's GWAS, `output/bothsex_meta/release/ARD_general_factor_GWAS_v1.tsv.gz`, with its
sha256 and a note (`READY_v1.md`): effective sample size, how the heterogeneity flags are defined for the general factor estimated alone,
and where the allele frequencies come from. It is never rewritten; a new version gets a new name and a new message. The MR session
stays paused until that message, and uses at most 8 workers and its own temporary folder.

**Done 16 December, 22:20.** `ARD_general_factor_GWAS_v1.tsv.gz` (sha256 `c86a8d1c…a6d685`; 7,168,606 variants; effective sample size 39,086)
and `READY_v1.md` are in `output/bothsex_meta/release/`, read-only. Before the handover: the domains' GWAS equal the first run's to the last digit,
the general factor equals the trial of 20:00, and the general factor alone passed its check against `userGWAS` (slope 1.0000, *Z* correlation
0.999998, identical heterogeneity calls). The MR session was told to proceed at 22:20.

**v1 withdrawn at 22:40.** The MR session found an allele-frequency inversion at rs72704264. Cause: the GRCh38 to GRCh37 lift kept GRCh38's allele
letters, and Genomic SEM matches by letter, so at 1,534 A/T and C/G variants where the builds' strands differ, effects and frequencies belonged to
the complementary allele (1,293 of those testable against 1000 Genomes were inverted; none is genome-wide significant). All 19 diseases share the
mislabel, so the model and *Q*<sub>SNP</sub> are unaffected. The heterogeneity-filter step now re-signs these variants (commit f30cf6b); the run restarted
from it at 22:37, and v2 follows its check. v1 is kept in `release/withdrawn/`, with a note.

**v2 handed over at 22:55** (`ARD_general_factor_GWAS_v2.tsv.gz`, sha256 `78984be1…b45ed`). Exactly the 1,534 variants changed (effect sign and
frequency); everything else equals v1. Against 1000 Genomes, 1,293 of them now agree and 9 still disagree; those 9 lie in duplicated stretches near
centromeres and are named in `strand_resigned_variants_v2.tsv` as unresolved. The MR session was told to proceed.

**Scope of the strand bug (checked 16 December, 23:00, when you asked whether to rerun everything).**
- The model is untouched: none of the 1,534 re-signed variants is a HapMap3 variant, the set the LD-score regression uses, and none is in its files.
  The bug did drop 811 HapMap3 variants on reversed stretches (0.07% of 1,183,744) from that regression, by the letter match.
- The factor GWAS: every disease carries the same mislabel at those variants, so their effects on each factor are exactly re-signed by the fix, and
  *P* values and heterogeneity tests do not change. A rebuild from the source files would add the variants the letter match dropped: 20,665 FinnGen
  variants on reversed stretches are not A/T or C/G, and 59 of them are in the factor GWAS. That is about 0.2% of the GWAS, near centromeres and in
  duplicated sequence, and it would reopen the locked model (811 more variants in its fit).
- Everything after the fix is recomputed from the corrected tables (restart at 22:37).
- Signs still in doubt: the 9 named variants, and at most a few of the 229 too close to 0.5 to test. Separately, A/T and C/G variants elsewhere look
  inverted against 1000 Genomes at 0.012% (110 of 931,222), against 0.003% (26 of 860,226) for variants this bug cannot touch: about 80 strand errors in
  the cohorts' own data. All 302 A/T and C/G variants that disagree with 1000 Genomes are listed in `release/palindromes_disagreeing_with_1000G_v2.tsv`;
  none is genome-wide significant. LDpred2-auto, the primary score, leaves out every A/T and C/G variant.

### 9.4 Benchmarking against other models (mapped 17 December, 01:15, at your request)

The 2026 work compared the ARD factor with other multivariable and ageing GWAS (mvAge, mvARD, healthspan, parental lifespan, longevity
beyond the 90th and 99th percentiles, GrimAge acceleration) in three ways. All three are refreshed for the new model, and each has an owner.

| Comparison | Measure | Owner | Status |
|---|---|---|---|
| Genetic correlation of the general factor with each comparator GWAS (and with the UK Biobank cause-count GWAS) | LD-score regression | MR-PheWAS session (its Table 4) | Done 17 December, 01:36, on the v2 file: `table4_genetic_correlation_pairs.csv` (55 pairs; rg, SE, z, P, intercepts), `_matrix.csv` and `table4_ldsc_h2.csv` |
| Agreement of the MR-PheWAS profiles: the 308 exposures' MR estimates on the general factor against those on each comparator | Correlation of MR estimates across outcomes | MR-PheWAS session (its Table 1) | Done in the same run: `table1_beta_correlation_pairs.csv` (55 pairs; Pearson r with 95% CI, Spearman), and the Pearson and Spearman matrices |
| Prediction of disease (count of age-related causes) and of death by polygenic scores, ours against the seven comparators, four methods each | Negative binomial and Cox regression per s.d. of score, in UK Biobank Europeans, then South Asian, then Black participants (decision 45) | This session (phase E) | Score weights queued (phase C); evaluation after the freeze |
| One summary across the three, for the paper | A single table and figure | This session (it was nobody's) | After both are done |

Both MR-PheWAS tables are in `results/mr_phewas/0-Ageing-GWAS/` and are read from there, never copied or changed. Their outcome IDs are ARD (the
general factor, v2), ARD_UKB_both, ARD_UKB_men, ARD_UKB_women, mvARD, GrimAge, healthspan, mvAge, lifespan, longevity90 and longevity99. Signs
follow each GWAS's own coding: higher is worse ageing for the first seven and better ageing for the last four. The MR P values in Table 1
are descriptive (the exposures share instruments). The general factor's own heritability there is on the effective-N scale and is not
interpreted; only its rg is.

**Table 4b (MR-PheWAS session, 17 December, done by 13:15; your request of the same message, between 12:32 and 12:45).** The same LD-score genetic correlations for the four
domains and the general factor, in two tiers: all variants (as Table 4) and heterogeneity-filtered (`pass_qfilter`), each factor against the
other four and the ten Table-4 GWAS: `table4b_genetic_correlation_pairs.csv` (120 rows, with a `tier` column), `_matrix.csv` and `table4b_ldsc_h2.csv`,
in the same folder. All-variant ARD reproduces Table 4 exactly (10 of 10 pairs). Filtering moves the general factor's correlations by at most
0.06; the domains correlate at most 0.43 in size with the ten ageing GWAS (Cardio-Renal-Metabolic with mvARD), against 0.36 to 0.84 for the
general factor. Its LDSC copy carries one fix for NumPy 2 (`.item()` in the genetic-correlation code), documented beside it.

The FinnGen summary-level check of the 2026 evaluation is not repeated: FinnGen is discovery data (decision 19).

### 9.5 Benchmarks of the score, fixed before UK Biobank is read (decision 48)

Written 17 December 2026, before any UK Biobank participant data were read for this analysis; the commit date is the record (there is no
formal preregistration). Each result is reported whatever it shows.

**Common to all.** Scores: the general factor and the four domains, and the seven comparators (mvAge, parental lifespan, longevity beyond the
90th and 99th percentiles, healthspan, GrimAge acceleration, mvARD), each built by the same four methods; **LDpred2-auto is the primary method
for every score**, so no score needs a tuning sample. Every comparator is oriented so that higher means worse ageing or more disease. Samples:
UK Biobank Europeans, unrelated (third degree or closer removed), split once at random into 20% (kept for the secondary methods that need tuning)
and 80% (every benchmark below); then the South Asian (8,764) and Black (7,033) participants. Covariates: age, age², sex and
10 principal components computed within the group (not the genotyping array, which the extract lacks; below). Scores are standardised within group; effects are per standard deviation, with 95% CIs.
Comparators whose GWAS included UK Biobank have an in-sample advantage in Europeans, noted with every result: healthspan (UK Biobank only),
parental lifespan and mvARD (by their sources), and mvAge (its inputs; to confirm from the paper). GrimAge acceleration (methylation cohorts) and
the longevity GWAS (to confirm) are not from UK Biobank. Outcomes use GBD's ICD-10 lists for the 58 main-level age-related causes of the rule
(section 2.3), from hospital inpatient records, the cancer registry and death records.

| # | Benchmark | Outcome and model | Compared how |
|---|---|---|---|
| B1 | **Headline test, all groups** | Count of distinct age-related causes ever recorded (negative binomial); all-cause death (Cox, age as the timescale); injuries (ICD-10 chapter S) as a negative control | Effect per s.d. for every score; ours against each comparator in a joint model (likelihood-ratio test in both directions) |
| B2 | **Breadth** | Each of the 58 causes separately: first diagnosis after baseline (Cox, prevalent cases excluded) | Per score: number of causes predicted in the risk direction at FDR 5% (Benjamini–Hochberg across the 58) and the median hazard ratio, with a bootstrap 95% CI. The same for the 39 causes not in the model (22 analysed but not modelled, 17 never in discovery): age-related disease the factor was never fitted to |
| B3 | **Multimorbidity across organ systems** | Number of distinct GBD level-2 groups (organ systems) with at least one cause (negative binomial); new causes after baseline per year of follow-up (negative binomial with log follow-up as offset) | As B1: effect per s.d., and joint models with each comparator in both directions |
| B4 | **Loci only the multivariate model finds** | Loci without heterogeneity whose lead and LD partners (*r*² > 0.1) are genome-wide significant in none of the factor's diseases and in none of the seven comparator GWAS; tested in UK Biobank by applying the frozen model to the UK Biobank GWAS of the 19 diseases (decision 29) | Sign agreement (one-sided binomial test against 50%) and share with one-sided *P* < 0.05, against the factor's other loci without heterogeneity |
| B5 | **MR with heterogeneity-free instruments** | General factor (and each domain) as the exposure, its loci without heterogeneity as instruments; outcomes parental lifespan, healthspan, longevity beyond the 90th and 99th percentiles; inverse-variance weighted MR with the usual sensitivity estimators. Discovery holds no UK Biobank, so outcomes from UK Biobank share no participants with the exposure | Estimates and instrument strength (F statistic, variance explained); mvARD as an exposure on the same outcomes for comparison. Offered to the MR-PheWAS session first |
| B6 | **Within siblings** | Full siblings among UK Biobank Europeans (KING kinship), outside the unrelated set: count of causes and death on the difference in score between siblings | Within-family effect against the population effect, per score: does the effect survive within families? |

**Details fixed while writing the code (17 December, 01:32, still before any participant data).**
- Outcome map: GBD's main ICD-10 list for each cause, its hospital list where the main one is empty (motor neuron disease, pulmonary arterial
  hypertension), translated to UK Biobank coding 19 by the cause-count project's agreed rules: 1,522 codes (`map_draft/ukb_outcome_map.tsv`);
  the causes, their organ systems and roles in `map_draft/ukb_outcome_causes.tsv`.
- Sources: hospital inpatient diagnoses with dates, the cancer registry and causes of death. The extract has no cancer-registry dates, so B2's
  incident diagnoses use hospital and death dates, while the counts of B1 and B3 use all three sources. Follow-up ends at the extract's censoring
  dates (hospital 31 October 2022, death 19 December 2022).
- Europeans: genetically White British, no relatives found and not a heterozygosity or missingness outlier (fields 22006, 22021, 22027), as for the
  fine-mapping panel; split 20/80 once with a fixed seed.
- B2's confidence interval for the median hazard ratio: 2,000 bootstrap resamples of the causes.
- B6's siblings: White British participants with relatives, pairs with KING kinship 0.177 to 0.354 and IBS0 above 0.0012 (full siblings, not
  parent and child); one pair per family, chosen at random with the fixed seed.

**Two further details (17 December, 01:42, before any participant data).** The genotyping array is not in the extract (field 22000), so it is
not a covariate, as in the 2026 evaluation. In field 22021, participants marked "not assessed" (−1) belong to neither the unrelated set nor the
relatives.

**Status (17 December, 01:45).** The benchmark code is written and tested on made-up and simulated data (`R/33_benchmark_*.R`, `R/33_benchmarks.R`;
run step `benchmarks`), and it refuses to start before the freeze, which was checked. The UK Biobank replication GWAS of the 19 diseases
(decision 29), which the replication of the model and B4's test need, was built next (below).

**Replication code tested (17 December, about 04:30).** Unit tests on made-up extracts and simulated covariance matrices (`tests/testthat/test-ukb-replication.R`):
the sample, cases and controls, covariates, the reader of REGENIE results, the two-sample model, and a local SRMD near 0 when two samples share
their loadings and larger when they do not. An end-to-end run on the 503 1000 Genomes Europeans with made-up diseases (`tests/smoke_regenie_replication.sh`):
REGENIE refuses before the freeze, runs both runs over 22 chromosomes with the right sample sizes and no inflation (λ 0.73 to 1.03 at random
phenotypes), and a second start redoes nothing. It found two faults now fixed: participant IDs written in quotes, which REGENIE would not have
matched, and a results column that REGENIE writes for imputed data only. Holding loadings equal across samples can push a factor's correlation
between samples past 1, where Genomic SEM gives no fit; that correlation is now bounded at 1.

**Added to the benchmarks (your "yes, add 1-4", 17 December, between 12:32 and 12:45; code committed at 13:03, before any participant data).** From the 2026 evaluation's design, which
the benchmarks had not carried over:
1. Each factor's score against the count of its own diseases, by the FinnGen definitions of discovery (`map_draft/ukb_indicator_map.tsv`; hospital,
   cancer-registry and death records): the general factor's 19 and each domain's own. Negative binomial, covariates as B1.
2. Robustness: the count of causes (B1) and the own-disease counts adjusted also for hospital contact, the logarithm of 1 + the number of distinct
   dates of a first inpatient diagnosis, for every primary score. The 2026 evaluation's other two checks (a stricter unrelated set, UK Biobank's own
   principal components) are not repeated.
3. C+T: each source's threshold is chosen in the 20% European tuning set (largest likelihood-ratio statistic for the count of causes), flagged in
   the methods table and the same for all three groups.
4. Supplementary: South Asian and Black results pooled by fixed-effect inverse-variance meta-analysis with Cochran's *Q* (B1, own counts, B3); the
   mean count of causes by score decile, per score and group; participant characteristics per group (aggregates, the <10 rule); QQ plots and
   heterogeneity Manhattans of the factor GWAS (no UK Biobank; run now).
Tested on made-up and simulated data, including one group end to end (`tests/testthat/test-benchmarks.R`, 70 checks).

**The UK Biobank replication, fixed while writing its code (17 December, about 04:15, before any participant data; my choices within
decision 29 and plan 2.2 and 5.3, for you to overrule).** Code: `R/34_ukb_replication.R`, `scripts/regenie_replication.sh`, run steps
`replication_inputs`, `replication_gwas`, `replication`; each refuses to start before the freeze.
- Diseases: the model's 19. Cases: anyone with a code of the FinnGen phenotype's ICD-10 list, read exactly as in the matching, in hospital inpatient,
  cancer-registry or death records up to the censoring dates; everyone else is a control (the plain reading of plan 2.2, as in MVP and Pan-UKB).
  Benign prostatic hyperplasia in men only. 459 coding-19 codes (`map_draft/ukb_indicator_map.tsv`); a 3-character code with sub-codes counts only
  if all its sub-codes belong to the disease. One code serves two diseases: E11.5 (type 2 diabetes with peripheral circulatory complications),
  in type 2 diabetes and peripheral arterial disease, as in FinnGen.
- Not reproduced (`map_draft/ukb_indicator_endpoints.tsv`): drug reimbursement (atrial fibrillation, ischaemic heart disease, gout, chronic kidney
  disease, type 2 diabetes), procedures (peripheral arterial disease, valve disease), outpatient diagnoses (UK Biobank has none), and type 2
  diabetes's exclusion of type 1 diabetes.
- Sample: the benchmarks' quality control (White British, sex check, no aneuploidy, not a heterozygosity or missingness outlier) with relatives
  kept, which REGENIE models; age and 10 principal components present. The same rules as the cause-count GWAS (333,317 there).
- REGENIE v4.1.3, the cause-count GWAS's settings: step 1 on that GWAS's variant set (553,192 array variants for the same participants, built
  without phenotypes; its hash is checked), block size 1000; step 2 on the imputed genotypes, block size 400, minimum minor allele count 20; binary
  traits with approximate Firth correction below P = 0.01. Two runs: 18 diseases in both sexes (age, age², sex, age × sex, 10 PCs) and benign
  prostatic hyperplasia in men (age, age², 10 PCs). Step 1 holds about 130 GB in memory and refuses to start with less than 200 GB free.
- LD-score regression as in discovery: HapMap3 variants (MAF ≥ 0.01, INFO ≥ 0.9), N = effective sample size, sample prevalence 0.5, population
  prevalence = the UK Biobank case fraction, 991 jackknife blocks as in the main regression, so that the refit's CFI compares with discovery's.
- Refit: the frozen structure by DWLS; fit, and the correlation of standardized loadings with discovery (as for the FinnGen and MVP refits).
- Local SRMD: both samples' 38 GWAS in one LD-score regression (991 blocks); the frozen structure in each sample, each factor correlated with its
  counterpart (at most 1) and each disease's residual with its own; every other covariance between samples 0. Loadings free against equal;
  Genomic SEM's `localSRMD` over the loadings (factor variances 1, each disease's variance its heritability in that sample). Also reported: the
  correlation of each factor between samples, and each disease's genetic correlation between samples. On simulated data the fit with equal
  loadings takes minutes, so expect tens of minutes at 19 diseases a sample.
- B4's test: the lead variants of the loci without heterogeneity, A/T and C/G leads left out (their strand cannot be checked); UK Biobank effects
  from the frozen structure as refitted in UK Biobank (the general factor estimated alone and the domains jointly, as in discovery), on the
  same 1000 Genomes reference; per factor, the 40 loci found only by the multivariate model against the factor's other loci without heterogeneity.

**B4 loci listed (17 December, 01:26; `tables/benchmark_b4_loci.csv`).** Of the loci without heterogeneity that none of their factor's diseases
reaches (12, 10, 5, 10 and 5 for the general factor and the four domains), 40 also miss in all seven comparator GWAS: 12, 9, 5, 9 and 5
(one is genome-wide significant for GrimAge acceleration, one for mvARD). These 40 are tested in UK Biobank after the freeze.

**B5 taken by the MR-PheWAS session (17 December, about 01:28)**, in its own folder `results/mr_phewas/1-ARD-factor-exposure/`, after its current
run. It has the general factor (v2) and, since 01:29, read-only copies of the four domains' GWAS with a note (`release/READY_domains_v1.md`),
which warns that the F4 (Other) GWAS does not track its loadings. (That note gives 01:50 as the handover time; the files were written at 01:29.)

**B5 done (MR-PheWAS session, 17 December; `results/mr_phewas/1-ARD-factor-exposure/`, read from there).** Instruments are the factor GWAS's
variants without heterogeneity (P < 5e-8, clumped at r² < 0.001 within 10 Mb, F > 10): 198 for the general factor (mean F 41), 85, 15, 53 and 8
for the domains, 128 for mvARD. Per s.d. of genetic liability, inverse-variance weighted, BH q < 0.05 across the 24 estimates: the general factor
shortens parental lifespan (β −0.152, P 7.9e-77) and lowers longevity beyond the 90th and 99th percentiles (−0.245, P 5.1e-13; −0.167, P 1.8e-3), and
raises the healthspan GWAS's measure (+0.148, P 2.2e-52; higher is worse there), all towards worse ageing. Domains: Cardio-Renal-Metabolic on
healthspan only; Smoking-related on lifespan (worse) and longevity beyond the 99th percentile (+0.282, P 4.3e-4, better: unexplained); Structural &
Arrhythmic Cardiac on lifespan and healthspan; Other on none. mvARD reaches all four in the same direction, but shares UK Biobank with the lifespan
and healthspan GWAS. The weighted median agrees in sign at P < 0.05 for all 13; one Egger intercept has P < 0.05 (Structural & Arrhythmic Cardiac on
lifespan, P 0.026).

**Order.** B4's loci are listed now (no UK Biobank). B5 can run as soon as the instruments are exported. B1 to B3 and B6 run after the freeze
(phase E), B4's test after the UK Biobank replication GWAS.
