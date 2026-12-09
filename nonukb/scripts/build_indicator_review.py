#!/usr/bin/env python3
"""Draft review of the candidate indicators, for sign-off (PLAN.md section 2.4).

One table is written to map_draft/:

  indicator_review_draft.tsv   every GBD unit of the approved both-sex ARD map (103): verdict, reason,
                               endpoint and sizes.

A candidate is a named cause of the ARD list with an adequate endpoint. Nothing is taken from a mixed
cause or from the leftover part of a level-2 group: the user's decision of 2026-12-09, which removed nine
diseases carried over from the UKB model. The verdicts are a first-pass review written by Claude on
2026-12-08 and are proposals until signed off. The MVP and All of Us pairings and each candidate's cohorts
are built in build_aou_request.py, which also applies the forecast below (screen) to each candidate.

Power forecast. LDSC h2 Z is about h2 x Neff / c, with h2 on the observed scale at 50% cases. In our own
LDSC of 43 UKB codes h2 had median 0.127 (quartiles 0.070 and 0.167; two codes above 0.30) and
c = SE x Neff had median 635; in the FinnGen pilot c was about 900. With c = 900, h2 Z reaches 4 only if
Neff >= 3,600 / h2: 12,000 at h2 = 0.30, 28,000 at the median, 51,000 at the lower quartile.
The forecast excludes nothing. Entry follows the UKB run: Neff >= 5,000 to enter LDSC (FLOOR below), then
the h2 Z measured on the data.

  python3 -I scripts/build_indicator_review.py --refs refs --gwas /mnt/sdg/robert/ardmr/GWAS --out map_draft
"""
import argparse, csv, os, sys, collections

csv.field_size_limit(10 ** 9)

# verdict classes
KEEP = "keep"                      # named cause with an adequate endpoint
SWAP = "keep, other endpoint"      # disease is fine, the automatic endpoint is not
POWER = "keep if powered"          # defensible but small: the power screen decides
FLAG = "keep, flagged"             # arguable as an ageing disease: in, with a leave-out sensitivity analysis
CANDIDATE = (KEEP, SWAP, POWER, FLAG)
MERGE = "merge"                    # represented by another indicator
NOT_ARD = "drop: not a disease of ageing"
BUCKET = "drop: mixed bucket"
NO_EP = "drop: no adequate endpoint"
BAD = "drop: bad match"

# unit -> (verdict, FinnGen R12 endpoint proposed, main ICD-10 code for the Pan-UKB route, reason)
R = {
 # ---- cardiovascular
 "Ischemic heart disease": (KEEP, "I9_IHD", "I25", "Core ageing disease; endpoint is exactly I20-I25; FinnGen removes no controls."),
 "Atrial fibrillation and flutter": (KEEP, "I9_AF", "I48", "Core ageing disease; exact match. FinnGen removes 42% of non-cases (all cardiovascular disease) from controls."),
 "Stroke": (SWAP, "I9_STR", "I63", "GBD splits stroke by subtype and leaves a remainder here, so no endpoint matches the unit. One indicator for stroke as a disease: FinnGen 'stroke excluding subarachnoid haemorrhage' (I61, I63, I64). No published MVP pair; MVP is paired by us."),
 "Ischemic stroke": (MERGE, "I9_STR", "I63", "Subtype of stroke; represented by the single stroke indicator."),
 "Intracerebral hemorrhage": (MERGE, "I9_STR", "I61", "Subtype of stroke (I61 is inside I9_STR); 5,112 cases on its own."),
 "Subarachnoid hemorrhage": (POWER, "I9_SAHANEUR", "I60", "Passes the age-trend test, but is mostly aneurysmal and aetiologically separate from other stroke, so it stays its own small indicator (6,849 cases) rather than being merged."),
 "Non-rheumatic valvular heart disease": (KEEP, "I9_VHD", "I35", "Ageing disease; exact match. Mixes aortic and mitral disease. Alternative with no control exclusion: operated calcific aortic stenosis (I9_CAVS_OPERATED, 12,418 cases)."),
 "Cardiomyopathy and myocarditis": (POWER, "I9_CARDMYO", "I42", "Mixed: inherited early-onset forms and acquired late forms. Defensible but not a clean ageing disease; keep only if it passes the power gate, and check its loading."),
 "Myocarditis": (BAD, "", "I40", "Automatic match was sarcoidosis. Myocarditis is inflammatory, often young-onset; covered, if at all, by the cardiomyopathy unit."),
 "Endocarditis": (NOT_ARD, "", "I33", "An infection of the valves; 1,276 FinnGen cases."),
 "Lower extremity peripheral arterial disease": (SWAP, "I9_ATHSCLE", "I70", "Ageing disease. Release 12 has no endpoint of this scope (automatic pick I9_OTHPER is 3,153 cases of I73). The nearest is atherosclerosis excluding cerebral and coronary (I70); release 13 has the exact concept (I9_PAD) but not the MVP files. No published MVP pair; MVP is paired by us."),
 "Chronic kidney disease due to hypertension": (MERGE, "N14_CHRONKIDNEYDIS", "I12", "Aetiological subtype with 1,367 cases; part of chronic kidney disease."),
 "[residual] Cardiovascular diseases": (BUCKET, "", "I10", "Level-2 remainder (hypertension 46%, heart failure 8%, others). Not one disease and not a named cause, so nothing from it enters (your decision, 9 December)."),
 # ---- metabolic, renal
 "Diabetes mellitus": (KEEP, "T2D", "E11", "Type 2 diabetes is the ageing disease in this cause (74% of its UKB records); FinnGen T2D excludes type 1."),
 "Chronic kidney disease": (SWAP, "N14_CHRONKIDNEYDIS", "N18", "Automatic match was 'renal failure', which adds acute kidney injury (N17). Chronic kidney disease proper is N18 (12,787 cases, published MVP pair 585.3)."),
 "Chronic kidney disease due to other and unspecified causes": (BAD, "", "N18", "Automatic match was congenital malformations of the urinary system. Aetiological remainder; part of chronic kidney disease."),
 "[residual] Diabetes and kidney diseases": (BUCKET, "", "N00", "Level-2 remainder (glomerular disease)."),
 "Endocrine, metabolic, blood, and immune disorders": (BUCKET, "", "E78", "A mixed GBD cause with a weak age trend, not one disease. Lipid disorders, obesity and hypothyroidism sit inside it; none is a named cause, so none enters (your decision, 9 December)."),
 "Gout": (KEEP, "M13_GOUT", "M10", "Ageing disease; exact match. FinnGen removes 35% of non-cases (all arthropathies)."),
 "Urolithiasis": (FLAG, "N14_CALCUKIDUR", "N20", "Good endpoint with a published MVP pair. Flag: kidney stones peak in middle age and the trend statistic is among the weakest (q 6e-4); lowest general loading in UKB (0.31)."),
 # ---- neurological
 "Alzheimer's disease and other dementias": (SWAP, "F5_DEMENTIA", "F03", "Core ageing disease. Use FinnGen 'Dementia' (F00-F03 or reimbursed dementia drugs; 24,864 cases; 1% of controls removed) instead of the automatic pick, which removes 24%. MVP withheld its dementia phecodes; no UKB phenotype in FinnGen's table, so we build it."),
 "Parkinson's disease": (KEEP, "G6_PARKINSON", "G20", "Core ageing disease; 5,861 FinnGen cases plus MVP."),
 "Encephalitis": (NOT_ARD, "", "G04", "Acute infection."),
 # ---- respiratory
 "Chronic obstructive pulmonary disease": (KEEP, "J10_COPD", "J44", "Core ageing disease (smoking-driven); J43-J44. No published MVP pair; MVP is paired by us."),
 "Interstitial lung disease and pulmonary sarcoidosis": (POWER, "IPF", "J84", "Pulmonary fibrosis is an ageing disease; sarcoidosis is not (young adults). Use idiopathic pulmonary fibrosis (2,700 cases, MVP pair 502); small."),
 "Lower respiratory infections": (FLAG, "J10_PNEUMONIA", "J18", "Strongly age-related and very well powered (78,791 cases; published MVP pair). Flag: an acute infection (flagged in the ARD list) and admission-driven. Automatic match was asthma- and COPD-related infections; pneumonia is the right endpoint."),
 "Coal workers pneumoconiosis": (NO_EP, "", "J60", "Occupational exposure; no endpoint."),
 "Asbestosis": (NO_EP, "", "J61", "Occupational exposure; automatic match was pleural plaque."),
 "Silicosis": (NO_EP, "", "J62", "Occupational exposure; no endpoint."),
 "Other pneumoconiosis": (NO_EP, "", "J64", "Occupational exposure; no endpoint."),
 "[residual] Chronic respiratory diseases": (BUCKET, "", "J45", "Level-2 remainder, not one disease. Asthma and sleep apnoea sit here; neither is a named cause of the list, so neither enters (your decision, 9 December)."),
 # ---- digestive
 "Gastroesophageal reflux disease": (KEEP, "K11_REFLUX", "K21", "In the ARD list on its age trend; exact match and very well powered with MVP. More weight- than age-driven, so watch its loading."),
 "Peptic ulcer disease": (KEEP, "K11_GASTRODUOULC", "K25", "Age-related; exact match (K25-K28)."),
 "Gastritis and duodenitis": (FLAG, "K11_OTHGASTR", "K29", "Flag: FinnGen has no single K29 endpoint (chronic and other gastritis are separate), and in UKB K29 correlated 0.90 with reflux, so it is likely redundant with reflux and ulcer. No published MVP pair; MVP is paired by us."),
 "Upper digestive system diseases": (BAD, "", "K30", "What is left of this GBD cause after its subtypes is K30, functional dyspepsia. Not the cause."),
 "Inguinal, femoral, and abdominal hernia": (KEEP, "K11_HERNIA", "K40", "Age-related; all hernias K40-K46, no controls removed, published MVP pair. Weak-trend flag in the ARD list, and it mixes inguinal with hiatal hernia."),
 "Gallbladder and biliary diseases": (KEEP, "K11_CHOLELITH", "K80", "Gallstones (68% of the cause's UKB records); age-related."),
 "Pancreatitis": (FLAG, "K11_ACUTPANC", "K85", "Acute pancreatitis, published MVP pair. Flag: driven by alcohol and gallstones more than by ageing. Automatic match was 'other pancreatic disease'; acute (8,446) and chronic (4,820) are separate endpoints."),
 "Paralytic ileus and intestinal obstruction": (FLAG, "K11_ILEUS", "K56", "Published MVP pair. Flag: an acute event secondary to adhesions, hernia or tumour, not a disease with its own liability."),
 "Vascular intestinal disorders": (POWER, "K11_VASCINT", "K55", "Ageing disease (mesenteric ischaemia), but 2,545 cases."),
 "Benign and in situ intestinal neoplasms": (KEEP, "CD2_BENIGN_COLORECANI", "D12", "Colorectal polyps: age-related and well powered, but found by colonoscopy, so detection depends on screening."),
 "Edentulism": (BAD, "", "K08", "Automatic match was 'disorders of teeth', a dental-care phenotype; tooth loss is recorded very differently across health systems."),
 "[residual] Digestive diseases": (BUCKET, "", "K57", "Level-2 remainder, not one disease. Diverticular disease, haemorrhoids and non-infective gastroenteritis sit here; none is a named cause, so none enters (your decision, 9 December)."),
 # ---- musculoskeletal
 "Osteoarthritis knee": (KEEP, "M13_ARTHROSIS_KNEE", "M17", "Core ageing disease; exact match. FinnGen removes 28% of non-cases (all arthropathies). MVP has no site-specific phecode."),
 "Osteoarthritis hip": (KEEP, "M13_ARTHTROSIS_COX", "M16", "Core ageing disease; exact match; 33% of non-cases removed. Fell out of the UKB general factor."),
 "Osteoarthritis hand": (NO_EP, "", "M18", "FinnGen has no hand endpoint (M18 is pooled with M19)."),
 "Low back pain": (FLAG, "M13_LOWBACKPAINORANDSCIATICA", "M54", "Very well powered (60,099 cases); no MVP phenotype. Flag: defined by a symptom (M54), like the R codes that are gone."),
 "Neck pain": (NOT_ARD, "", "M54", "Weakest age trend in the list (tau 0.52) and symptom-defined."),
 "[residual] Musculoskeletal disorders": (BUCKET, "", "M19", "Level-2 remainder (4,015 codes), not one disease. Shoulder lesions and osteoporosis sit here; neither is a named cause, so neither enters (your decision, 9 December)."),
 # ---- neoplasms
 "Breast cancer": (KEEP, "C3_BREAST_EXALLC", "C50", "Age-related; exact match; women only, so MVP adds little."),
 "Prostate cancer": (KEEP, "C3_PROSTATE_EXALLC", "C61", "Age-related; exact match; men only. No published MVP pair; MVP is paired by us."),
 "Colon and rectum cancer": (KEEP, "C3_COLORECTAL_EXALLC", "C18", "Age-related; exact match. No published MVP pair for colorectal cancer as a whole (colon alone has one); MVP is paired by us."),
 "Tracheal, bronchus, and lung cancer": (KEEP, "C3_BRONCHUS_LUNG_EXALLC", "C34", "Age-related; exact match; published MVP pair."),
 "Malignant skin melanoma": (POWER, "C3_MELANOMA_SKIN_EXALLC", "C43", "Age-related incidence, sun-exposure driven; 5,753 cases."),
 "Other non-Hodgkin lymphoma": (POWER, "C3_NONHODGKIN_EXALLC", "C85", "Age-related; 5,225 cases."),
 "Bladder cancer": (POWER, "C3_BLADDER_EXALLC", "C67", "Age-related; 4,852 cases."),
 "Kidney cancer": (POWER, "C3_KIDNEY_NOTRENALPELVIS_EXALLC", "C64", "Age-related; 3,926 cases."),
 "Uterine cancer": (POWER, "C3_CORPUS_UTERI_EXALLC", "C54", "Age-related; women only; 3,490 cases."),
 "Pancreatic cancer": (POWER, "C3_PANCREAS_EXALLC", "C25", "Age-related; 3,139 cases."),
 "Thyroid cancer": (POWER, "C3_THYROID_GLAND_EXALLC", "C73", "Incidence peaks in middle age; 2,859 cases."),
 "Ovarian cancer": (POWER, "C3_OVARY_EXALLC", "C56", "Age-related; women only; 2,339 cases."),
 "Stomach cancer": (POWER, "C3_STOMACH_EXALLC", "C16", "Age-related; 2,296 cases."),
 "Brain and central nervous system cancer": (POWER, "C3_BRAIN_EXALLC", "C71", "1,894 cases."),
 "Multiple myeloma": (POWER, "CD2_MULTIPLE_MYELOMA_PLASMA_CELL_EXALLC", "C90", "Age-related; 1,593 cases."),
 "Esophageal cancer": (POWER, "C3_OESOPHAGUS_EXALLC", "C15", "Age-related; 1,277 cases."),
 "Lip and oral cavity cancer": (POWER, "C3_ORALCAVITY_EXALLC", "C02", "1,614 cases; partial match."),
 "Liver cancer": (BAD, "", "C22", "Automatic match was biliary and gallbladder cancer, a different organ. FinnGen's hepatocellular endpoint has 947 cases."),
 "Gallbladder and biliary tract cancer": (NO_EP, "", "C24", "2,298 cases in an endpoint that also covers other sites."),
 "Leukemia": (NO_EP, "", "C91", "Only lymphoid leukaemia has an endpoint (1,945 cases)."),
 "Acute myeloid leukemia": (NO_EP, "", "C92", "No endpoint."),
 "Chronic myeloid leukemia": (NO_EP, "", "C92", "No endpoint."),
 "Myelodysplastic, myeloproliferative, and other hematopoietic neoplasms": (NO_EP, "", "D47", "Partial endpoint (myeloproliferative disease, 2,791 cases)."),
 "Burkitt lymphoma": (NO_EP, "", "C83", "Rare; no endpoint."),
 "Other pharynx cancer": (NO_EP, "", "C09", "Only a pooled head-and-neck endpoint."),
 "Nasopharynx cancer": (NO_EP, "", "C11", "Only a pooled head-and-neck endpoint."),
 "Larynx cancer": (NO_EP, "", "C32", "Only a pooled head-and-neck endpoint."),
 "Malignant neoplasm of bone and articular cartilage": (NO_EP, "", "C41", "Rare; no endpoint."),
 "Mesothelioma": (NO_EP, "", "C45", "Occupational exposure; no endpoint."),
 "Neuroblastoma and other peripheral nervous cell tumors": (NO_EP, "", "C47", "No endpoint (and largely a childhood tumour)."),
 "Soft tissue and other extraosseous sarcomas": (NO_EP, "", "C49", "Rare; partial endpoint."),
 "Cervical cancer": (NOT_ARD, "", "C53", "Driven by papillomavirus, peaks before old age; weak trend flag; no endpoint."),
 "Eye cancer": (NO_EP, "", "C69", "Rare; no endpoint."),
 "Other eye cancers": (NO_EP, "", "C69", "Rare; no endpoint."),
 "Other malignant neoplasms": (BUCKET, "", "C44", "Mixed remainder."),
 "[residual] Neoplasms": (BUCKET, "", "C44", "Level-2 remainder (non-melanoma skin cancer, secondary cancers). Not a named cause, so nothing from it enters (your decision, 9 December)."),
 "Other neoplasms": (BAD, "", "N84", "Automatic match was polyps of the female genital tract. A mixed remainder with a weak trend."),
 "Other benign and in situ neoplasms": (BUCKET, "", "D17", "Mixed remainder (lipomas, naevi); weak trend."),
 # ---- skin, infections, other
 "Psoriasis": (FLAG, "L12_PSORIASIS", "L40", "Good endpoint with a published MVP pair. Flag: psoriasis usually starts in young adulthood; it is in the list because prevalence accumulates with age, and its trend statistic is among the weakest (q 6e-4)."),
 "Varicella and herpes zoster": (FLAG, "AB1_ZOSTER", "B02", "Published MVP pair. Shingles is reactivation with immune ageing, so arguably age-related. Flag: an infection, marked acute in the ARD list."),
 "Cellulitis": (NOT_ARD, "", "L03", "Acute bacterial infection."),
 "Bacterial skin diseases": (NOT_ARD, "", "L02", "Acute infection; weak trend."),
 "Fungal skin diseases": (NOT_ARD, "", "B35", "Infection."),
 "Contact dermatitis": (NOT_ARD, "", "L24", "Exposure and allergy, not ageing."),
 "Pruritus": (NOT_ARD, "", "L29", "A symptom."),
 "Decubitus ulcer": (NOT_ARD, "", "L89", "A consequence of immobility and care; 2,121 cases."),
 "Other skin and subcutaneous diseases": (BUCKET, "", "L72", "Mixed remainder."),
 "[residual] Skin and subcutaneous diseases": (BUCKET, "", "L30", "Level-2 remainder (unspecified dermatitis)."),
 "Tetanus": (NOT_ARD, "", "A35", "Acute infection; no cases to speak of."),
 "Rabies": (NOT_ARD, "", "A82", "Acute infection."),
 "Acute hepatitis C": (NOT_ARD, "", "B18", "Infection acquired by exposure."),
 "Adverse effects of medical treatment": (NOT_ARD, "", "Z92", "Complications and histories of care (707 codes, most of them Y and Z codes). This cause supplied Z88, Z90, Z92, Z95 and Z96 to the UKB model, three of them among its six highest loadings."),
 # ---- urogenital
 "Benign prostatic hyperplasia": (KEEP, "N14_PROSTHYPERPLA", "N40", "Core ageing disease; exact match; men only. No published MVP pair; MVP is paired by us."),
 "Genital prolapse": (KEEP, "N14_FEMGENPROL", "N81", "Age- and parity-related; exact match; women only. FinnGen removes half of non-cases from controls (all non-inflammatory genital disorders)."),
}


def read(path, delim="\t", quoting=csv.QUOTE_NONE):
    with open(path, encoding="utf-8", errors="replace", newline="") as f:
        return list(csv.DictReader(f, delimiter=delim, quoting=quoting))


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def neff(a, b):
    return 4 * a * b / (a + b) if a and b else None


FLOOR = 5000                              # entry floor of the UKB run (GSEM config: ldsc neff_min)
SCREEN_OUT, SCREEN_IN = 12000, 51000      # Neff below which h2 Z >= 4 is unlikely, and above which it is expected


def screen(n):
    if not n:
        return ""
    if n < FLOOR:
        return "below the floor"
    return "unlikely to pass" if n < SCREEN_OUT else ("expected to pass" if n >= SCREEN_IN else "data decide")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--refs", required=True); ap.add_argument("--gwas", required=True); ap.add_argument("--out", required=True)
    a = ap.parse_args()
    draft = {r["gbd_unit"]: r for r in read(os.path.join(a.out, "gbd_unit_crosswalk_draft.tsv"))}
    missing, extra = set(draft) - set(R), set(R) - set(draft)
    if missing or extra:
        sys.exit("review does not cover the map: missing %s; unknown %s" % (sorted(missing), sorted(extra)))
    causes = {r["name"]: r for r in read(os.path.join(a.gwas, "codelist", "causes_bothsex.csv"), ",", csv.QUOTE_MINIMAL)}
    m12 = {r["phenocode"]: r for r in read(os.path.join(a.refs, "finngen_R12_manifest.tsv"))}
    defs = {r["NAME"]: r for r in read(os.path.join(a.refs, "finngen_endpoints_DF12_2023-05-17_public.tsv"))}
    mvp = {r["fg_phenotype"]: r for r in read(os.path.join(a.refs, "FinnGen_R12_MVP_UKBB_mapping.tsv"))}
    ukb = {r["fg_phenotype"]: r for r in read(os.path.join(a.refs, "finngen_R12_meta_analysis_mapping_with_definitions.tsv"))}
    n_sex = {"": 500348, "1": 218284, "2": 282064}     # FinnGen R12: all, men, women

    def phe(x):
        x = (x or "").strip()
        if x in ("", "NA"):
            return ""
        i, _, d = x.partition(".")
        return i.zfill(3) + ("." + d if d else "")

    cols = ["indicator", "gbd_unit", "gbd_level", "gbd_parent", "age_trend_tau", "age_trend_q", "list_flags", "verdict", "candidate",
            "reason", "finngen_endpoint", "finngen_name", "fg_cases_R12", "fg_neff_R12", "fg_controls_removed", "mvp_phecode_published",
            "mvp_neff_EUR", "mvp_neff_AFR_HIS", "noneur_share_of_published_meta", "neff_finngen_published_mvp",
            "ukb_phenotype_in_finngen_table", "icd10_main", "auto_endpoint", "auto_overlap"]
    out = []
    for unit, (verdict, ep, icd, reason) in R.items():
        d = draft[unit]; c = causes.get(unit, {})
        flags = [n for n, k in (("weak trend", "weak_trend"), ("acute infection", "acute_infection"), ("adverse effects", "adverse_effects")) if c.get(k) == "TRUE"]
        row = dict.fromkeys(cols, "")
        row.update(indicator=unit, gbd_unit=unit, gbd_level=d["gbd_level"], gbd_parent=d["gbd_parent_l2"],
                   age_trend_tau=("%.2f" % num(c["tau"])) if c.get("tau") else "", age_trend_q=("%.1e" % num(c["q_bh"])) if c.get("q_bh") else "",
                   list_flags="; ".join(flags), auto_endpoint=d["finngen_endpoint"], auto_overlap=d["fg_jaccard_w"],
                   verdict=verdict, candidate="yes" if verdict in CANDIDATE else "no", reason=reason, icd10_main=icd)
        if ep:
            m = m12.get(ep)
            if m is None:
                sys.exit("endpoint not in the R12 manifest: " + ep)
            ca, co = num(m["num_cases"]), num(m["num_controls"])
            base = ep
            for suffix in ("_EXALLC", "_EXMORE"):
                if ep.endswith(suffix) and ep not in defs:
                    base = ep[: -len(suffix)]
            sex = (defs.get(base, {}).get("SEX") or "").strip()
            nfg = neff(ca, co); total = nfg; n_eur = n_oth = 0
            row.update(finngen_endpoint=ep, finngen_name=m["phenotype"], fg_cases_R12="%d" % ca, fg_neff_R12="%d" % nfg,
                       fg_controls_removed="%.2f" % max(0.0, 1 - co / (n_sex.get(sex, 500348) - ca)))
            pub = mvp.get(ep)
            if pub:
                n_eur = neff(num(pub["MVP_EUR_n_cases"]), num(pub["MVP_EUR_n_controls"])) or 0
                n_oth = (neff(num(pub["MVP_AFR_n_cases"]), num(pub["MVP_AFR_n_controls"])) or 0) + (neff(num(pub["MVP_AMR_n_cases"]), num(pub["MVP_AMR_n_controls"])) or 0)
                total = nfg + n_eur
                row.update(mvp_phecode_published=phe(pub["mvp_phenotype"]), mvp_neff_EUR="%d" % n_eur, mvp_neff_AFR_HIS="%d" % n_oth,
                           noneur_share_of_published_meta="%.2f" % (n_oth / (nfg + n_eur + n_oth)))
            row["neff_finngen_published_mvp"] = "%d" % total
            u = ukb.get(ep) or (pub if pub and pub.get("ukbb_phenotype") not in (None, "", "NA") else None)
            if u:
                row["ukb_phenotype_in_finngen_table"] = u["ukbb_phenotype"]
        out.append(row)
    order = {v: i for i, v in enumerate([KEEP, SWAP, FLAG, POWER, MERGE, NOT_ARD, BUCKET, NO_EP, BAD])}
    out.sort(key=lambda r: (order[r["verdict"]], -(num(r["neff_finngen_published_mvp"]) or 0)))
    with open(os.path.join(a.out, "indicator_review_draft.tsv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t"); w.writeheader(); w.writerows(out)
    cnt = collections.Counter(r["verdict"] for r in out)
    for v in order:
        print("%-32s %3d" % (v, cnt[v]))
    cand = [r for r in out if r["candidate"] == "yes"]
    print("candidates: %d (%d with an MVP pair published by FinnGen)" % (len(cand), sum(bool(r["mvp_phecode_published"]) for r in cand)))


if __name__ == "__main__":
    main()
