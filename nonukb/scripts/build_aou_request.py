#!/usr/bin/env python3
"""Our own phenotype pairings: an All of Us phecodeX code for each candidate disease, and an MVP phecode
for the candidates FinnGen did not pair with MVP.

All of Us's precomputed "All by All" GWAS define diagnoses with phecodeX (Shuey et al. 2023), built there
from ICD-9-CM and ICD-10-CM codes. For every candidate indicator (map_draft/indicator_review_draft.tsv,
candidate == yes) and the seven diseases of the proposed extended model, this script ranks phecodeX codes by
ICD-10 code-set overlap with the FinnGen endpoint that defines the indicator. That is the rule FinnGen used
to pair its endpoints with MVP phecodes (refs/README_mvp_ukbb.txt): intersection over union of the two
ICD-10 code sets.

Code sets are compared on one universe: UK Biobank's ICD-10 coding at 4-character resolution, each code
weighted by the number of UKB participants who carry it (as in build_draft_crosswalk.py).

phecodeX is published with two ICD-10 maps (refs/phecodeX, from github.com/PheWAS/PhecodeX):
  WHO ICD-10   the code system of FinnGen's definitions and of the UKB weights, so it ranks the codes;
  ICD-10-CM    what All of Us records. Its codes are truncated to 4 characters to enter the universe, which
               blurs distinctions held in the 5th character or later (sex of breast cancer, type of sleep
               apnoea, "personal history of" codes). It decides only where the WHO map cannot carry the
               concept.
The automatic pick is the top-ranked code under the WHO map. PICK overrides it, with a reason that is
written to the output. The reported overlap is the larger of the two maps' values; both are in the
reference table.

For the candidates FinnGen did not pair with MVP, the same rule picks an MVP phecode (Phecode Map 1.2):
the top-ranked code, accepted if its overlap is at least 0.5; MVP_PICK overrides it with a reason. The
result is map_draft/mvp_own_pairs.tsv. FinnGen's own published pairs score 0.34 to 1.00 on this measure
(median 0.99; 8 of 37 below 0.8), so 0.5 is no looser than what FinnGen published.

Standard library only. Run:
  python3 -I scripts/build_aou_request.py --refs refs --gwas /mnt/sdg/robert/ardmr/GWAS \
      --review map_draft/indicator_review_draft.tsv --out aou
"""
import argparse, csv, glob, os, re, sys, collections

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import build_draft_crosswalk as X  # noqa: E402
import build_indicator_review as REVIEW  # noqa: E402  (for the power forecast)

# Diseases of the proposed extended model (PLAN.md section 2.4): label -> FinnGen endpoint
EXTENDED = collections.OrderedDict([
    ("Hypertension", "I9_HYPTENS"),
    ("Heart failure", "I9_HEARTFAIL"),
    ("Varicose veins", "I9_VARICVE"),
    ("Pulmonary embolism", "I9_PULMEMB"),
    ("Aortic aneurysm", "I9_AORTANEUR"),
    ("Non-melanoma skin cancer", "C3_OTHER_SKIN_EXALLC"),
    ("Osteoporosis", "M13_OSTEOPOROSIS"),
])

# Plain disease names for the list that goes to All of Us (indicator names follow the GBD cause list)
PLAIN = {
    "Diabetes mellitus": "Type 2 diabetes",
    "Ischemic heart disease": "Ischaemic heart disease",
    "Gastroesophageal reflux disease": "Gastro-oesophageal reflux disease",
    "Inguinal, femoral, and abdominal hernia": "Hernia",
    "Benign and in situ intestinal neoplasms": "Benign colorectal neoplasm",
    "Gallbladder and biliary diseases": "Gallstones",
    "Non-rheumatic valvular heart disease": "Valvular heart disease",
    "Tracheal, bronchus, and lung cancer": "Lung cancer",
    "Colon and rectum cancer": "Colorectal cancer",
    "Alzheimer's disease and other dementias": "Dementia",
    "Lower extremity peripheral arterial disease": "Peripheral arterial disease",
    "Lower respiratory infections": "Pneumonia",
    "Urolithiasis": "Kidney stones",
    "Paralytic ileus and intestinal obstruction": "Intestinal obstruction",
    "Varicella and herpes zoster": "Shingles",
    "Pancreatitis": "Acute pancreatitis",
    "Cardiomyopathy and myocarditis": "Cardiomyopathy",
    "Other non-Hodgkin lymphoma": "Non-Hodgkin lymphoma",
    "Interstitial lung disease and pulmonary sarcoidosis": "Pulmonary fibrosis",
    "Subarachnoid hemorrhage": "Subarachnoid haemorrhage",
    "Malignant skin melanoma": "Melanoma",
    "Esophageal cancer": "Oesophageal cancer",
    "Brain and central nervous system cancer": "Brain cancer",
    "Gastritis and duodenitis": "Gastritis",
}

# Manual picks: indicator -> (phecodeX code or "" for none, reason)
PICK = {
    "Breast cancer": ("CA_105.1", "female breast cancer is its own code only in the ICD-10-CM map; FinnGen's endpoint is female-only"),
    "Interstitial lung disease and pulmonary sarcoidosis": ("RE_481.4", "pulmonary fibrosis (J84.1, FinnGen's definition) is its own code only in the ICD-10-CM map"),
    "Non-melanoma skin cancer": ("CA_103.2", "basal and squamous cell carcinoma are separated from melanoma only in the ICD-10-CM map"),
    "Osteoarthritis knee": ("", "phecodeX has one osteoarthritis code for all joints (MS_708)"),
    "Osteoarthritis hip": ("", "phecodeX has one osteoarthritis code for all joints (MS_708)"),
    "Shoulder lesions": ("", "phecodeX spreads shoulder lesions (M75) over five unrelated codes"),
    "Non-infective gastroenteritis and colitis": ("", "K52.9 sits in the catch-all code GI_522 with Crohn's disease, ulcerative colitis and gastritis"),
}

# MVP data are MVP's published analysis (genetically inferred ancestry, "GIA") for every phenotype: the
# user's decision of 8 December 2026. FinnGen's own files carry MVP's earlier HARE analysis, in which no
# sex-specific phecode was analysed; where FinnGen's endpoint is limited to one sex, the sex-specific
# phecode of the published analysis replaces FinnGen's both-sex pair.
MVP_SEX_SPECIFIC = {
    "Breast cancer": ("174.1", "FinnGen's endpoint is female-only; 174.1 is the female-only analysis of FinnGen's pair, 174, and exists only in MVP's published run"),
}

# Manual MVP picks for the candidates FinnGen did not pair: indicator -> (phecode or "" for none, reason)
MVP_PICK = {
    "Haemorrhoids": ("455", "same disease by name; FinnGen defines it with ICD-10 K64 and the phecode map with the older I84, so no code overlap can be computed"),
    "Osteoarthritis knee": ("", "no phecode for osteoarthritis of one joint; the top-ranked code is unspecified monoarthritis"),
    "Osteoarthritis hip": ("", "no phecode for osteoarthritis of one joint; the top-ranked code is localized osteoarthritis at any site"),
    "Shoulder lesions": ("", "no phecode for the shoulder; the top-ranked code is enthesopathy at any site"),
    "Alzheimer's disease and other dementias": ("", "MVP withheld every phecode of the mental-disorders category, dementia included"),
    "Uterine cancer": ("", "not in MVP's release"),
    "Ovarian cancer": ("", "not in MVP's release"),
}

# What differs where the overlap is below 0.8 (from the code-set differences, weighted by UKB code frequency)
NOTE = {
    "Ischemic heart disease": "phecodeX codes angina separately (CV_403; a quarter of FinnGen's definition) and adds bypass and angioplasty status codes",
    "Benign and in situ intestinal neoplasms": "phecodeX adds colon, rectal and anal polyps (K63.5, K62.0, K62.1)",
    "Non-rheumatic valvular heart disease": "phecodeX adds rheumatic and multiple-valve disease (I05-I08) and prosthetic-valve status",
    "Peptic ulcer disease": "phecodeX adds oesophageal ulcer (K22.1)",
    "Stroke": "phecodeX adds subarachnoid haemorrhage (I60) and sequelae of stroke (I69)",
    "Alzheimer's disease and other dementias": "phecodeX adds Alzheimer's disease coded G30 and delirium superimposed on dementia",
    "Lower extremity peripheral arterial disease": "FinnGen's release 12 endpoint also counts atherosclerosis of the aorta and other arteries (half of its definition); the phecodeX code is the GBD cause itself",
    "Low back pain": "FinnGen's endpoint also counts sciatica (M54.3, M54.4), which phecodeX codes separately (MS_718.5)",
    "Urolithiasis": "phecodeX adds renal colic (N23) and bladder and urethral stones (N21)",
    "Paralytic ileus and intestinal obstruction": "phecodeX codes ileus (K56.0, K56.7), volvulus and intussusception separately and adds obstructed hernias; weak match",
    "Gastritis and duodenitis": "FinnGen's endpoint also counts duodenitis (K29.8); phecodeX adds acute and chronic unspecified gastritis",
    "Subarachnoid hemorrhage": "FinnGen's endpoint also counts unruptured cerebral aneurysm (I67.1, a third of its definition)",
    "Malignant skin melanoma": "phecodeX adds melanoma in situ (D03)",
    "Bladder cancer": "phecodeX adds carcinoma in situ and neoplasm of uncertain behaviour of the bladder (D09.0, D41.4)",
}


def read_csv(path):
    with open(path, encoding="utf-8", errors="replace", newline="") as f:
        return list(csv.DictReader(f))


def icd_to_leaves(code, leaves):
    """ICD-10 or ICD-10-CM code -> universe leaves. Codes longer than 4 characters are truncated; a code
    whose 4-character form does not exist falls back to its 3-character category if that is itself a leaf."""
    c = code.replace(".", "").strip().upper()
    if len(c) >= 4:
        if c[:4] in leaves:
            return {c[:4]}
        return {c[:3]} if c[:3] in leaves else set()
    if c in leaves:
        return {c}
    return {x for x in leaves if x.startswith(c)}


GROUP_NAME = {"Muscloskeletal": "Musculoskeletal", "Endocrine/Metab": "Endocrine/Metabolic"}  # spelled out


def load_phecodex(refs, leaves):
    d = os.path.join(refs, "phecodeX")
    label = {r["phenotype"]: r for r in read_csv(os.path.join(d, "phecodeX_R_labels.csv"))}
    for r in label.values():
        r["group"] = GROUP_NAME.get(r["group"], r["group"])
    sex = {}
    for r in read_csv(os.path.join(d, "phecodeX_R_sex.csv")):
        sex[r["phecode"]] = ("male" if r["male_only"].upper() == "TRUE" else
                             "female" if r["female_only"].upper() == "TRUE" else "both")
    roll = collections.defaultdict(set)
    for r in read_csv(os.path.join(d, "phecodeX_R_rollup_map.csv")):
        roll[r["code"]].add(r["phecode_unrolled"])

    def build(pairs, rolled):
        explicit = set()
        for code, _ in pairs:
            if len(code.replace(".", "")) >= 4:
                explicit |= icd_to_leaves(code, leaves)
        sets = collections.defaultdict(set)
        for code, phe in pairs:
            lv = icd_to_leaves(code, leaves)
            if len(code.replace(".", "")) == 3:  # a bare category covers only children not mapped by name
                lv = {x for x in lv if x == code or x not in explicit}
            for p in ({phe} if rolled else roll.get(phe, {phe})):
                sets[p] |= lv
        return sets

    cm = [(r["code"], r["phecode"]) for r in read_csv(os.path.join(d, "phecodeX_R_map.csv"))
          if r["vocabulary_id"] == "ICD10CM"]          # flat map: rolled up here
    who = [(r["code"], r["phecode"]) for r in read_csv(os.path.join(d, "phecodeX_R_map_ICD_10_WHO.csv"))]  # already rolled up
    return label, sex, build(cm, rolled=False), build(who, rolled=True)


def rank(target, sets, w):
    out = []
    for p, s in sets.items():
        o = X.overlap(target, s, w)
        if o and o["jw"] > 0:
            out.append((o["jw"], p, o))
    out.sort(key=lambda t: (-t[0], t[1]))
    return out


def grade(j):
    return "" if j is None else ("close" if j >= 0.795 else "partial" if j >= 0.495 else "weak")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--refs", required=True)
    ap.add_argument("--gwas", required=True)
    ap.add_argument("--review", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    leaves, w, _ = X.load_universe(a.gwas)
    fg, _ = X.load_finngen(a.refs, leaves)
    fgdefs = {r["NAME"]: r for r in X.read_tsv(os.path.join(a.refs, "finngen_endpoints_DF12_2023-05-17_public.tsv")) if r.get("NAME")}
    mvp, pheinfo = X.load_phecodes(a.refs, leaves)
    label, sex, cm, who = load_phecodex(a.refs, leaves)
    # All of Us's own list of analysed phenotypes (one code per line), where we have it
    aou_list = set()
    lp = os.path.join(a.refs, "allofus", "meta_phenos.txt")
    if os.path.exists(lp):
        with open(lp, encoding="utf-8", errors="replace") as f:
            aou_list = {x.strip() for x in f if x.strip()}
    sys.stderr.write("phecodeX codes %d | with an ICD-10-CM set %d | with a WHO ICD-10 set %d\n" %
                     (len(label), sum(bool(s) for s in cm.values()), sum(bool(s) for s in who.values())))

    items = []
    for r in X.read_tsv(a.review):
        if r["candidate"] == "yes":
            items.append(dict(indicator=r["indicator"], tier="main", endpoint=r["finngen_endpoint"],
                              mvp=r["mvp_phecode_published"], fg_cases=r["fg_cases_R12"], fg_neff=r["fg_neff_R12"],
                              mvp_neff=r["mvp_neff_EUR"], verdict=r["verdict"]))
    mapping = {r["fg_phenotype"]: r for r in X.read_tsv(os.path.join(a.refs, "FinnGen_R12_MVP_UKBB_mapping.tsv"))}
    for nm, ep in EXTENDED.items():
        e, pub = fg.get(ep), mapping.get(ep)
        mn = X.neff(X.num(pub["MVP_EUR_n_cases"]), X.num(pub["MVP_EUR_n_controls"])) if pub else None
        items.append(dict(indicator=nm, tier="extended", endpoint=ep,
                          mvp=X.phe_norm(pub["mvp_phenotype"]) if pub else "",
                          fg_cases=X.fmt_int(e["cases12"]) if e else "", fg_neff=X.fmt_int(e["neff12"]) if e else "",
                          mvp_neff=X.fmt_int(mn), verdict="extended model"))

    rcols = ["indicator", "tier", "finngen_endpoint", "ranked_by", "rank", "phecodeX", "phecodeX_name", "phecodeX_sex",
             "overlap_who_icd10", "overlap_icd10cm", "share_of_finngen_definition_covered",
             "share_of_phecodeX_inside_finngen_definition", "picked"]
    ranked, final = [], []
    for it in items:
        ep = it["endpoint"]
        e = fg.get(ep)
        if e is None or not e["codes"]:
            sys.stderr.write("NO ICD-10 SET for %s (%s)\n" % (it["indicator"], ep))
            continue
        tgt = e["codes"]
        rk_who, rk_cm = rank(tgt, who, w), rank(tgt, cm, w)
        jw = {p: j for j, p, _ in rk_who}
        jc = {p: j for j, p, _ in rk_cm}
        ov = {p: o for _, p, o in rk_cm}
        ov.update({p: o for _, p, o in rk_who})
        auto = rk_who[0][1] if rk_who else (rk_cm[0][1] if rk_cm else "")
        pick, why = PICK.get(it["indicator"], (auto, "top-ranked by ICD-10 overlap"))
        for src, rk in (("WHO ICD-10", rk_who), ("ICD-10-CM", rk_cm)):
            for i, (j, p, o) in enumerate(rk[:3]):
                ranked.append(dict(indicator=it["indicator"], tier=it["tier"], finngen_endpoint=ep, ranked_by=src, rank=i + 1,
                                   phecodeX=p, phecodeX_name=label.get(p, {}).get("description", ""), phecodeX_sex=sex.get(p, ""),
                                   overlap_who_icd10="%.2f" % jw.get(p, 0.0), overlap_icd10cm="%.2f" % jc.get(p, 0.0),
                                   share_of_finngen_definition_covered="%.2f" % o["recall"],
                                   share_of_phecodeX_inside_finngen_definition="%.2f" % o["precision"],
                                   picked="yes" if p == pick else ""))
        best = max(jw.get(pick, 0.0), jc.get(pick, 0.0)) if pick else None
        # our own MVP pairing where FinnGen published none
        own = own_why = own_top = ""
        own_neff = own_j = None
        if not it["mvp"]:
            rm = []
            for pc, m in mvp.items():
                o = X.overlap(tgt, m["codes"], w)
                if o and o["jw"] > 0:
                    rm.append((o["jw"], pc, m))
            rm.sort(key=lambda t: (-t[0], t[1]))
            own_top = rm[0][1] if rm else ""
            own, own_why = MVP_PICK.get(it["indicator"], (own_top, "top-ranked by ICD-10 overlap"))
            if own:
                own_j = next((j for j, pc, _ in rm if pc == own), None)
                if own_j is not None and own_j < 0.495 and it["indicator"] not in MVP_PICK:
                    own_why = "the top-ranked code, %s %s, overlaps only %.2f" % (own, mvp[own]["name"], own_j)
                    own, own_j = "", None
            if own:
                own_neff = mvp[own]["neff"]
        # MVP phecode in use, its sample size in the published analysis, and the sex the endpoint is limited to
        b = ep
        for suf in ("_EXALLC", "_EXMORE", "_STRICT", "_WIDE"):
            if b not in fgdefs and b.endswith(suf):
                b = b[: -len(suf)]
        fsex = {"1": "male", "2": "female"}.get((fgdefs.get(b, {}).get("SEX") or "").strip(), "both")
        use, use_note = (it["mvp"], "") if it["mvp"] else (own, "")
        if it["indicator"] in MVP_SEX_SPECIFIC:
            use, use_note = MVP_SEX_SPECIFIC[it["indicator"]]
        mu = mvp.get(use) if use else None
        final.append(dict(it, fg_sex=fsex, mvp_use=use or "", mvp_use_note=use_note, mvp_use_name=mu["name"] if mu else "",
                          mvp_use_cases=mu["cases"] if mu else None, mvp_use_controls=mu["controls"] if mu else None,
                          mvp_use_neff=mu["neff"] if mu else None, phecodeX=pick, name=label.get(pick, {}).get("description", "") if pick else "",
                          group=label.get(pick, {}).get("group", "") if pick else "", sex=sex.get(pick, "") if pick else "",
                          best=best, jw=jw.get(pick), jc=jc.get(pick), why=why, auto=auto,
                          note=NOTE.get(it["indicator"], ""), mvp_name=pheinfo.get(it["mvp"], "") if it["mvp"] else "",
                          own=own, own_name=mvp[own]["name"] if own else "", own_j=own_j, own_neff=own_neff,
                          own_why=own_why, own_top=own_top, own_cases=mvp[own]["cases"] if own else None,
                          own_controls=mvp[own]["controls"] if own else None))

    with open(os.path.join(a.out, "phecodeX_match_ranked.tsv"), "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=rcols, delimiter="\t")
        wr.writeheader()
        wr.writerows(ranked)

    def f2(x):
        return "" if x is None else "%.2f" % x

    fcols = ["indicator", "tier", "allofus_phecodeX", "phecodeX_name", "phecodeX_category", "sex", "in_allofus_phenotype_list", "match", "icd10_overlap",
             "overlap_who_icd10", "overlap_icd10cm", "what_differs", "chosen_by", "top_ranked_code",
             "finngen_endpoint", "fg_cases_R12", "fg_neff_R12", "mvp_phecode_published", "mvp_phecode_name", "mvp_neff_EUR",
             "mvp_phecode_own_candidate", "mvp_own_name", "mvp_own_overlap", "mvp_own_neff_EUR"]
    with open(os.path.join(a.out, "allofus_phecodeX_map.tsv"), "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=fcols, delimiter="\t")
        wr.writeheader()
        for r in final:
            wr.writerow(dict(indicator=r["indicator"], tier=r["tier"], allofus_phecodeX=r["phecodeX"], phecodeX_name=r["name"],
                             phecodeX_category=r["group"], sex=r["sex"],
                             in_allofus_phenotype_list=("" if not (r["phecodeX"] and aou_list) else "yes" if r["phecodeX"] in aou_list else "NO"),
                             match=grade(r["best"]) if r["phecodeX"] else "none",
                             icd10_overlap=f2(r["best"]), overlap_who_icd10=f2(r["jw"]), overlap_icd10cm=f2(r["jc"]),
                             what_differs=r["note"], chosen_by=r["why"], top_ranked_code=r["auto"],
                             finngen_endpoint=r["endpoint"], fg_cases_R12=r["fg_cases"], fg_neff_R12=r["fg_neff"],
                             mvp_phecode_published=r["mvp"], mvp_phecode_name=r["mvp_name"], mvp_neff_EUR=r["mvp_neff"],
                             mvp_phecode_own_candidate=r["own"], mvp_own_name=r["own_name"], mvp_own_overlap=f2(r["own_j"]),
                             mvp_own_neff_EUR=X.fmt_int(r["own_neff"])))

    req = [r for r in final if r["phecodeX"]]
    with open(os.path.join(a.out, "allofus_request_list.tsv"), "w", newline="") as f:
        wr = csv.writer(f, delimiter="\t")
        wr.writerow(["phecodeX_code", "phecodeX_description", "phecodeX_category", "sex_specific", "disease", "priority"])
        for r in req:
            wr.writerow([r["phecodeX"], r["name"], r["group"], "" if r["sex"] == "both" else r["sex"],
                         PLAIN.get(r["indicator"], r["indicator"]), r["tier"]])

    # the codes alone, one per line, in the format of All of Us's own phenotype list
    with open(os.path.join(a.out, "allofus_request_codes.txt"), "w") as f:
        f.write("".join(r["phecodeX"] + "\n" for r in req))

    n_main = sum(r["tier"] == "main" for r in req)
    n_ext = sum(r["tier"] == "extended" for r in req)
    md = ["# All by All summary statistics: %d disease phenotypes, European-ancestry group" % len(req), "",
          "This list names the phenotypes for a large-download request from the All of Us Researcher Workbench. "
          "It asks for aggregate association statistics only. It contains no participant-level data.", "",
          "## What is requested", "",
          "- **Source:** the All by All tables (Controlled Tier), genome-wide single-variant association results "
          "(the ACAF variant set). The exome and gene-based results are not requested.",
          "- **Ancestry group:** European (EUR) only. The cross-ancestry meta-analysis is not requested.",
          "- **Phenotypes:** the %d phecodeX phenotypes in the table below (%d for the main analysis, %d for a "
          "pre-specified extended analysis)." % (len(req), n_main, n_ext),
          "- **Per variant:** chromosome, position (GRCh38), reference allele, alternate allele, effect allele, "
          "effect size (beta), standard error, p-value, and effect-allele frequency in the EUR analysis sample.",
          "- **Per phenotype:** the number of cases and the number of controls in the EUR analysis.",
          "- **Variant filter:** minor-allele frequency of at least 0.5% in the EUR analysis sample.",
          "- **Not requested:** allele counts or allele frequencies by case status, or any statistic for a group "
          "of 20 or fewer participants.",
          "- **Approximate size:** 10 million variants per phenotype, about 0.25 GB compressed each, about %d GB "
          "in total." % round(0.25 * len(req)), "",
          "## Purpose", "",
          "Fixed-effect inverse-variance-weighted meta-analysis with publicly released European-ancestry GWAS "
          "summary statistics for the same diseases (FinnGen release 12 and the Million Veteran Program), "
          "followed by genomic structural equation modelling of age-related diseases.", "",
          "## Phenotypes", "",
          "Codes and descriptions are those of phecodeX version 1.0 (Shuey et al., Bioinformatics 2023). "
          "Six phenotypes are specific to one sex.", "",
          "| # | phecodeX code | phecodeX description | Category | Sex | Analysis |",
          "|---|---|---|---|---|---|"]
    for i, r in enumerate(req, 1):
        md.append("| %d | %s | %s | %s | %s | %s |" % (i, r["phecodeX"], r["name"], r["group"],
                                                    "Both" if r["sex"] == "both" else r["sex"].capitalize(),
                                                    "Main" if r["tier"] == "main" else "Extended"))
    with open(os.path.join(a.out, "allofus_request.md"), "w") as f:
        f.write("\n".join(md) + "\n")

    # ---- our own MVP pairings (candidates without a FinnGen-published pair)
    hare = set()
    for p in glob.glob(os.path.join(a.refs, "mvp_toc_HARE", "toc_*.txt")):
        with open(p, encoding="utf-8", errors="replace") as f:
            for line in f:
                mm = re.search(r"\.(Phe_[0-9_]+)\.EUR\.HARE\.dbGaP\.txt\.gz$", line.strip())
                if mm:
                    hare.add(mm.group(1))
    mcols = ["indicator", "tier", "finngen_endpoint", "fg_neff_R12", "mvp_phecode", "mvp_phecode_name", "icd10_overlap", "match",
             "chosen_by", "mvp_cases_EUR_GIA", "mvp_controls_EUR_GIA", "mvp_neff_EUR_GIA", "in_HARE_release", "top_ranked_code"]
    own_rows = [r for r in final if not r["mvp"]]
    with open(os.path.join(os.path.dirname(a.review), "mvp_own_pairs.tsv"), "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=mcols, delimiter="\t")
        wr.writeheader()
        for r in own_rows:
            trait = "Phe_" + r["own"].replace(".", "_") if r["own"] else ""
            wr.writerow(dict(indicator=r["indicator"], tier=r["tier"], finngen_endpoint=r["endpoint"], fg_neff_R12=r["fg_neff"],
                             mvp_phecode=r["own"], mvp_phecode_name=r["own_name"], icd10_overlap=f2(r["own_j"]),
                             match=("none" if not r["own"] else "by name" if r["own_j"] is None else grade(r["own_j"])),
                             chosen_by=r["own_why"], mvp_cases_EUR_GIA=X.fmt_int(r["own_cases"]),
                             mvp_controls_EUR_GIA=X.fmt_int(r["own_controls"]), mvp_neff_EUR_GIA=X.fmt_int(r["own_neff"]),
                             in_HARE_release=("" if not r["own"] else "yes" if trait in hare else "no"), top_ranked_code=r["own_top"]))
    paired = [r for r in own_rows if r["own"]]
    sys.stderr.write("own MVP pairings: %d of %d FinnGen-alone indicators (main %d, extended %d); MVP Neff added %d; in the HARE release %d\n" % (
        len(paired), len(own_rows), sum(r["tier"] == "main" for r in paired), sum(r["tier"] == "extended" for r in paired),
        sum(r["own_neff"] or 0 for r in paired), sum(("Phe_" + r["own"].replace(".", "_")) in hare for r in paired)))

    # ---- one table of cohorts per indicator: what the plan's candidate tables are built from
    ccols = ["indicator", "tier", "verdict", "sex", "finngen_endpoint", "fg_cases_R12", "fg_neff_R12", "mvp_phecode", "mvp_phecode_name",
             "mvp_pairing", "mvp_match", "mvp_note", "mvp_cases_EUR", "mvp_controls_EUR", "mvp_neff_EUR", "allofus_phecodeX",
             "allofus_match", "neff_finngen_mvp", "forecast", "forecast_finngen_alone"]
    with open(os.path.join(os.path.dirname(a.review), "candidate_cohorts.tsv"), "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=ccols, delimiter="\t")
        wr.writeheader()
        for r in sorted(final, key=lambda r: (r["tier"] != "main", -((X.num(r["fg_neff"], 0) or 0) + (r["mvp_use_neff"] or 0)))):
            nf = X.num(r["fg_neff"], 0) or 0
            nm = r["mvp_use_neff"] or 0
            wr.writerow(dict(indicator=r["indicator"], tier=r["tier"], verdict=r["verdict"], sex=r["fg_sex"], finngen_endpoint=r["endpoint"],
                             fg_cases_R12=r["fg_cases"], fg_neff_R12=r["fg_neff"], mvp_phecode=r["mvp_use"], mvp_phecode_name=r["mvp_use_name"],
                             mvp_pairing="FinnGen's" if r["mvp"] else "ours" if r["own"] else "none",
                             mvp_match=("published" if r["mvp"] else "none" if not r["own"] else "by name" if r["own_j"] is None else grade(r["own_j"])),
                             mvp_note=r["mvp_use_note"], mvp_cases_EUR=X.fmt_int(r["mvp_use_cases"]), mvp_controls_EUR=X.fmt_int(r["mvp_use_controls"]),
                             mvp_neff_EUR=X.fmt_int(nm) if nm else "", allofus_phecodeX=r["phecodeX"],
                             allofus_match=grade(r["best"]) if r["phecodeX"] else "none", neff_finngen_mvp=X.fmt_int(nf + nm),
                             forecast=REVIEW.screen(nf + nm), forecast_finngen_alone=REVIEW.screen(nf)))

    if aou_list:
        px = {c for c in aou_list if re.fullmatch(r"[A-Z]{2}_\d{3}(\.\d+)?", c)}
        absent = [r["phecodeX"] for r in final if r["phecodeX"] and r["phecodeX"] not in aou_list]
        sys.stderr.write("All of Us phenotype list: %d entries, %d phecodeX; requested codes absent from it: %s\n" %
                         (len(aou_list), len(px), ", ".join(absent) or "none"))
    g = collections.Counter(grade(r["best"]) if r["phecodeX"] else "none" for r in final)
    sys.stderr.write("indicators %d | with a phecodeX code %d (main %d, extended %d) | close %d, partial %d, weak %d, none %d | "
                     "manual picks %d\n" % (len(final), len(req), n_main, n_ext, g["close"], g["partial"], g["weak"], g["none"],
                                            sum(r["indicator"] in PICK for r in final)))


if __name__ == "__main__":
    main()
