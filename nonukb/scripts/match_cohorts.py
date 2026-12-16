#!/usr/bin/env python3
"""MVP and All of Us partners of each candidate disease, and each disease's total sample size.

Reads map_draft/indicator_list.tsv (build_indicator_list.py). A partner is the phenotype whose ICD-10 codes
overlap the FinnGen phenotype's most, if the overlap is >= 0.5: the rule FinnGen used to pair its endpoints
with MVP phecodes (code_sets.py). FinnGen's own published MVP pair is used where there is one.
  MVP        phecodes (Phecode Map 1.2) with a European GWAS in MVP's published analysis
  All of Us  phecodeX codes analysed in All by All (refs/allofus/meta_phenos.txt). phecodeX has two ICD-10 maps:
             the WHO map ranks the codes (FinnGen's code system); ICD-10-CM, which All of Us records, is used
             where the WHO map cannot carry the concept. The reported overlap is the larger of the two.
MVP_PICK and AOU_PICK are the exceptions, each with its reason. No UK Biobank genotype, GWAS or model is read.

Writes map_draft/candidate_cohorts.tsv, aou/phecodeX_match_ranked.tsv (the runners-up) and
aou/allofus_request_codes.txt (codes not yet delivered, for diseases that reach the sample-size floor).

  python3 -I scripts/match_cohorts.py --refs refs --gwas /mnt/sdg/robert/ardmr/GWAS --map map_draft --out aou \\
      --aou-counts data/logs/aou_verify.tsv
"""
import argparse, collections, csv, os, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import code_sets as X  # noqa: E402

MIN_OVERLAP, FLOOR = 0.5, 5000     # FLOOR: LDSC authors' rule of thumb, on the Neff summed over cohorts
AOU_PICK = {
    "Breast cancer": ("CA_105.1", "female breast cancer is its own code only in the ICD-10-CM map; FinnGen's phenotype is female-only"),
    "Interstitial lung disease and pulmonary sarcoidosis": ("RE_481.4", "pulmonary fibrosis (J84.1) is its own code only in the ICD-10-CM map"),
}
MVP_PICK = {
    "Osteoarthritis": ("740", "740 is MVP's osteoarthritis; the overlap misjudges it because the WHO map of phecodes files unspecified knee "
                       "osteoarthritis (M17.9) under arthropathy NOS, while MVP's cases come from ICD-9-CM and ICD-10-CM codes"),
    "Breast cancer": ("174.1", "FinnGen's phenotype is female-only; 174.1 is the female-only form of FinnGen's pair, 174"),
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
    for x in ("--refs", "--gwas", "--map", "--out"):
        ap.add_argument(x, required=True)
    ap.add_argument("--aou-counts", help="case and control counts of the delivered All of Us files")
    a = ap.parse_args()
    leaves, w, _ = X.load_universe(a.gwas)
    items = [r for r in X.read_tsv(os.path.join(a.map, "indicator_list.tsv")) if r["candidate"] == "yes"]
    fg, _ = X.load_finngen(a.refs, leaves, also_r13=[r["finngen_endpoint"] for r in items if r["finngen_release"] == "13"])
    mvp, _ = X.load_phecodes(a.refs, leaves)
    label, _, cm, who = load_phecodex(a.refs, leaves)
    with open(os.path.join(a.refs, "allofus", "meta_phenos.txt"), encoding="utf-8") as f:
        analysed = {x.strip() for x in f if x.strip()}
    cm, who = ({p: s for p, s in m.items() if p in analysed} for m in (cm, who))
    mvp_codes = {p: m["codes"] for p, m in mvp.items()}
    got = {r["code"]: r for r in X.read_tsv(a.aou_counts)} if a.aou_counts else {}

    cols = ["indicator", "sex", "age_trend_tau", "finngen_endpoint", "finngen_release", "fg_cases", "fg_neff", "mvp_phecode", "mvp_name",
            "mvp_pairing", "mvp_overlap", "mvp_cases_EUR", "mvp_controls_EUR", "mvp_neff_EUR", "allofus_phecodeX", "allofus_name",
            "allofus_overlap", "allofus_match", "allofus_delivered", "allofus_cases_EUR", "allofus_controls_EUR", "allofus_neff_EUR",
            "n_cohorts", "neff_all_cohorts", "meets_floor", "why"]
    rows, ranked = [], []
    for r in items:
        k, tgt, why = r["indicator"], fg[r["finngen_endpoint"]]["codes"], []
        # MVP: FinnGen's pair, else our best match
        rm = rank(tgt, mvp_codes, w)
        jm = {p: j for j, p, _ in rm}
        if k in MVP_PICK:
            m, reason = MVP_PICK[k]; pairing = "ours"; why.append("MVP: " + reason)
        elif r["mvp_phecode_published"] in mvp:
            m, pairing = r["mvp_phecode_published"], "FinnGen's"
        else:
            m, pairing = (rm[0][1], "ours") if rm and rm[0][0] >= MIN_OVERLAP else ("", "none")
        # All of Us
        jw, jc = ({p: j for j, p, _ in rank(tgt, s, w)} for s in (who, cm))
        best_who = max(jw, key=lambda p: (jw[p], p)) if jw else ""
        if k in AOU_PICK:
            p, reason = AOU_PICK[k]; why.append("All of Us: " + reason)
        else:
            p = best_who
        ja = max(jw.get(p, 0.0), jc.get(p, 0.0))
        if ja < MIN_OVERLAP:
            p = ""
        for src, s in (("WHO ICD-10", who), ("ICD-10-CM", cm)):
            for i, (j, q, o) in enumerate(rank(tgt, s, w)[:3]):
                ranked.append([k, r["finngen_endpoint"], src, i + 1, q, label.get(q, {}).get("description", ""), "%.2f" % j, "yes" if q == p else ""])
        d = got.get(p)
        nf, nm = float(r["fg_neff"]), mvp[m]["neff"] if m else 0
        na = X.neff(float(d["n_cases"]), float(d["n_controls"])) if d else 0
        tot = nf + nm + na
        rows.append(dict(indicator=k, sex=r["sex"], age_trend_tau=r["age_trend_tau"], finngen_endpoint=r["finngen_endpoint"],
                         finngen_release=r["finngen_release"], fg_cases=r["fg_cases"], fg_neff=r["fg_neff"], mvp_phecode=m,
                         mvp_name=mvp[m]["name"] if m else "", mvp_pairing=pairing, mvp_overlap="%.2f" % jm.get(m, 0) if m else "",
                         mvp_cases_EUR=X.fmt_int(mvp[m]["cases"]) if m else "", mvp_controls_EUR=X.fmt_int(mvp[m]["controls"]) if m else "",
                         mvp_neff_EUR=X.fmt_int(nm) if m else "", allofus_phecodeX=p, allofus_name=label.get(p, {}).get("description", "") if p else "",
                         allofus_overlap="%.2f" % ja if p else "", allofus_match=grade(ja) if p else "none",
                         allofus_delivered="yes" if d else "no" if p else "", allofus_cases_EUR=d["n_cases"] if d else "",
                         allofus_controls_EUR=d["n_controls"] if d else "", allofus_neff_EUR=X.fmt_int(na) if d else "",
                         n_cohorts=1 + bool(m) + bool(p), neff_all_cohorts=X.fmt_int(tot), meets_floor="yes" if tot >= FLOOR else "no",
                         why="; ".join(why)))
    rows.sort(key=lambda r: -int(r["neff_all_cohorts"]))
    with open(os.path.join(a.map, "candidate_cohorts.tsv"), "w", newline="") as f:
        wr = csv.DictWriter(f, cols, delimiter="\t")
        wr.writeheader()
        wr.writerows(rows)
    with open(os.path.join(a.out, "phecodeX_match_ranked.tsv"), "w", newline="") as f:
        wr = csv.writer(f, delimiter="\t")
        wr.writerow(["indicator", "finngen_endpoint", "ranked_by", "rank", "phecodeX", "phecodeX_name", "overlap", "picked"])
        wr.writerows(ranked)
    need = [r for r in rows if r["allofus_delivered"] == "no" and r["meets_floor"] == "yes"]
    with open(os.path.join(a.out, "allofus_request_codes.txt"), "w") as f:
        f.write("".join(r["allofus_phecodeX"] + "\n" for r in need))
    print("candidates %d | MVP %d (%d FinnGen's pairs) | All of Us %d, of which %d delivered and %d to request | below the floor %d" %
          (len(rows), sum(bool(r["mvp_phecode"]) for r in rows), sum(r["mvp_pairing"] == "FinnGen's" for r in rows),
           sum(bool(r["allofus_phecodeX"]) for r in rows), sum(r["allofus_delivered"] == "yes" for r in rows), len(need),
           sum(r["meets_floor"] == "no" for r in rows)))


if __name__ == "__main__":
    main()
