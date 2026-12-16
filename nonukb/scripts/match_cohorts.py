#!/usr/bin/env python3
"""MVP and All of Us partners of each candidate disease, and each disease's total sample size.

Reads map_draft/indicator_list.tsv (build_indicator_list.py). A partner is the phenotype whose ICD-10 codes
overlap the FinnGen phenotype's most, if the overlap is >= 0.5. FinnGen paired its endpoints with MVP phecodes on
the same measure with a stricter bar (1.0, or > 90% of participants shared), which needs participant data
(mapping.md). FinnGen's own published MVP pair is used where there is one.
  MVP        phecodes (Phecode Map 1.2) with a European GWAS in MVP's published analysis
  All of Us  phecodeX codes analysed in All by All (refs/allofus/meta_phenos.txt)
Each group has two published code lists, WHO ICD-10 (FinnGen's and UK Biobank's version) and ICD-10-CM (what US
hospitals record, 5 to 7 characters, brought to 4 by code_sets.us_groups). Both are scored and the larger
overlap counts: the WHO list misfiles some codes (unspecified knee osteoarthritis under arthropathy NOS), the
US list adds "history of" and "uncertain behaviour" codes. The smaller overlap settles a tie. A one-sex disease is matched
to an analysis of that sex. Robert reviewed the matches by hand (16 Dec 2026); REJECT holds the two he turned down. Within a cohort no two
diseases share more than one four-character code: the match with the smaller overlap gives way to its next best, or
to none. No UK Biobank genotype, GWAS or model is read.

Writes map_draft/candidate_cohorts.tsv and map_draft/match_ranked.tsv (the runners-up).

  python3 -I scripts/match_cohorts.py --refs refs --gwas /mnt/sdg/robert/ardmr/GWAS --map map_draft \\
      --aou-counts data/logs/aou_verify.tsv
"""
import argparse, collections, csv, os, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import code_sets as X  # noqa: E402

MIN_OVERLAP, FLOOR = 0.5, 5000     # FLOOR: LDSC authors' rule of thumb, on the Neff summed over cohorts
MAX_SHARED = 1                     # codes two diseases may share in a cohort (a code can name both, as E11.2 does)
REJECT = {("Pulmonary Arterial Hypertension", "MVP"): "3,900 per million in MVP against about 50 in registries",
          ("Contact dermatitis", "All of Us"): "also counts unspecified eczema (ICD-9 692.9): 7.5% of people against 0.69% in FinnGen"}

def read_csv(path):
    with open(path, encoding="utf-8", errors="replace", newline="") as f:
        return list(csv.DictReader(f))


GROUP_NAME = {"Muscloskeletal": "Musculoskeletal", "Endocrine/Metab": "Endocrine/Metabolic"}  # spelled out


def load_phecodex(refs, leaves):
    d = os.path.join(refs, "phecodeX")
    label = {r["phenotype"]: r for r in read_csv(os.path.join(d, "phecodeX_R_labels.csv"))}
    for r in label.values():
        r["group"] = GROUP_NAME.get(r["group"], r["group"])
    roll = collections.defaultdict(set)
    for r in read_csv(os.path.join(d, "phecodeX_R_rollup_map.csv")):
        roll[r["code"]].add(r["phecode_unrolled"])

    cm = [(r["code"], p) for r in read_csv(os.path.join(d, "phecodeX_R_map.csv")) if r["vocabulary_id"] == "ICD10CM"
          for p in roll.get(r["phecode"], {r["phecode"]})]
    who = collections.defaultdict(set)                       # this map is already rolled up
    pairs = [(r["code"].replace(".", ""), r["phecode"]) for r in read_csv(os.path.join(d, "phecodeX_R_map_ICD_10_WHO.csv"))]
    explicit = set().union(*[X.to_leaves(q, leaves) for q, _ in pairs if len(q) >= 4])
    for q, p in pairs:
        lv = X.to_leaves(q, leaves)
        who[p] |= {x for x in lv if x == q or x not in explicit} if len(q) == 3 else lv
    return label, who, X.us_groups(cm, leaves)


def rank(target, who, us, w):
    """Groups by overlap with the target, scored on the WHO and the US code list; the larger score counts, then the other."""
    out = []
    for g in who.keys() | us.keys():
        jw, ju = ((X.overlap(target, m.get(g), w) or {"jw": 0.0})["jw"] for m in (who, us))
        if max(jw, ju) > 0:
            out.append((max(jw, ju), g, jw, ju))
    return sorted(out, key=lambda x: (-round(x[0], 6), -round(min(x[2:]), 6), x[1]))


def drop_shared(ranked, codes, limit=MAX_SHARED):
    """{disease: matches, best first} -> {disease: match or ""}, no two sharing more than `limit` codes."""
    left = {k: list(v) for k, v in ranked.items()}
    while True:
        top = {k: v[0] for k, v in left.items() if v}
        clash = [(a, b) for a in top for b in top if a < b and len(codes(top[a][1]) & codes(top[b][1])) > limit]
        if not clash:
            return {k: v[0][1] if v else "" for k, v in left.items()}
        left[min(clash[0], key=lambda k: top[k][0])].pop(0)


def grade(j):
    return "" if j is None else ("close" if j >= 0.795 else "partial" if j >= 0.495 else "weak")


def main():
    ap = argparse.ArgumentParser()
    for x in ("--refs", "--gwas", "--map"):
        ap.add_argument(x, required=True)
    ap.add_argument("--aou-counts", help="case and control counts of the delivered All of Us files")
    a = ap.parse_args()
    leaves, w, _ = X.load_universe(a.gwas)
    items = [r for r in X.read_tsv(os.path.join(a.map, "indicator_list.tsv")) if r["candidate"] == "yes"]
    fg, _ = X.load_finngen(a.refs, leaves, also_r13=[r["finngen_endpoint"] for r in items if r["finngen_release"] == "13"])
    mvp, _ = X.load_phecodes(a.refs, leaves)
    label, who, us = load_phecodex(a.refs, leaves)
    sex = {r["phecode"]: "male" if r["male_only"] == "TRUE" else "female" if r["female_only"] == "TRUE" else "both"
           for r in read_csv(os.path.join(a.refs, "phecodeX", "phecodeX_R_sex.csv"))}
    with open(os.path.join(a.refs, "allofus", "meta_phenos.txt"), encoding="utf-8") as f:
        analysed = {x.strip() for x in f if x.strip()}
    who, us = ({p: s for p, s in m.items() if p in analysed} for m in (who, us))
    mvp_who, mvp_us = ({p: m[c] for p, m in mvp.items()} for c in ("codes", "codes_us"))
    got = {r["code"]: r for r in X.read_tsv(a.aou_counts)} if a.aou_counts else {}

    cols = ["indicator", "sex", "age_trend_tau", "finngen_endpoint", "finngen_release", "fg_cases", "fg_controls", "fg_neff", "mvp_phecode", "mvp_name",
            "mvp_pairing", "mvp_overlap", "mvp_cases_EUR", "mvp_controls_EUR", "mvp_neff_EUR", "allofus_phecodeX", "allofus_name",
            "allofus_overlap", "allofus_match", "allofus_delivered", "allofus_cases_EUR", "allofus_controls_EUR", "allofus_neff_EUR",
            "n_cohorts", "neff_all_cohorts", "meets_floor"]
    rows, ranked, rk = [], [], {"MVP": {}, "All of Us": {}}
    for r in items:
        k, tgt = r["indicator"], fg[r["finngen_endpoint"]]["codes"]
        rk["MVP"][k] = rank(tgt, mvp_who, mvp_us, w)
        rk["All of Us"][k] = [x for x in rank(tgt, who, us, w) if r["sex"] in ("both", sex.get(x[1]))]
    # MVP: FinnGen's published pair first, else our best match (FinnGen paired its female-only breast cancer with MVP's
    # both-sex analysis; a one-sex phenotype takes our match, which MVP ran in the affected sex)
    pairs = {r["indicator"]: r["mvp_phecode_published"] for r in items if r["mvp_phecode_published"] in mvp and r["sex"] == "both"}
    use = {c: {k: [] if (k, c) in REJECT else [x for x in v if x[0] >= MIN_OVERLAP] for k, v in d.items()} for c, d in rk.items()}
    use["MVP"].update({k: [x for x in rk["MVP"][k] if x[1] == p] for k, p in pairs.items() if (k, "MVP") not in REJECT})
    pick = {"MVP": drop_shared(use["MVP"], lambda g: set(mvp_us.get(g, ()))), "All of Us": drop_shared(use["All of Us"], lambda g: set(us.get(g, ())))}
    for r in items:
        k, m, p = r["indicator"], pick["MVP"][r["indicator"]], pick["All of Us"][r["indicator"]]
        pairing = "none" if not m else "FinnGen's" if m == pairs.get(k) else "ours"
        jm, ja = {x[1]: x[0] for x in rk["MVP"][k]}, {x[1]: x[0] for x in rk["All of Us"][k]}.get(p, 0.0)
        for coh, nm, chosen in (("MVP", lambda g: mvp[g]["name"], m), ("All of Us", lambda g: label.get(g, {}).get("description", ""), p)):
            ranked.extend([k, r["finngen_endpoint"], coh, i + 1, g, nm(g), "%.2f" % jw, "%.2f" % ju, "yes" if g == chosen else ""]
                          for i, (_, g, jw, ju) in enumerate(rk[coh][k][:4]))
        d = got.get(p)
        nf, nm = float(r["fg_neff"]), mvp[m]["neff"] if m else 0
        na = X.neff(float(d["n_cases"]), float(d["n_controls"])) if d else 0
        tot = nf + nm + na
        rows.append(dict(indicator=k, sex=r["sex"], age_trend_tau=r["age_trend_tau"], finngen_endpoint=r["finngen_endpoint"],
                         finngen_release=r["finngen_release"], fg_cases=r["fg_cases"], fg_controls=r["fg_controls"], fg_neff=r["fg_neff"], mvp_phecode=m,
                         mvp_name=mvp[m]["name"] if m else "", mvp_pairing=pairing, mvp_overlap="%.2f" % jm.get(m, 0) if m else "",
                         mvp_cases_EUR=X.fmt_int(mvp[m]["cases"]) if m else "", mvp_controls_EUR=X.fmt_int(mvp[m]["controls"]) if m else "",
                         mvp_neff_EUR=X.fmt_int(nm) if m else "", allofus_phecodeX=p, allofus_name=label.get(p, {}).get("description", "") if p else "",
                         allofus_overlap="%.2f" % ja if p else "", allofus_match=grade(ja) if p else "none",
                         allofus_delivered="yes" if d else "no" if p else "", allofus_cases_EUR=d["n_cases"] if d else "",
                         allofus_controls_EUR=d["n_controls"] if d else "", allofus_neff_EUR=X.fmt_int(na) if d else "",
                         n_cohorts=1 + bool(m) + bool(p), neff_all_cohorts=X.fmt_int(tot), meets_floor="yes" if tot >= FLOOR else "no"))
    rows.sort(key=lambda r: -int(r["neff_all_cohorts"]))
    with open(os.path.join(a.map, "candidate_cohorts.tsv"), "w", newline="") as f:
        wr = csv.DictWriter(f, cols, delimiter="\t")
        wr.writeheader()
        wr.writerows(rows)
    with open(os.path.join(a.map, "match_ranked.tsv"), "w", newline="") as f:
        wr = csv.writer(f, delimiter="\t")
        wr.writerow(["indicator", "finngen_endpoint", "cohort", "rank", "code", "name", "overlap_who", "overlap_us", "picked"])
        wr.writerows(ranked)
    print("candidates %d | MVP %d (%d FinnGen's pairs) | All of Us %d, of which %d delivered and %d not | below the floor %d" %
          (len(rows), sum(bool(r["mvp_phecode"]) for r in rows), sum(r["mvp_pairing"] == "FinnGen's" for r in rows),
           sum(bool(r["allofus_phecodeX"]) for r in rows), sum(r["allofus_delivered"] == "yes" for r in rows), sum(r["allofus_delivered"] == "no" for r in rows),
           sum(r["meets_floor"] == "no" for r in rows)))


if __name__ == "__main__":
    main()
