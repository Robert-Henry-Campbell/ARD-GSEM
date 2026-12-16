#!/usr/bin/env python3
"""The candidate diseases, by one rule (Robert, 16 Dec 2026; PLAN.md section 2.3).

From GBD's 285 tested causes (map_draft/gbd_causes.tsv) to map_draft/indicator_list.tsv:
  1. age-related: on this project's list (trend q < 0.05 and present in >= 95% of countries);
  2. non-communicable; not an infection, a symptom or sign, defined by an exposure, or a medical procedure (EXCLUDED); a disease rather
     than a broad group, and not one of GBD's "other" categories;
  3. taken at GBD's main disease level (level 3); a listed subtype stands for itself only where its
     level-3 cause is not on the list or is an "other" category;
  4. represented by the FinnGen phenotype whose ICD-10 codes overlap the cause's most (code_sets.best),
     if the overlap is >= 0.5 and >= 75% of what the phenotype counts belongs to the cause.
No disease is added or removed by hand. The two departures are CODE_EDIT and ENDPOINT, each with its reason (both
Robert, 16 Dec 2026).
FinnGen's variants of an endpoint (primary care added, controls narrowed) are not used.

  python3 -I scripts/build_indicator_list.py --refs refs --gwas /mnt/sdg/robert/ardmr/GWAS --out map_draft
"""
import argparse, csv, os, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import code_sets as X  # noqa: E402

MIN_OVERLAP, MIN_WITHIN = 0.5, 0.75
VARIANTS = ("_INCLAVO", "_EXMORE", "_WIDE", "_STRICT")
# Left out wherever GBD files them, subtypes included (Robert's four criteria, 16 Dec 2026)
EXCLUDED = {
    "an infection": {"Bacterial skin diseases", "Fungal skin diseases", "Endocarditis"},  # filed by organ; GBD's endocarditis is infective
    "a symptom or sign": {"Pruritus", "Low back pain", "Neck pain"},
    "defined by an exposure": {"Pneumoconiosis", "Decubitus ulcer", "Contact dermatitis",   # silicosis, asbestosis, coal workers' lung; pressure; contact
                               "Cirrhosis and other chronic liver diseases"},               # GBD's subtypes are named by their cause: alcohol, hepatitis C, other
    "a medical procedure or its after-effect": {"Adverse effects of medical treatment"},   # past treatment, implants, absent organs; GBD files it with injuries, so it is out already
}
# cause -> (3-character codes left out of GBD's list, reason)
CODE_EDIT = {"Chronic kidney disease": ({"N17"}, "GBD's list includes acute kidney injury (N17), which is not chronic kidney disease")}
# cause -> (FinnGen endpoint, release, reason)
ENDPOINT = {"Lower extremity peripheral arterial disease": ("I9_PAD", 13,
            "release 12 has no phenotype for the disease: its best match by codes (I73) holds 3,153 cases because Finnish "
            "hospitals code it I70.2; release 13's peripheral artery disease covers both (Robert, 15 Dec 2026)")}


def excluded(r):
    """Why a cause is left out, or None. A subtype goes with its disease: cellulitis is a bacterial skin disease."""
    return next((why for why, names in EXCLUDED.items() if {r["name"], r["parent3"]} & names), None)


def is_other(name):
    return name.startswith("Other ")


def group_causes(rows):
    """Listed causes -> {indicator: set of listed causes it stands for}, steps 2 and 3."""
    listed = {r["name"]: r for r in rows if r["selected"] == "TRUE"}
    main = {n for n, r in listed.items() if r["level"] == "3" and not is_other(n)}
    out = {}
    for n, r in listed.items():
        if r["group"] != "Non-communicable diseases" or r["level"] == "2" or excluded(r):
            continue
        key = n if n in main else r["parent3"] if r["level"] == "4" and r["parent3"] in main else None if is_other(n) else n
        if key:
            out.setdefault(key, set()).add(n)
    return out


def icd_leaves(text, leaves):
    """GBD code list ("I35-I35.9, I27.0") -> leaves; used where the approved code map has no entry."""
    return set().union(*[X.to_leaves(tok.strip().split("-")[0], leaves) for tok in (text or "").split(",") if tok.strip()])


def choose(target, endpoints, w, published):
    """Best endpoint by overlap among plain endpoints, and whether it passes both thresholds."""
    plain = {n: e for n, e in endpoints.items() if not n.endswith(VARIANTS)}
    ranked = X.best(target, plain, w, 0, "neff12", (published,)) if target else []
    if not ranked:
        return None, None, False
    _, name, o, _ = ranked[0]
    return name, o, passes(o)


def passes(o):
    return o["jw"] >= MIN_OVERLAP and o["precision"] >= MIN_WITHIN


def main():
    ap = argparse.ArgumentParser()
    for x in ("--refs", "--gwas", "--out"):
        ap.add_argument(x, required=True)
    a = ap.parse_args()
    rows = X.read_tsv(os.path.join(a.out, "gbd_causes.tsv"))
    by = {r["name"]: r for r in rows}
    leaves, w, _ = X.load_universe(a.gwas)
    units = X.load_gbd_units(a.gwas, leaves)
    fg, _ = X.load_finngen(a.refs, leaves, also_r13=[e for e, rel, _ in ENDPOINT.values() if rel == 13])
    r13 = {e for e, rel, _ in ENDPOINT.values() if rel == 13}
    published = {r["fg_phenotype"]: X.phe_norm(r["mvp_phenotype"]) for r in X.read_tsv(os.path.join(a.refs, "FinnGen_R12_MVP_UKBB_mapping.tsv"))}
    groups = group_causes(rows)
    cols = ["indicator", "gbd_level", "gbd_group", "stands_for", "age_trend_tau", "age_trend_q", "prop_countries", "n_icd10", "candidate",
            "why", "finngen_endpoint", "finngen_name", "finngen_release", "sex", "overlap", "cause_captured", "endpoint_within_cause",
            "fg_cases", "fg_controls", "fg_neff", "mvp_phecode_published"]
    out = []
    for k, members in groups.items():
        target = set().union(*[units[n]["codes"] if n in units else icd_leaves(by[n]["icd10_hospital"], leaves) for n in members])
        note = ""
        if k in CODE_EDIT:
            drop, note = CODE_EDIT[k]
            target = {c for c in target if c[:3] not in drop}
        g = by[k]
        row = dict(indicator=k, gbd_level=g["level"], gbd_group=g["parent2"], stands_for="; ".join(sorted(members - {k})), age_trend_tau=g["tau"],
                   age_trend_q=g["q"], prop_countries=g["prop_countries"], n_icd10=len(target), candidate="no")
        if k in ENDPOINT:
            ep, rel, note = ENDPOINT[k]
            o = X.overlap(target, fg[ep]["codes"], w)
            ok = passes(o)
        else:
            ep, o, ok = choose(target, {n: e for n, e in fg.items() if n not in r13}, w, published)
        if not target:
            row["why"] = "GBD gives no ICD-10 codes for it"
        elif not ok:
            row["why"] = "no FinnGen phenotype matches it" + (
                "; the nearest, %s, overlaps %.2f with %.0f%% inside the cause" % (fg[ep]["name"], o["jw"], 100 * o["precision"]) if ep else "")
        else:
            e = fg[ep]
            row.update(candidate="yes", why=note, finngen_endpoint=ep, finngen_name=e["name"], finngen_release=13 if ep in r13 else 12, sex=e["sex"],
                       overlap="%.2f" % o["jw"], cause_captured="%.2f" % o["recall"], endpoint_within_cause="%.2f" % o["precision"],
                       fg_cases="%d" % e["cases12"], fg_controls="%d" % e["controls12"], fg_neff="%d" % e["neff12"],
                       mvp_phecode_published=published.get(ep, ""))
        out.append(row)
    out.sort(key=lambda r: (r["candidate"] != "yes", -float(r.get("fg_neff") or 0), r["indicator"]))
    used = [r["finngen_endpoint"] for r in out if r["candidate"] == "yes"]
    if len(set(used)) != len(used):
        sys.exit("one FinnGen phenotype stands for two causes: %s" % sorted({e for e in used if used.count(e) > 1}))
    with open(os.path.join(a.out, "indicator_list.tsv"), "w", newline="") as f:
        wr = csv.DictWriter(f, cols, delimiter="\t", restval="")
        wr.writeheader()
        wr.writerows(out)
    listed = [r for r in rows if r["selected"] == "TRUE"]
    ncd = [r for r in listed if r["group"] == "Non-communicable diseases"]
    left, steps = ncd, []
    for why in EXCLUDED:
        left = [r for r in left if excluded(r) != why]
        steps.append("not %s %d" % (why, len(left)))
    print("tested %d | trend %d | in >=95%% of countries %d | non-communicable %d | %s | diseases, not broad groups %d" %
          (len(rows), sum(r["trend"] == "TRUE" for r in rows), len(listed), len(ncd), " | ".join(steps), sum(r["level"] != "2" for r in left)))
    print("not an 'other' category %d | at the main disease level %d | with ICD-10 codes %d | with a FinnGen phenotype %d" %
          (sum(map(len, groups.values())), len(groups), sum(r["n_icd10"] > 0 for r in out), len(used)))


if __name__ == "__main__":
    main()
