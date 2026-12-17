#!/usr/bin/env python3
"""UK Biobank definitions of the model's 19 diseases for the replication GWAS (plan 2.2, decision 29): each FinnGen endpoint's own
ICD-10 list, read exactly as in the matching (code_sets.load_finngen: hospital-discharge codes, included endpoints, exclusions;
cancer-registry topography where no hospital code is given), expanded to every UK Biobank coding-19 code it covers. A 3-character
code with sub-codes belongs to an endpoint only when all its sub-codes do. No UK Biobank participant data are read.
  python3 -I nonukb/scripts/build_ukb_indicator_map.py --refs ../refs --gwas /mnt/sdg/robert/ardmr/GWAS \
      --endpoints "$(Rscript --vanilla -e 'cat(readRDS("../output/bothsex_meta/cfa/model_spec.rds")$general_traits, sep = ",")')" \
      --labels nonukb/map_draft/disease_labels.tsv --indicators nonukb/map_draft/indicator_list.tsv --out nonukb/map_draft
-> ukb_indicator_map.tsv (code, cause_id, cause, n_causes; the format of ukb_outcome_map.tsv) and ukb_indicator_endpoints.tsv.
"""
import argparse, collections, csv, os, re, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import code_sets as X

NOT_REPRODUCED = ("KELA_REIMB", "KELA_ATC", "KELA_VNRO", "OPER_NOM", "OPER_HL", "OPER_HP1", "OPER_HP2", "CONDITIONS", "PRE_CONDITIONS", "OUTPAT_ICD")


def expand(leafset, codes, kids):
    """Coding-19 codes covered by a set of 4-character (or childless 3-character) leaves."""
    out = set()
    for c in codes:
        if len(c) >= 4:
            if c[:4] in leafset:
                out.add(c)
        elif c in leafset or (kids.get(c) and all(k in leafset for k in kids[c])):
            out.add(c)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--refs", required=True); ap.add_argument("--gwas", required=True)
    ap.add_argument("--endpoints", required=True, help="the model's diseases, comma-separated FinnGen endpoints")
    ap.add_argument("--labels", required=True, help="TSV with columns finngen_endpoint, label")
    ap.add_argument("--indicators", required=True, help="indicator_list.tsv: which endpoints come from FinnGen release 13")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    lab = {r["finngen_endpoint"]: r["label"] for r in X.read_tsv(a.labels)}
    spec = [{"endpoint": e, "label": lab[e]} for e in a.endpoints.split(",") if e]
    leaves, _, _ = X.load_universe(a.gwas)
    r13 = [r["finngen_endpoint"] for r in X.read_tsv(a.indicators) if r["finngen_release"] == "13" and r["finngen_endpoint"] in a.endpoints.split(",")]
    fg, bad = X.load_finngen(a.refs, leaves, also_r13=r13)  # as in the matching
    if bad:
        sys.exit(f"unparsed FinnGen patterns: {bad[:5]}")
    cod = X.read_tsv(os.path.join(a.gwas, "reference", "icd10_coding19.csv"), ",", csv.QUOTE_MINIMAL)
    codes = sorted({r["code"] for r in cod if re.match(r"^[A-Z][0-9]{2}", r["code"])})
    kids = collections.defaultdict(list)
    for c in codes:
        if len(c) == 4:
            kids[c[:3]].append(c)
    defs = {r["NAME"]: r for r in X.read_tsv(os.path.join(a.refs, "finngen_endpoints_DF12_2023-05-17_public.tsv")) if r.get("NAME")}

    def tree(name, seen=()):  # the endpoint and every endpoint it includes
        r = defs.get(name)
        if r is None or name in seen:
            return []
        out = [r]
        for child in re.split(r"[|,;\s]+", (r.get("INCLUDE") or "").strip()):
            if child and child != "$!$":
                out += tree(child, seen + (name,))
        return out

    rows, ends = [], []
    for s in spec:
        e = s["endpoint"]
        if e not in fg or not fg[e]["codes"]:
            sys.exit(f"{e}: no FinnGen ICD-10 list")
        mine = expand(fg[e]["codes"], codes, kids)
        rows += [(c, e, s["label"]) for c in sorted(mine)]
        base = e if e in defs else re.sub(r"_(EXALLC|WIDE|EXMORE|STRICT)$", "", e)
        left = sorted({k for r in tree(base) for k in NOT_REPRODUCED if (r.get(k) or "").strip() not in ("", "$!$")})
        ends.append({"endpoint": e, "label": s["label"], "sex": fg[e]["sex"], "n_codes": len(mine),
                     "n_categories": len({c[:3] for c in mine}), "categories": " ".join(sorted({c[:3] for c in mine})),
                     "finngen_parts_not_reproduced": " ".join(left)})
    n_by_code = collections.Counter(c for c, _, _ in rows)
    os.makedirs(a.out, exist_ok=True)
    with open(os.path.join(a.out, "ukb_indicator_map.tsv"), "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n"); w.writerow(["code", "cause_id", "cause", "n_causes"])
        w.writerows((c, e, lab, n_by_code[c]) for c, e, lab in rows)
    with open(os.path.join(a.out, "ukb_indicator_endpoints.tsv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(ends[0]), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(ends)
    print(f"{len(ends)} endpoints, {len(rows)} code rows, {sum(v > 1 for v in n_by_code.values())} codes in two or more endpoints")


if __name__ == "__main__":
    main()
