#!/usr/bin/env python3
"""Checks of the phenotype mapping, written to checks/ and discussed in mapping.md. Nothing here changes a match.

  mapping_finngen_pairs.tsv  known answer: FinnGen's published FinnGen-MVP pairs, scored and re-picked by our rule
  mapping_codes.tsv          every disease in every cohort: the codes a phenotype adds and leaves out (ICD-10 and
                             ICD-9), and the overlap and best match if codes are weighted by US frequency instead
  mapping_shared_codes.tsv   diseases that share codes within a cohort (a source of false genetic correlation)

US frequency: the MVP European case count of a code's most specific phecode. Counts of UK Biobank participants
weight the overlaps and are never written.

  python3 -I scripts/check_mapping.py --refs refs --gwas /mnt/sdg/robert/ardmr/GWAS --map map_draft --out checks
"""
import argparse, collections, csv, itertools, os, re, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import build_indicator_list as B, code_sets as X, match_cohorts as M  # noqa: E402

NO_COUNT = 250.0          # a phecode without a released European GWAS: fewer than 500 cases, or withheld


def pattern(name, defs, field, stack=()):
    """FinnGen's own code patterns for an endpoint, its included endpoints too."""
    r = defs.get(name) or defs.get(re.sub(r"_(EXALLC|WIDE|EXMORE|STRICT)$", "", name))
    if r is None or name in stack:
        return []
    p = (r.get(field) or "").strip()
    out = [] if p in ("", "$!$", "ANY") else [p.replace("%", "").replace("&", "|")]
    for c in re.split(r"[|,;\s]+", (r.get("INCLUDE") or "").strip()):
        if c and c != "$!$":
            out += pattern(c, defs, field, stack + (name,))
    return out


def matching(codes, patterns):
    """Codes a FinnGen definition covers. Finland's ICD-9 letter suffixes have no US counterpart and are dropped."""
    if not patterns:
        return set()
    rx = re.compile("(?:" + "|".join(sorted({re.sub(r"(?<=\d)[A-Z]", "", p) for p in patterns})) + ")")
    return {c for c in codes if rx.match(c)}


def detailed(codes):
    """Codes that no longer code refines."""
    return codes - {c[:n] for c in codes for n in range(3, len(c))}


def us_groups(rows, roll, code="code", group="phecode"):
    """{"ICD10CM"|"ICD9CM": {group: codes}}, rolled up to parent groups; chapter ranges left out."""
    g = {"ICD10CM": collections.defaultdict(set), "ICD9CM": collections.defaultdict(set)}
    for r in rows:
        if r["vocabulary_id"] in g and "-" not in r[code]:
            for p in roll.get(r[group], {r[group]}):
                g[r["vocabulary_id"]][p].add(r[code].replace(".", ""))
    return g


def profile(codes, leaf_of, size):
    """{most specific phecode: share of its codes present}."""
    d = collections.Counter(p for c in codes for p in leaf_of.get(c, ("none " + c[:3],)))
    return {p: n / size[p] for p, n in d.items()}


def us_overlap(a, b, cases):
    s = lambda f: sum(cases.get(p, NO_COUNT) * f(a.get(p, 0), b.get(p, 0)) for p in a.keys() | b.keys())
    return s(min) / s(max) if a or b else 0.0


def shared(groups):
    """[(a, b, shared four-character codes)] for every pair of diseases; groups: {disease: codes}."""
    out = []
    for a, b in itertools.combinations(groups, 2):
        s = sorted({c[:4] for c in groups[a] & groups[b]})
        if s:
            out.append((a, b, s))
    return out


def cats(codes, w=None, top=8):
    """Three-character categories, most codes (or most weight) first."""
    n = collections.Counter()
    for c in codes:
        n[c[:3]] += 1 if w is None else w.get(c, 0.0)
    k = [x for x, _ in sorted(n.items(), key=lambda x: (-x[1], x[0]))]
    return " ".join(k[:top]) + (" +%d" % (len(k) - top) if len(k) > top else "")


def write(path, cols, rows):
    with open(path, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(cols)
        w.writerows(rows)


def main():
    ap = argparse.ArgumentParser()
    for x in ("--refs", "--gwas", "--map", "--out"):
        ap.add_argument(x, required=True)
    a = ap.parse_args()
    ref = lambda *p: os.path.join(a.refs, *p)
    leaves, w, _ = X.load_universe(a.gwas)
    rows = [r for r in X.read_tsv(os.path.join(a.map, "candidate_cohorts.tsv")) if r["meets_floor"] == "yes"]
    fg, _ = X.load_finngen(a.refs, leaves, also_r13=[r["finngen_endpoint"] for r in rows if r["finngen_release"] == "13"])
    defs = {"12": {r["NAME"]: r for r in X.read_tsv(ref("finngen_endpoints_DF12_2023-05-17_public.tsv"))},
            "13": {r["NAME"]: r for r in X.read_tsv(ref("finngen_endpoints_DF13_2025-08-14_public.tsv"))}}
    mvp, info = X.load_phecodes(a.refs, leaves)

    # 1. FinnGen's published pairs
    who, us = ({p: m[c] for p, m in mvp.items()} for c in ("codes", "codes_us"))
    pairs = []
    for r in X.read_tsv(ref("FinnGen_R12_MVP_UKBB_mapping.tsv")):
        p, t = X.phe_norm(r["mvp_phenotype"]), fg.get(r["fg_phenotype"], {}).get("codes")
        if p in mvp and t:
            near = {q for q in mvp if t & (set(who[q]) | set(us[q]))}
            rk = M.rank(t, {q: who[q] for q in near}, {q: us[q] for q in near}, w)
            s = {x[1]: x[0] for x in rk}
            pairs.append([r["fg_phenotype"], p, "%.2f" % s.get(p, 0), rk[0][1] if rk else "", "%.2f" % (rk[0][0] if rk else 0),
                          next((i + 1 for i, x in enumerate(rk) if x[1] == p), "")])
    write(os.path.join(a.out, "mapping_finngen_pairs.tsv"), ["finngen_endpoint", "finngen_phecode", "our_score", "our_pick", "our_pick_score", "rank_of_finngen_pick"], pairs)
    print("FinnGen's pairs scored %d | same phecode picked %d | in our top three %d | scoring >= 0.5 %d" %
          (len(pairs), sum(p[1] == p[3] for p in pairs), sum(p[5] != "" and p[5] <= 3 for p in pairs), sum(float(p[2]) >= 0.5 for p in pairs)))

    # 2. Codes in and out, and the overlap at US frequencies
    roll = lambda rr: {k: {x["phecode_unrolled"] for x in v} for k, v in itertools.groupby(sorted(rr, key=lambda x: x["code"]), key=lambda x: x["code"])}
    m12, mx = X.read_tsv(ref("phewas_pkg__phecode_map_us.tsv")), M.read_csv(ref("phecodeX", "phecodeX_R_map.csv"))
    groups = {"MVP": us_groups(m12, roll(X.read_tsv(ref("phewas_pkg__phecode_rollup_map.tsv")))),
              "All of Us": us_groups(mx, roll(M.read_csv(ref("phecodeX", "phecodeX_R_rollup_map.csv"))))}
    with open(ref("allofus", "meta_phenos.txt"), encoding="utf-8") as f:
        analysed = {x.strip() for x in f}
    sex = {r["phecode"]: "male" if r["male_only"] == "TRUE" else "female" if r["female_only"] == "TRUE" else "both" for r in M.read_csv(ref("phecodeX", "phecodeX_R_sex.csv"))}
    label = {r["phenotype"]: r["description"] for r in M.read_csv(ref("phecodeX", "phecodeX_R_labels.csv"))}
    every = {v: detailed({r["code"].replace(".", "") for r in m12 + mx if r["vocabulary_id"] == v and "-" not in r["code"]}) for v in ("ICD10CM", "ICD9CM")}
    leaf_of, size = collections.defaultdict(set), collections.Counter()
    for r in m12:
        c = r["code"].replace(".", "")
        if r["vocabulary_id"] == "ICD10CM" and c in every["ICD10CM"]:
            leaf_of[c].add(r["phecode"])
    for c in every["ICD10CM"]:
        size.update(leaf_of.get(c, ("none " + c[:3],)))
    cases = {p: m["cases"] for p, m in mvp.items()}
    can = {"MVP": [p for p in mvp], "All of Us": [g for g in groups["All of Us"]["ICD10CM"] if g in analysed]}
    prof = {coh: {g: profile(groups[coh]["ICD10CM"][g] & every["ICD10CM"], leaf_of, size) for g in gs} for coh, gs in can.items()}

    causes = X.read_tsv(os.path.join(a.map, "gbd_causes.tsv"))
    members, by, units = B.group_causes(causes), {r["name"]: r for r in causes}, X.load_gbd_units(a.gwas, leaves)
    table, in_use, same = [], collections.defaultdict(dict), collections.Counter()
    for r in rows:
        k, ep = r["indicator"], r["finngen_endpoint"]
        t = fg[ep]["codes"]
        gbd = set().union(*[units[n]["codes"] if n in units else B.icd_leaves(by[n]["icd10_hospital"], leaves) for n in members[k]])
        table.append([k, "GBD to FinnGen", ep, fg[ep]["name"], "%.2f" % X.overlap({c for c in gbd if c[:3] not in B.CODE_EDIT.get(k, ((),))[0]}, t, w)["jw"],
                      cats(t - gbd, w), cats(gbd - t, w), "", "", "", "", ""])
        in_use["FinnGen"][k] = t
        ten, nine = (matching(every[v], pattern(ep, defs[r["finngen_release"]], f)) for v, f in (("ICD10CM", "HD_ICD_10"), ("ICD9CM", "HD_ICD_9")))
        pt = profile(ten, leaf_of, size)
        for coh, code, name, score in (("MVP", r["mvp_phecode"], r["mvp_name"], r["mvp_overlap"]), ("All of Us", r["allofus_phecodeX"], r["allofus_name"], r["allofus_overlap"])):
            ok = lambda g: coh == "MVP" or r["sex"] == "both" or sex.get(g) == r["sex"]
            best = sorted(((-us_overlap(pt, prof[coh][g], cases), g) for g in can[coh] if ok(g) and prof[coh][g].keys() & pt.keys()))[:1]
            if not code:
                continue
            g10, g9 = (groups[coh][v][code] & every[v] for v in ("ICD10CM", "ICD9CM"))
            in_use[coh][k] = g10
            same[coh, best[0][1] == code] += 1
            table.append([k, coh, code, name, score, cats(g10 - ten), cats(ten - g10), cats(g9 - nine), cats(nine - g9), "%.2f" % us_overlap(pt, prof[coh][code], cases),
                          best[0][1], (info if coh == "MVP" else label).get(best[0][1], "")])
    write(os.path.join(a.out, "mapping_codes.tsv"), ["indicator", "step", "code", "name", "overlap", "icd10_added", "icd10_left_out", "icd9_added", "icd9_left_out",
                                                    "overlap_us_frequency", "best_at_us_frequency", "best_name"], table)
    print("Same match at US code frequencies: MVP %d of %d | All of Us %d of %d" % tuple(x for c in ("MVP", "All of Us") for x in (same[c, True], same[c, True] + same[c, False])))

    # 3. Codes shared between diseases
    out = [[coh, x, y, len(s), " ".join(s)] for coh, g in in_use.items() for x, y, s in shared(g)]
    write(os.path.join(a.out, "mapping_shared_codes.tsv"), ["cohort", "disease_a", "disease_b", "n_four_character_codes", "codes"], out)
    print("Pairs sharing codes %d, of which more than one code: %s" % (len(out), "; ".join("%s, %s with %s (%d)" % tuple(x[:4]) for x in out if x[3] > 1) or "none"))


if __name__ == "__main__":
    main()
