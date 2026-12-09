#!/usr/bin/env python3
"""Draft crosswalk: GBD age-related-disease unit -> ICD-10 -> FinnGen endpoint / MVP phecode /
ICD-10 3-character code (Pan-UKB) / UKB replication phenotype.

DRAFT for the plan in ../PLAN.md (section 4). It ranks candidates by ICD-10 code-set overlap,
the first criterion FinnGen used to pair its endpoints with MVP phecodes
(refs/README_mvp_ukbb.txt). The production version (plan phase 1) replaces the code-frequency
weights with participant-level overlap in UK Biobank and is reviewed by hand before freezing.

Standard library only. Run:
  python3 -I scripts/build_draft_crosswalk.py \
      --refs refs --gwas /mnt/sdg/robert/ardmr/GWAS --gsem /mnt/sdg/robert/ardmr/GSEM --out map_draft
"""
import argparse, csv, os, re, sys, collections

csv.field_size_limit(10 ** 9)


def read_tsv(path, delim="\t", quoting=csv.QUOTE_NONE):
    with open(path, encoding="utf-8", errors="replace", newline="") as f:
        return list(csv.DictReader(f, delimiter=delim, quoting=quoting))


def num(x, default=None):
    try:
        return float(x)
    except (TypeError, ValueError):
        return default


def neff(cases, controls):
    if not cases or not controls or cases <= 0 or controls <= 0:
        return None
    return 4.0 * cases * controls / (cases + controls)


# ---------------------------------------------------------------------------------------------
# ICD-10 universe: UKB coding 19 at 4-character resolution (3-character codes without children
# stay as they are), weighted by the number of UKB participants carrying the code in field 41270.
# ---------------------------------------------------------------------------------------------
def load_universe(gwas):
    cod = read_tsv(os.path.join(gwas, "reference", "icd10_coding19.csv"), ",", csv.QUOTE_MINIMAL)
    leaves, title = set(), {}
    for r in cod:
        c = r["code"]
        if not re.match(r"^[A-Z][0-9]{2}", c):
            continue
        if len(c) == 3:
            title[c] = r["title"]
            if r["has_kids"].upper() != "TRUE":
                leaves.add(c)
        elif len(c) >= 4:
            leaves.add(c[:4])
    w = collections.defaultdict(float)
    cnt = read_tsv(os.path.join(gwas, "phenotype", "summary", "icd10_code_counts_by_sex.csv"), ",",
                   csv.QUOTE_MINIMAL)

    def cell(x):  # suppressed small cells ("<5") count as 2
        return 2.0 if x.startswith("<") else (num(x, 0.0) or 0.0)

    for r in cnt:
        c = r["code"]
        key = c[:4] if len(c) >= 4 else c
        w[key] += cell(r["n_full_f"]) + cell(r["n_full_m"])
    return leaves, w, title


def to_leaves(code, leaves):
    """UKB/WHO code -> set of universe leaves (4-char truncation; bare 3-char -> its children)."""
    c = code.replace(".", "").strip().upper()
    if len(c) >= 4:
        return {c[:4]} if c[:4] in leaves else set()
    if c in leaves:
        return {c}
    return {x for x in leaves if x.startswith(c)}


# ---------------------------------------------------------------------------------------------
# GBD units from the approved (frozen) UKB code map
# ---------------------------------------------------------------------------------------------
def load_gbd_units(gwas, leaves):
    cm = read_tsv(os.path.join(gwas, "codelist", "approved", "codemap_approved_bothsex.csv"), ",",
                  csv.QUOTE_MINIMAL)
    units = collections.OrderedDict()
    for r in cm:
        names, ids = r["unit"].split("|"), str(r["unit_id"]).split("|")
        for i, nm in enumerate(names):  # a shared code counts for every unit it maps to
            u = units.setdefault(nm, {"unit_id": ids[i] if i < len(ids) else "", "level": "",
                                      "codes": set()})
            if len(names) == 1:
                u["unit_id"], u["level"] = r["unit_id"], r["unit_level"]
            c = r["code"]
            if len(c) >= 4:
                if c[:4] in leaves:
                    u["codes"].add(c[:4])
            elif c in leaves:
                u["codes"].add(c)
    meta = {r["unit"]: r for r in read_tsv(os.path.join(gwas, "codelist", "units_bothsex.csv"), ",",
                                           csv.QUOTE_MINIMAL)}
    for name, u in units.items():
        m = meta.get(name, {})
        u["parent2"] = m.get("parent2", "")
        u["residual"] = m.get("residual", "")
        u["level"] = u["level"] or m.get("level", "")
    return units


# ---------------------------------------------------------------------------------------------
# FinnGen endpoints: hospital-discharge ICD-10 regex (+ recursive INCLUDE, - exclusions);
# cancer endpoints fall back to the cancer-registry topography code.
# ---------------------------------------------------------------------------------------------
def load_finngen(refs, leaves):
    rows = read_tsv(os.path.join(refs, "finngen_endpoints_DF12_2023-05-17_public.tsv"))
    defs = {r["NAME"]: r for r in rows if r.get("NAME")}
    leaf_list = sorted(leaves)
    cache, bad = {}, []

    def rx_set(pattern):
        p = (pattern or "").strip()
        if p in ("", "$!$", "ANY"):
            return set()
        p = p.replace("%", "").replace("&", "|")
        try:
            rx = re.compile("(?:" + p + ")")
        except re.error:
            bad.append(pattern)
            return set()
        return {c for c in leaf_list if rx.match(c)}

    def codes(name, stack=()):
        if name in cache:
            return cache[name]
        r = defs.get(name)
        if r is None or name in stack:
            return set()
        s = rx_set(r.get("HD_ICD_10"))
        if not s:
            s = rx_set(r.get("CANC_TOPO"))
        s -= rx_set(r.get("HD_ICD_10_EXCL"))
        inc = (r.get("INCLUDE") or "").strip()
        if inc and inc != "$!$":
            for child in re.split(r"[|,;\s]+", inc):
                if child:
                    s |= codes(child, stack + (name,))
        cache[name] = s
        return s

    def base(name):
        for suf in ("_EXALLC", "_WIDE", "_EXMORE", "_STRICT"):
            if name not in defs and name.endswith(suf):
                return name[: -len(suf)]
        return name

    man13 = {r["phenocode"]: r for r in read_tsv(os.path.join(refs, "finngen_R13_manifest.tsv"))}
    eps = {}
    for r in read_tsv(os.path.join(refs, "finngen_R12_manifest.tsv")):
        nm = r["phenocode"]
        cs = codes(base(nm))
        ca, co = num(r["num_cases"]), num(r["num_controls"])
        r13 = man13.get(nm) or man13.get(nm.replace("_EXALLC", "_WIDE"))
        eps[nm] = {"name": r["phenotype"], "codes": cs, "cases12": ca, "controls12": co,
                   "neff12": neff(ca, co), "cases13": num(r13["num_cases"]) if r13 else None,
                   "defined": base(nm) in defs}
    return eps, bad


# ---------------------------------------------------------------------------------------------
# Phecodes (Phecode Map 1.2, WHO ICD-10 version) with roll-up, and MVP European counts
# ---------------------------------------------------------------------------------------------
def load_phecodes(refs, leaves):
    roll = collections.defaultdict(set)
    for r in read_tsv(os.path.join(refs, "phewas_pkg__phecode_rollup_map.tsv")):
        roll[r["code"]].add(r["phecode_unrolled"])
    sets = collections.defaultdict(set)
    pm = read_tsv(os.path.join(refs, "phewas_pkg__phecode_map_icd10.tsv"))
    explicit = set()
    for r in pm:
        c = r["code"].replace(".", "")
        if len(c) >= 4:
            explicit |= to_leaves(c, leaves)
    for r in pm:
        c = r["code"].replace(".", "")
        lv = to_leaves(c, leaves)
        if len(c) == 3:
            lv = {x for x in lv if x == c or x not in explicit}
        for p in roll.get(r["phecode"], {r["phecode"]}):
            sets[p] |= lv
    info = {r["phecode"]: r["description"] for r in read_tsv(os.path.join(refs, "phewas_pkg__pheinfo.tsv"))}
    mvp = {}
    for r in read_tsv(os.path.join(refs, "mvp_gwphewas_GIA_counts_20240719.tsv")):
        if r["Category"] != "PheCodes":
            continue
        pc = r["Trait"].replace("Phe_", "").replace("_", ".")
        ca, co = num(r["num_cases.EUR"]), num(r["num_controls.EUR"])
        # phecodes the VA withheld from dbGaP (all "Mental Disorders", which includes dementia)
        if ca is None or r["dbgap_cat.EUR"] != "NOT_SENSITIVE" or r["dbgap_cat.pheno"] != "NOT_SENSITIVE":
            continue
        mvp[pc] = {"trait": r["Trait"], "name": r["Description"], "cases": ca, "controls": co,
                   "neff": neff(ca, co), "codes": sets.get(pc, set())}
    return mvp, info


def overlap(a, b, w):
    if not a or not b:
        return None
    inter, union = a & b, a | b
    wi, wu = sum(w.get(c, 0.0) for c in inter), sum(w.get(c, 0.0) for c in union)
    wa, wb = sum(w.get(c, 0.0) for c in a), sum(w.get(c, 0.0) for c in b)
    return {"j": len(inter) / len(union), "jw": wi / wu if wu else 0.0,
            "recall": wi / wa if wa else 0.0, "precision": wi / wb if wb else 0.0}


def best(target, cands, w, min_neff, key_neff, prefer=()):
    """Candidates ranked by weighted Jaccard; within 0.02 of the top, prefer names in `prefer`
    (published pairings), then the larger effective sample size."""
    out = []
    for nm, c in cands.items():
        if (c.get(key_neff) or 0) < min_neff:
            continue
        o = overlap(target, c["codes"], w)
        if o and o["jw"] > 0:
            out.append([o["jw"], nm, o, c.get(key_neff) or 0])
    if not out:
        return out
    top = max(t[0] for t in out)
    out.sort(key=lambda t: (0 if t[0] >= top - 0.02 else 1,
                            -sum(t[1] in p for p in prefer) if t[0] >= top - 0.02 else 0,
                            -t[3] if t[0] >= top - 0.02 else -t[0], t[1]))
    return out


def phe_norm(x):
    """FinnGen's mapping file drops leading zeros of phecodes ("8.5" for 008.5)."""
    x = (x or "").strip()
    if x in ("", "NA"):
        return ""
    a, _, b = x.partition(".")
    return a.zfill(3) + ("." + b if b else "")


def fmt(x, d=2):
    return "" if x is None else ("%." + str(d) + "f") % x


def fmt_int(x):
    return "" if x is None else "%d" % round(x)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--refs", required=True)
    ap.add_argument("--gwas", required=True)
    ap.add_argument("--gsem", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--min-neff", type=float, default=5000.0)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    leaves, w, title = load_universe(a.gwas)
    units = load_gbd_units(a.gwas, leaves)
    fg, bad = load_finngen(a.refs, leaves)
    mvp, pheinfo = load_phecodes(a.refs, leaves)
    fg_mvp = {r["fg_phenotype"]: r for r in read_tsv(os.path.join(a.refs, "FinnGen_R12_MVP_UKBB_mapping.tsv"))}
    fg_ukb = {r["fg_phenotype"]: r for r in read_tsv(os.path.join(a.refs, "finngen_R12_meta_analysis_mapping_with_definitions.tsv"))}
    panukb = {}
    pm = os.path.join(a.gsem, "manifest", "panukb_phenotype_manifest.csv")
    if os.path.exists(pm):
        for r in read_tsv(pm, ",", csv.QUOTE_MINIMAL):
            if r.get("trait_type") == "icd10" and r.get("pheno_sex") == "both_sexes":
                ca, co = num(r.get("n_cases_EUR")), num(r.get("n_controls_EUR"))
                panukb[r["phenocode"]] = {"cases": ca, "neff": neff(ca, co), "h2z": num(r.get("sldsc_25bin_h2_z_EUR"))}

    sys.stderr.write("universe leaves %d | GBD units %d | FinnGen R12 endpoints %d (%d with an ICD-10 set; %d bad regex) | "
                     "MVP EUR phecodes %d (%d with an ICD-10 set) | FinnGen-MVP pairs %d | FinnGen-UKB pairs %d\n" %
                     (len(leaves), len(units), len(fg), sum(bool(e["codes"]) for e in fg.values()), len(bad),
                      len(mvp), sum(bool(p["codes"]) for p in mvp.values()), len(fg_mvp), len(fg_ukb)))

    def describe_fg(tgt):
        """Best FinnGen R12 endpoint for an ICD-10 code set, with its published MVP and UKB partners."""
        bf = best(tgt, fg, w, a.min_neff, "neff12", prefer=(fg_mvp, fg_ukb))
        d = {}
        if not bf:
            return d, None
        jw, ep, o, _ = bf[0]
        e = fg[ep]
        d.update(finngen_endpoint=ep, finngen_name=e["name"], fg_jaccard_w=fmt(jw), fg_recall=fmt(o["recall"]),
                 fg_precision=fmt(o["precision"]), fg_cases_R12=fmt_int(e["cases12"]), fg_cases_R13=fmt_int(e["cases13"]),
                 fg_neff_R12=fmt_int(e["neff12"]),
                 finngen_alt="; ".join("%s (%.2f)" % (t[1], t[0]) for t in bf[1:3]))
        ne = e["neff12"] or 0.0
        pub = fg_mvp.get(ep)
        if pub:
            ca, co = num(pub["MVP_EUR_n_cases"]), num(pub["MVP_EUR_n_controls"])
            d.update(mvp_phecode_fg_published=phe_norm(pub["mvp_phenotype"]), mvp_cases_EUR=fmt_int(ca),
                     mvp_neff_EUR=fmt_int(neff(ca, co)))
            ne += neff(ca, co) or 0.0
        ukb = fg_ukb.get(ep) or (pub if pub and pub.get("ukbb_phenotype") not in (None, "", "NA") else None)
        if ukb:
            d.update(ukb_replication_pheno=ukb["ukbb_phenotype"], ukb_cases=ukb["ukbb_n_cases"])
        d["discovery_neff_sum"] = fmt_int(ne)
        return d, jw

    def describe_mvp(tgt):
        bm = best(tgt, mvp, w, a.min_neff, "neff")
        if not bm:
            return {}
        jw, pc, o, _ = bm[0]
        return dict(mvp_phecode_own=pc, mvp_own_name=mvp[pc]["name"], mvp_own_jaccard_w=fmt(jw),
                    mvp_own_neff_EUR=fmt_int(mvp[pc]["neff"]))

    # ---------------- Table 1: one row per GBD unit ----------------
    cols = ["gbd_unit", "gbd_unit_id", "gbd_level", "gbd_parent_l2", "residual_unit", "n_icd10_codes",
            "icd10_3char_top", "n_icd10_3char",
            "finngen_endpoint", "finngen_name", "fg_jaccard_w", "fg_recall", "fg_precision",
            "fg_cases_R12", "fg_cases_R13", "fg_neff_R12", "finngen_alt",
            "mvp_phecode_fg_published", "mvp_cases_EUR", "mvp_neff_EUR",
            "mvp_phecode_own", "mvp_own_name", "mvp_own_jaccard_w", "mvp_own_neff_EUR",
            "ukb_replication_pheno", "ukb_cases", "discovery_neff_sum", "tier"]
    rows1 = []
    for name, u in units.items():
        tgt = u["codes"]
        wt = sum(w.get(c, 0.0) for c in tgt)
        cats = collections.Counter()
        for c in tgt:
            cats[c[:3]] += w.get(c, 0.0)
        top = ", ".join("%s (%d%%)" % (k, round(100 * v / wt)) for k, v in cats.most_common(3) if wt > 0)
        row = dict.fromkeys(cols, "")
        row.update(gbd_unit=name, gbd_unit_id=u["unit_id"], gbd_level=u["level"], gbd_parent_l2=u["parent2"],
                   residual_unit=u["residual"], n_icd10_codes=len(tgt), icd10_3char_top=top, n_icd10_3char=len(cats))
        d, jw = describe_fg(tgt)
        row.update(d)
        row.update(describe_mvp(tgt))
        fj = jw or 0.0
        row["tier"] = ("A" if fj >= 0.8 else "B" if fj >= 0.5 else "C" if fj > 0 else "D")
        rows1.append(row)
    with open(os.path.join(a.out, "gbd_unit_crosswalk_draft.tsv"), "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=cols, delimiter="\t")
        wr.writeheader()
        wr.writerows(rows1)

    # ---------------- Table 2: one row per ICD-10 3-character category in the ARD map ----------------
    prev, prev34 = set(), set()
    hq = os.path.join(a.gsem, "output", "bothsex", "ldsc", "h2_qc.csv")
    if os.path.exists(hq):
        prev = {r["trait"] for r in read_tsv(hq, ",", csv.QUOTE_MINIMAL)}
    ind = os.path.join(a.gsem, "manifest", "indicator_gbd_causes.tsv")
    if os.path.exists(ind):
        prev34 = {r["icd10"] for r in read_tsv(ind)}
    cat_units = collections.defaultdict(set)
    for name, u in units.items():
        for c in u["codes"]:
            cat_units[c[:3]].add(name)
    cols2 = ["icd10_3char", "title", "gbd_units", "ukb_participants_41270", "panukb_cases_EUR", "panukb_neff_EUR",
             "panukb_h2_z", "ukb_gsem_2026",
             "finngen_endpoint", "finngen_name", "fg_jaccard_w", "fg_cases_R12", "fg_neff_R12",
             "mvp_phecode_fg_published", "mvp_neff_EUR", "mvp_phecode_own", "mvp_own_name", "mvp_own_jaccard_w",
             "ukb_replication_pheno", "discovery_neff_sum"]
    rows2 = []
    for cat in sorted(set(cat_units) | prev):
        tgt = {c for c in leaves if c.startswith(cat)}
        wt = sum(w.get(c, 0.0) for c in tgt)
        pk = panukb.get(cat, {})
        if (pk.get("neff") or 0) < a.min_neff and cat not in prev:
            continue
        row = dict.fromkeys(cols2, "")
        row.update(icd10_3char=cat, title=title.get(cat, ""), gbd_units=" | ".join(sorted(cat_units.get(cat, []))),
                   ukb_participants_41270=fmt_int(wt), panukb_cases_EUR=fmt_int(pk.get("cases")),
                   panukb_neff_EUR=fmt_int(pk.get("neff")), panukb_h2_z=fmt(pk.get("h2z")),
                   ukb_gsem_2026=("indicator (34)" if cat in prev34 else "entered LDSC (43)" if cat in prev else ""))
        d, jw = describe_fg(tgt)
        row.update({k: v for k, v in d.items() if k in cols2})
        row.update({k: v for k, v in describe_mvp(tgt).items() if k in cols2})
        rows2.append(row)
    with open(os.path.join(a.out, "icd10_3char_crosswalk_draft.tsv"), "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=cols2, delimiter="\t")
        wr.writeheader()
        wr.writerows(rows2)

    # ---------------- Summary ----------------
    def n(pred):
        return sum(1 for r in rows1 if pred(r))
    nonres = [r for r in rows1 if r["residual_unit"].upper() != "TRUE"]
    lines = ["GBD both-sex ARD units: %d (%d specific causes, %d residual level-2 units)" %
             (len(rows1), len(nonres), len(rows1) - len(nonres)),
             "tier A (weighted Jaccard >= 0.8 with a FinnGen R12 endpoint, Neff >= %d): %d" % (a.min_neff, n(lambda r: r["tier"] == "A")),
             "tier B (0.5-0.8): %d" % n(lambda r: r["tier"] == "B"),
             "tier C (< 0.5; endpoint is a component or a superset): %d" % n(lambda r: r["tier"] == "C"),
             "tier D (no endpoint with Neff >= %d): %d" % (a.min_neff, n(lambda r: r["tier"] == "D")),
             "tier A+B with a FinnGen-published MVP phecode: %d" % n(lambda r: r["tier"] in "AB" and r["mvp_phecode_fg_published"]),
             "tier A+B with a FinnGen-published UKB phenotype: %d" % n(lambda r: r["tier"] in "AB" and r["ukb_replication_pheno"]),
             "tier A+B with FinnGen Neff >= 20,000: %d" % n(lambda r: r["tier"] in "AB" and (num(r["fg_neff_R12"], 0) or 0) >= 20000),
             "ICD-10 3-char table: %d categories (Pan-UKB EUR Neff >= %d or in the 2026 UKB run); close FinnGen match (>= 0.8): %d" %
             (len(rows2), a.min_neff, sum(1 for r in rows2 if (num(r["fg_jaccard_w"], 0) or 0) >= 0.8)),
             "  of the 34 indicators of the 2026 UKB model: %d with a close FinnGen match, %d of those with a published MVP phecode" %
             (sum(1 for r in rows2 if r["ukb_gsem_2026"].startswith("indicator") and (num(r["fg_jaccard_w"], 0) or 0) >= 0.8),
              sum(1 for r in rows2 if r["ukb_gsem_2026"].startswith("indicator") and (num(r["fg_jaccard_w"], 0) or 0) >= 0.8 and r["mvp_phecode_fg_published"]))]
    with open(os.path.join(a.out, "crosswalk_draft_summary.txt"), "w") as f:
        f.write("\n".join(lines) + "\n")
    sys.stderr.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
