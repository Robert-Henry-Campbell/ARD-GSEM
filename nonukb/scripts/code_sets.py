#!/usr/bin/env python3
"""ICD-10 code sets and the overlap rule that matches phenotypes across GBD, FinnGen, MVP and All of Us.

overlap(): intersection over union of two code sets, the measure FinnGen used to pair its endpoints with MVP
phecodes (refs/README_mvp_ukbb.txt; its bar was higher, see mapping.md), each code weighted by how often it is recorded: aggregate counts of UK
Biobank hospital diagnoses from the GWAS project. Without the weights, rare sub-codes count as much as common
ones and the picks go wrong (stroke -> intracerebral haemorrhage). No UK Biobank genotype, GWAS or model
result is read. Standard library only; imported by build_indicator_list.py and match_cohorts.py.
"""
import csv, os, re, collections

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
def load_finngen(refs, leaves, also_r13=()):
    """Release 12 endpoints -> name, ICD-10 set, cases, controls, Neff; `also_r13` adds endpoints of release 13."""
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
    for nm in also_r13:
        r = man13[nm]
        ca, co = num(r["num_cases"]), num(r["num_controls"])
        eps[nm] = {"name": r["phenotype"], "codes": codes(base(nm)), "cases12": ca, "controls12": co, "neff12": neff(ca, co),
                   "cases13": ca, "defined": base(nm) in defs}
    for nm, e in eps.items():
        e["sex"] = {"1": "male", "2": "female"}.get((defs.get(base(nm), {}).get("SEX") or "").strip(), "both")
    return eps, bad


def us_groups(pairs, leaves):
    """(ICD-10-CM code, group) pairs -> {group: {4-character code: share}}. US codes run to 7 characters; each
    4-character code counts by the share of its most detailed sub-codes that belong to the group, so one
    sub-code (history of pancreatic cancer, Z85.07) does not bring in its whole parent (history of any digestive
    cancer, Z85.0). Nothing is dropped but the chapter ranges ("G20-G26") some maps list beside the codes."""
    norm = [(c.replace(".", "").strip().upper(), g) for c, g in pairs if "-" not in c]
    codes = {c for c, _ in norm}
    parents = {c[:n] for c in codes for n in range(3, len(c))}
    leaf = lambda c: c[:4] if c[:4] in leaves else c[:3] if c[:3] in leaves else None
    total = collections.Counter(leaf(c) for c in codes - parents)
    inside = collections.defaultdict(lambda: collections.defaultdict(set))
    for c, g in norm:
        if c not in parents and leaf(c):
            inside[g][leaf(c)].add(c)
    return {g: {k: len(v) / total[k] for k, v in d.items()} for g, d in inside.items()}


# ---------------------------------------------------------------------------------------------
# Phecodes (Phecode Map 1.2) with roll-up, and MVP European counts. Two code lists per phecode: "codes" from the
# WHO ICD-10 map, "codes_us" from the ICD-10-CM map (what US hospitals record).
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
    us = us_groups([(r["code"], p) for r in read_tsv(os.path.join(refs, "phewas_pkg__phecode_map_us.tsv")) if r["vocabulary_id"] == "ICD10CM"
                      for p in roll.get(r["phecode"], {r["phecode"]})], leaves)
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
                   "neff": neff(ca, co), "codes": sets.get(pc, set()), "codes_us": us.get(pc, {})}
    return mvp, info


def overlap(a, b, w):
    """Weighted intersection over union (jw), share of a inside b (recall) and of b inside a (precision).
    a, b: sets of codes, or {code: share of the code that belongs}."""
    if not a or not b:
        return None
    a, b = (x if isinstance(x, dict) else dict.fromkeys(x, 1.0) for x in (a, b))
    tot = lambda f: sum(w.get(c, 0.0) * f(a.get(c, 0.0), b.get(c, 0.0)) for c in a.keys() | b.keys())
    both, either, wa, wb = tot(min), tot(max), tot(lambda x, _: x), tot(lambda _, y: y)
    return {"jw": both / either if either else 0.0, "recall": both / wa if wa else 0.0, "precision": both / wb if wb else 0.0}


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
