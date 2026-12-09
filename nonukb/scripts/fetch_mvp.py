#!/usr/bin/env python3
"""Fetch single MVP gwPheWAS files (Verma et al. 2024) from dbGaP's public release, phs002453.

MVP ran the whole analysis twice (README in refs/mvp_gwphewas_README_20240719.txt), and dbGaP holds both:
  GIA   genetically inferred ancestry. The analysis of the published paper. Sex-specific phecodes are
        analysed in the affected sex.
  HARE  the earlier "harmonized ancestry and race/ethnicity" groups. No sex-specific phecodes. This is the
        version in FinnGen's FinnGen-MVP files (its sample sizes match FinnGen's mapping table).

Each release is a set of tar archives of 35 to 780 GB, one per phenotype category, each with a published
table of contents. A European-ancestry GWAS file is about 0.6 GB. This script reads the table of contents,
works out where a file sits inside its archive, checks that by reading the 512-byte tar header there, and
downloads only that byte range. Nothing else of the archive is transferred.

  python3 -I scripts/fetch_mvp.py --release GIA --toc refs/mvp_toc_GIA --out data/mvp --phecodes 600 496 185
  python3 -I scripts/fetch_mvp.py --release HARE --toc refs/mvp_toc_HARE --out data/mvp --phecodes 496 --locate-only

One connection at a time, a pause between requests, plain curl. Finished files are skipped; an interrupted
file is resumed. Each file is checked against the size in the table of contents and with gzip -t.

Standard library only.
"""
import argparse, glob, os, re, subprocess, sys, time

BASE = "https://ftp.ncbi.nlm.nih.gov/dbgap/studies/phs002453/analyses"
AGENT = "research-client"
PAUSE = 1.0          # seconds between small requests


def tar_url(release, cat):
    if release == "GIA":
        return "%s/GIA/phs002453.MVP_R4.1000G_AGR.GIA.%s.analysis-PI.MULTI.tar" % (BASE, cat)
    return "%s/HARE/MVP_R4.1000G_AGR.HARE.%s.tar" % (BASE, cat)


def pad(n):
    return (n + 511) // 512 * 512


def read_toc(path):
    """tar -tv listing -> [(size, name)] in archive order."""
    out = []
    with open(path, encoding="utf-8", errors="replace") as f:
        for line in f:
            p = line.rstrip("\n").split(None, 5)
            if len(p) == 6:
                out.append((int(p[2]), p[5]))
    return out


def get_range(url, start, length):
    """Bytes [start, start+length) of url, via curl."""
    r = subprocess.run(["curl", "-sS", "--fail", "-m", "120", "--retry", "3", "--retry-delay", "10", "-A", AGENT,
                        "-r", "%d-%d" % (start, start + length - 1), url], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    time.sleep(PAUSE)
    if r.returncode != 0:
        raise RuntimeError("curl failed (%d): %s" % (r.returncode, r.stderr.decode(errors="replace").strip()))
    return r.stdout


def parse_header(b):
    """512-byte tar header -> dict, or None if it is not one."""
    if len(b) < 512 or b[257:262] != b"ustar":
        return None
    name = b[0:100].split(b"\0", 1)[0].decode(errors="replace")
    prefix = b[345:500].split(b"\0", 1)[0].decode(errors="replace")
    try:
        size = int(b[124:136].split(b"\0", 1)[0].strip() or b"0", 8)
        chk = int(b[148:156].split(b"\0", 1)[0].strip() or b"0", 8)
    except ValueError:
        return None
    if sum(b[:148]) + 8 * 32 + sum(b[156:512]) != chk:
        return None
    return {"name": (prefix + "/" + name) if prefix else name, "size": size, "type": chr(b[156]) if b[156] else "0"}


def locate(url, toc, k):
    """Offset of the data of member k. The offset is predicted from the table of contents under each way a
    tar can store a name longer than 100 characters, and the prediction is accepted only if the header found
    there carries the expected name and size."""
    size, name = toc[k]
    base = sum(512 + pad(s) for s, _ in toc[:k])
    n_long = sum(len(n) > 100 for _, n in toc[:k])
    tried = []
    # (extra bytes before this member's own header, description)
    for extra, how in ((0, "names stored in the header"),
                       (1024 * n_long, "one extra record per long name"),
                       (1024 * n_long + 1024, "one extra record per long name, this one included"),
                       (1024 * k, "one extra record per member"),
                       (1024 * k + 1024, "one extra record per member, this one included")):
        off = base + extra
        if off in [t[0] for t in tried]:
            continue
        h = parse_header(get_range(url, off, 512))
        tried.append((off, how, h))
        if not (h and h["type"] in ("0", "\0") and h["size"] == size):
            continue
        if h["name"] == name:
            return off + 512, how
        # GNU tar keeps the first 100 characters of a long name in the header and the full name in the
        # data block of a "././@LongLink" record just before it: confirm against that block
        if len(name) > 100 and name.startswith(h["name"]) and off >= 512:
            full = get_range(url, off - 512, 512).split(b"\0", 1)[0].decode(errors="replace")
            if full == name:
                return off + 512, how + "; full name confirmed in the preceding record"
    raise RuntimeError("could not locate %s; tried %s" % (name, [(t[0], t[1], t[2]) for t in tried]))


def download(url, start, size, dest):
    part = dest + ".part"
    have = os.path.getsize(part) if os.path.exists(part) else 0
    while have < size:
        with open(part, "ab") as f:
            r = subprocess.run(["curl", "-sS", "--fail", "-A", AGENT, "--speed-time", "120", "--speed-limit", "10000",
                                "-r", "%d-%d" % (start + have, start + size - 1), url], stdout=f, stderr=subprocess.PIPE)
        new = os.path.getsize(part)
        if r.returncode != 0 and new == have:
            raise RuntimeError("download stalled: %s" % r.stderr.decode(errors="replace").strip())
        have = new
        if have < size:
            time.sleep(15)
    if have != size:
        raise RuntimeError("size mismatch for %s: %d, expected %d" % (dest, have, size))
    if dest.endswith(".gz") and subprocess.run(["gzip", "-t", part]).returncode != 0:
        raise RuntimeError("gzip test failed: " + dest)
    os.replace(part, dest)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--toc", required=True, help="folder with the archives' table_of_contents files (toc_<category>.txt)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--phecodes", nargs="+", required=True, help="e.g. 600 433.2")
    ap.add_argument("--group", default="EUR")
    ap.add_argument("--release", choices=("GIA", "HARE"), required=True)
    ap.add_argument("--locate-only", action="store_true")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    tocs = {re.sub(r"^toc_|\.txt$", "", os.path.basename(p)): read_toc(p) for p in sorted(glob.glob(os.path.join(a.toc, "toc_*.txt")))}
    log = open(os.path.join(a.out, "fetch_mvp.log"), "a")

    def say(msg):
        line = "%s %s" % (time.strftime("%F %T"), msg)
        print(line, flush=True)
        log.write(line + "\n")
        log.flush()

    failed = 0
    for pc in a.phecodes:
        trait = "Phe_" + pc.replace(".", "_")
        for suffix in (".txt.gz", ".metadata.txt"):
            member = "MVP_R4.1000G_AGR.%s.%s.%s.dbGaP%s" % (trait, a.group, a.release, suffix)
            dest = os.path.join(a.out, "%s.%s.%s%s" % (trait, a.group, a.release, suffix))
            hit = [(cat, k) for cat, toc in tocs.items() for k, (_, n) in enumerate(toc) if n.endswith("/" + member)]
            if len(hit) != 1:
                say("%s: %s" % (member, "not in any table of contents" if not hit else "found more than once"))
                failed += 1
                continue
            cat, k = hit[0]
            size = tocs[cat][k][0]
            if os.path.exists(dest) and os.path.getsize(dest) == size:
                say("%s present (%d bytes); skipping" % (os.path.basename(dest), size))
                continue
            try:
                start, how = locate(tar_url(a.release, cat), tocs[cat], k)
                say("%s: archive %s, member %d, data at byte %d, %d bytes (%s)" % (member, cat, k, start, size, how))
                if not a.locate_only:
                    t0 = time.time()
                    download(tar_url(a.release, cat), start, size, dest)
                    say("%s done in %.0f s" % (os.path.basename(dest), time.time() - t0))
            except RuntimeError as e:
                say("FAILED %s: %s" % (member, e))
                failed += 1
    say("finished; failures: %d" % failed)
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
