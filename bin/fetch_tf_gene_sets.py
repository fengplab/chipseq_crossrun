#!/usr/bin/env python3
"""One-off setup (cluster, login node): build the tf_gene_sets table (GO biological process and Reactome gene sets,
by human gene symbol) for R/31_known_tf_terms.R.

Usage: python3 bin/fetch_tf_gene_sets.py --out <project-dir>/resources/tf_gene_sets.tsv \
           [--go-release 2026-08-05] [--log-dir <project-dir>/logs] [--keep-downloads DIR]
       python3 bin/fetch_tf_gene_sets.py --out ... --gaf FILE.gaf.gz --obo go-basic.obo --gmt ReactomePathways.gmt.zip
         (build from files already downloaded; nothing is fetched)

Sources (downloads about 30-60 MB in all):
  GO        http://release.geneontology.org/<release>/annotations/gaf/HUMAN-uniprot.gaf.gz   (annotations, GAF 2.x)
            http://release.geneontology.org/<release>/ontology/go-basic.obo                 (ontology)
            A dated GO release, so the table can be rebuilt exactly.
  Reactome  https://reactome.org/download/current/ReactomePathways.gmt.zip
            Reactome publishes only the current release at a stable URL (older ones are in a 4.9 GB archive), so the
            file's MD5 and the download date are recorded in the log and in the output header; keep the downloaded
            file (--keep-downloads) to rebuild the same table later.
Rules:
  GO: biological_process terms only; annotations with a NOT qualifier are dropped; every evidence code is kept
      (IEA included); each annotation is propagated to all ancestors through is_a and part_of (true-path rule);
      obsolete terms are dropped. Gene = DB_Object_Symbol (GAF column 3), upper case.
  Reactome: one row per pathway and gene as listed in the GMT (pathway name, R-HSA stable ID, gene symbols).
      UNVERIFIED: that each pathway's gene list already includes the genes of its sub-pathways (Reactome's GMT is
      documented as such, not checked here).
Output (written to a temporary name and renamed on success): TSV source, term_id, term_name, gene, preceded by '#'
comment lines naming the sources, release, MD5 sums and date. Fails if either source gives no rows.
"""
import argparse
import datetime
import gzip
import hashlib
import io
import os
import sys
import urllib.request
import zipfile
from collections import defaultdict

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--out", required=True)
ap.add_argument("--go-release", default="2026-08-05")
ap.add_argument("--gaf"); ap.add_argument("--obo"); ap.add_argument("--gmt")
ap.add_argument("--keep-downloads", help="directory to save the downloaded files in")
ap.add_argument("--log-dir", help="write logs/fetch_tf_gene_sets_<YYYYmmdd-HHMMSS>.log here (stderr too)")
a = ap.parse_args()

logf = None
if a.log_dir:
    os.makedirs(a.log_dir, exist_ok=True)
    logf = open(os.path.join(a.log_dir, f"fetch_tf_gene_sets_{datetime.datetime.now():%Y%m%d-%H%M%S}.log"), "w")


def log(msg):
    line = f"[fetch_tf_gene_sets] {msg}"
    print(line, file=sys.stderr, flush=True)
    if logf:
        logf.write(line + "\n"); logf.flush()


def die(msg):
    log("ERROR: " + msg)
    sys.exit(1)


GO = f"http://release.geneontology.org/{a.go_release}"
URLS = {"gaf": f"{GO}/annotations/gaf/HUMAN-uniprot.gaf.gz", "obo": f"{GO}/ontology/go-basic.obo",
        "gmt": "https://reactome.org/download/current/ReactomePathways.gmt.zip"}


def get(kind):
    """Bytes of a local file (--gaf/--obo/--gmt) or a download; logs source, size and MD5."""
    local = getattr(a, kind)
    if local:
        data = open(local, "rb").read(); src = os.path.abspath(local)
    else:
        src = URLS[kind]
        log(f"downloading {src}")
        try:
            with urllib.request.urlopen(src, timeout=120) as r:
                data = r.read()
        except Exception as e:                                    # network, HTTP or proxy error: stop with the reason
            die(f"download failed for {src}: {e}")
        if a.keep_downloads:
            os.makedirs(a.keep_downloads, exist_ok=True)
            with open(os.path.join(a.keep_downloads, os.path.basename(src)), "wb") as fh:
                fh.write(data)
    md5 = hashlib.md5(data).hexdigest()
    log(f"{kind}: {src} ({len(data):,} bytes, md5 {md5})")
    return data, src, md5


# ---------------------------------------------------------------- GO ontology: BP terms, names, parents
obo, obo_src, obo_md5 = get("obo")
name, ns, parents, obsolete = {}, {}, defaultdict(set), set()
data_version = "NA"
stanzas, cur = [], None                                       # [Term] stanzas as dicts; other stanzas are skipped
for line in obo.decode("utf-8").splitlines():
    line = line.strip()
    if line.startswith("data-version:") and cur is None and not stanzas:
        data_version = line.split(":", 1)[1].strip()
    if line.startswith("[") and line.endswith("]"):
        cur = {"parents": set()} if line == "[Term]" else None
        if cur is not None:
            stanzas.append(cur)
        continue
    if cur is None or ":" not in line:
        continue
    k, v = line.split(":", 1); v = v.split("!")[0].strip()
    if k in ("id", "name", "namespace"):
        cur[k] = line.split(":", 1)[1].strip() if k == "name" else v
    elif k == "is_obsolete" and v == "true":
        cur["obsolete"] = True
    elif k == "is_a":
        cur["parents"].add(v.split()[0])
    elif k == "relationship" and v.split()[0] == "part_of":
        cur["parents"].add(v.split()[1])
for st in stanzas:
    if "id" not in st:
        continue
    t = st["id"]; name[t] = st.get("name", t); ns[t] = st.get("namespace", ""); parents[t] = st["parents"]
    if st.get("obsolete"):
        obsolete.add(t)
bp = {t for t, n in ns.items() if n == "biological_process" and t not in obsolete}
if not bp:
    die("no biological_process terms in the ontology")
log(f"GO ontology {data_version}: {len(bp):,} biological_process terms")
anc_cache = {}


def ancestors(t):
    """t and all its ancestors through is_a / part_of, restricted to BP (iterative, cached)."""
    if t in anc_cache:
        return anc_cache[t]
    seen, stack = set(), [t]
    while stack:
        x = stack.pop()
        if x in seen:
            continue
        seen.add(x)
        stack.extend(parents.get(x, ()))
    anc_cache[t] = res = {x for x in seen if x in bp}
    return res


# ---------------------------------------------------------------- GO annotations
gaf, gaf_src, gaf_md5 = get("gaf")
gaf_date = "NA"
go_pairs = set()
n_in = n_not = n_nobp = 0
with gzip.open(io.BytesIO(gaf), "rt") as fh:
    for line in fh:
        if line.startswith("!"):
            if line.startswith("!date-generated:") or line.startswith("!Generated:"):
                gaf_date = line.split(":", 1)[1].strip()
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 15:
            continue
        n_in += 1
        if "NOT" in f[3].split("|"):
            n_not += 1; continue
        if f[8] != "P" or f[4] not in bp:
            n_nobp += 1; continue
        g = f[2].upper()
        for t in ancestors(f[4]):
            go_pairs.add((t, g))
if not go_pairs:
    die("no GO biological_process annotations after filtering")
log(f"GO annotations: {n_in:,} read, {n_not:,} NOT dropped, {n_nobp:,} not BP; "
    f"{len(go_pairs):,} term-gene pairs after propagation, {len({g for _, g in go_pairs}):,} genes")

# ---------------------------------------------------------------- Reactome
gmtz, gmt_src, gmt_md5 = get("gmt")
re_rows = []
with zipfile.ZipFile(io.BytesIO(gmtz)) as z:
    members = [m for m in z.namelist() if m.endswith(".gmt")]
    if len(members) != 1:
        die(f"expected one .gmt in {gmt_src}, found {members}")
    for line in z.read(members[0]).decode("utf-8").splitlines():
        f = line.rstrip("\n").split("\t")
        if len(f) < 3:
            continue
        for g in set(x.strip().upper() for x in f[2:] if x.strip()):
            re_rows.append((f[1], f[0], g))
if not re_rows:
    die("no Reactome pathway rows")
log(f"Reactome: {len({r[0] for r in re_rows}):,} pathways, {len({r[2] for r in re_rows}):,} genes")

# ---------------------------------------------------------------- write
tmp = a.out + ".tmp"
os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
with open(tmp, "w") as fh:
    fh.write(f"# built {datetime.date.today()} by bin/fetch_tf_gene_sets.py\n")
    fh.write(f"# GO release {a.go_release} (ontology {data_version}, annotations generated {gaf_date}); {gaf_src} md5 {gaf_md5}; {obo_src} md5 {obo_md5}\n")
    fh.write(f"# Reactome {gmt_src} md5 {gmt_md5}\n")
    fh.write("source\tterm_id\tterm_name\tgene\n")
    for t, g in sorted(go_pairs):
        fh.write(f"GO BP\t{t}\t{name.get(t, t)}\t{g}\n")
    for tid, tn, g in sorted(re_rows):
        fh.write(f"Reactome\t{tid}\t{tn}\t{g}\n")
os.replace(tmp, a.out)
log(f"wrote {a.out}")
