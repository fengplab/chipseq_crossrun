#!/usr/bin/env python3
"""DNA physical properties, step 1 of 3 (steps/23_dna_physics.sh): the site sets of one motif family and their sequences.

Sets (each site placed at its midpoint, mid = (start0 + end) // 2, 0-based; FIMO start/stop are 1-based closed and
are stored 0-based half-open [start - 1, stop)):
  target       the family's genome-wide sites (up to --max-sites, seeded random sample)
  background   random genome positions with the GC distribution of target: --candidate-factor x as many uniform
               positions are drawn, and as many as target has in each GC bin (--gc-bin wide, of the --window bp
               window) are sampled from them                                          -> comparison (a)
  in_peak      the family's sites whose midpoint lies in a peak of any sample (work/peaks/*.bed5), up to --max-sites
  out_matched  the family's other sites, matched to in_peak on CenSat class (record holding the midpoint, else
               outside_censat) x GC bin: --candidate-factor x as many candidates, then per stratum as many as
               in_peak has                                                            -> comparison (b)
A stratum with too few candidates gives what it has; the shortfall is logged and written to run_info. A site whose
context window runs off its chromosome is dropped (counted). Sites of one family at the same start/stop on both
strands count once. Features are strand-symmetric window means, so sequences are taken from the + strand.
Sequences (upper case; read directly from the FASTA through its .fai index):
  PREFIX.core.fa     the site, padded by 2 bp each side (DNAshapeR uses pentamers: the 2 end positions are NA)
  PREFIX.window.fa   --window bp centred on the midpoint, padded by 2 bp each side
  PREFIX.context.fa  --context bp centred on the midpoint (nucleosome prediction, A/T periodicity)
  BED-style 0-based half-open intervals throughout: window [mid - w//2, mid - w//2 + w).
Tables: PREFIX.sites.tsv (id, set, chrom, mid, block, gc, censat_class), PREFIX.run_info.tsv. Written to temporary
names and renamed when everything succeeded.
"""
import argparse
import bisect
import gzip
import os
import sys
from collections import defaultdict

import numpy as np

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--family", required=True)
ap.add_argument("--fimo", required=True, help="genome-wide FIMO --text output of the family (bin/genome_fimo.sh)")
ap.add_argument("--fasta", required=True, help="genome FASTA with a .fai index next to it")
ap.add_argument("--sizes", required=True)
ap.add_argument("--alias")
ap.add_argument("--exclude", nargs="*", default=[])
ap.add_argument("--peaks", nargs="*", default=[])
ap.add_argument("--censat")
ap.add_argument("--max-sites", type=int, default=20000)
ap.add_argument("--candidate-factor", type=int, default=10)
ap.add_argument("--gc-bin", type=float, default=0.02)
ap.add_argument("--window", type=int, default=147)
ap.add_argument("--context", type=int, default=1001)
ap.add_argument("--block", type=int, default=10_000_000)
ap.add_argument("--seed", type=int, default=7)
ap.add_argument("--out", required=True)
a = ap.parse_args()
PAD = 2


def die(msg):
    sys.exit(f"[dna_physics_sites] {a.family}: ERROR: {msg}")


def log(msg):
    print(f"[dna_physics_sites] {a.family}: {msg}", file=sys.stderr, flush=True)


if a.window < 5 or a.context < a.window or a.max_sites < 1 or a.candidate_factor < 1 or not 0 < a.gc_bin <= 1:
    die("need --window >= 5, --context >= --window, --max-sites >= 1, --candidate-factor >= 1, 0 < --gc-bin <= 1")
rng = np.random.default_rng(a.seed)
alias = {}
if a.alias:
    for line in open(a.alias):
        f = line.rstrip("\n").split("\t")
        if len(f) >= 2:
            alias[f[0]] = f[1]
sizes = {}
for line in open(a.sizes):
    f = line.split()
    if len(f) >= 2 and f[0] not in a.exclude:
        sizes[f[0]] = int(f[1])
chroms = list(sizes)
nblk_before, nb = {}, 0
for c in chroms:
    nblk_before[c] = nb
    nb += (sizes[c] + a.block - 1) // a.block

# ---------------------------------------------------------------- FASTA access through the .fai index
fai = {}
if not os.path.exists(a.fasta + ".fai"):
    die(f"{a.fasta}.fai missing (samtools faidx)")
for line in open(a.fasta + ".fai"):
    f = line.rstrip("\n").split("\t")
    fai[alias.get(f[0], f[0])] = (int(f[1]), int(f[2]), int(f[3]), int(f[4]))   # length, offset, bases/line, bytes/line
miss = [c for c in chroms if c not in fai]
if miss:
    die(f"chromosomes of {a.sizes} not in {a.fasta}.fai: {', '.join(miss[:5])}")
fa_fh = open(a.fasta, "rb")


def fetch(c, s, e):
    """Bases [s, e) (0-based half-open) of chromosome c, upper case."""
    length, off, lb, lw = fai[c]
    if s < 0 or e > length:
        raise ValueError(f"{c}:{s}-{e} outside 0..{length}")
    fa_fh.seek(off + (s // lb) * lw + s % lb)
    nlines = (e - 1) // lb - s // lb
    raw = fa_fh.read((e - s) + nlines * (lw - lb))
    return raw.replace(b"\n", b"").replace(b"\r", b"").decode("ascii").upper()


def gc_of(seq):
    acgt = sum(seq.count(b) for b in "ACGT")
    return (seq.count("G") + seq.count("C")) / acgt if acgt else float("nan")


# ---------------------------------------------------------------- family sites
half_w, half_c = a.window // 2, a.context // 2
seen, sites = set(), []
n_read = n_edge = n_contig = 0
op = gzip.open if a.fimo.endswith(".gz") else open
with op(a.fimo, "rt") as fh:
    for line in fh:
        if line.startswith(("motif_id", "#")) or not line.strip():
            continue
        f = line.split("\t")
        n_read += 1
        c = alias.get(f[2], f[2])
        if c not in sizes:
            n_contig += 1
            continue
        s0, e = int(f[3]) - 1, int(f[4])                  # FIMO 1-based closed -> 0-based half-open
        if (c, s0, e) in seen:
            continue                                      # palindrome: once
        seen.add((c, s0, e))
        mid = (s0 + e) // 2
        if mid - half_c < 0 or mid - half_c + a.context > sizes[c] or s0 - PAD < 0 or e + PAD > sizes[c]:
            n_edge += 1
            continue
        sites.append((c, s0, e, mid))
if not sites:
    die(f"no sites in {a.fimo}")
log(f"{n_read:,} FIMO rows, {len(sites):,} distinct sites kept ({n_edge} too near a chromosome end, {n_contig} on other contigs)")


def intervals(paths, label=False):
    d = defaultdict(list)
    for p in paths:
        with (gzip.open(p, "rt") if p.endswith(".gz") else open(p)) as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) < 3 or f[0].startswith(("#", "track", "browser")):
                    continue
                c = alias.get(f[0], f[0])
                if c in sizes:
                    d[c].append((int(f[1]), int(f[2]), f[3] if label and len(f) > 3 else ""))
    return d


def merged(d):
    out = {}
    for c, v in d.items():
        v.sort(); m = []
        for s, e, _ in v:
            if m and s <= m[-1][1]:
                m[-1][1] = max(m[-1][1], e)
            else:
                m.append([s, e])
        out[c] = ([x[0] for x in m], [x[1] for x in m])
    return out


pk = merged(intervals(a.peaks))
cen = {}
if a.censat:
    for c, v in intervals([a.censat], True).items():
        v.sort()
        if any(v[i][0] < v[i - 1][1] for i in range(1, len(v))):
            die(f"{a.censat}: overlapping records on {c}; the midpoint rule needs non-overlapping records")
        cen[c] = ([x[0] for x in v], [x[1] for x in v], [x[2] for x in v])


def inside(d, c, x):
    if c not in d:
        return -1
    i = bisect.bisect_right(d[c][0], x) - 1
    return i if i >= 0 and x < d[c][1][i] else -1


def cen_class(c, x):
    i = inside(cen, c, x)
    return cen[c][2][i] if i >= 0 else "outside_censat"


in_pk = np.array([inside(pk, c, m) >= 0 for c, _, _, m in sites])
log(f"{int(in_pk.sum()):,} sites in peaks, {int((~in_pk).sum()):,} outside")


def sample(idx, k):
    idx = np.asarray(idx)
    return idx if len(idx) <= k else np.sort(rng.choice(idx, k, replace=False))


def wgc(c, m):
    return gc_of(fetch(c, m - half_w, m - half_w + a.window))


nbins = int(np.ceil(1 / a.gc_bin))
gbin = lambda g: min(int(g / a.gc_bin), nbins - 1) if g == g else -1   # NaN (no ACGT): bin -1, never matched


def match(target_keys, cand_keys, cand_ids):
    """Per stratum (key), as many candidates as targets (without replacement). Returns chosen ids, shortfall."""
    need = defaultdict(int)
    for k in target_keys:
        need[k] += 1
    by = defaultdict(list)
    for k, i in zip(cand_keys, cand_ids):
        by[k].append(i)
    chosen, short = [], 0
    for k, n in need.items():
        pool = by.get(k, [])
        take = min(n, len(pool))
        short += n - take
        if take:
            chosen.extend(rng.choice(np.asarray(pool, dtype=object), take, replace=False).tolist())
    return chosen, short


rows, info = [], {"family": a.family, "fimo_rows": n_read, "sites": len(sites), "sites_near_end": n_edge,
                  "sites_in_peaks": int(in_pk.sum())}

# (a) target vs GC-matched random genome positions
t_idx = sample(np.arange(len(sites)), a.max_sites)
t_gc = [wgc(sites[i][0], sites[i][3]) for i in t_idx]
for i, g in zip(t_idx, t_gc):
    c, _, _, m = sites[i]
    rows.append(("target", c, int(m), sites[i][1], sites[i][2], g))
glen = np.array([sizes[c] - a.context for c in chroms], float)
ncand = a.candidate_factor * len(t_idx)
cc = rng.choice(len(chroms), ncand, p=glen / glen.sum())
cand = []
for k in cc:
    c = chroms[k]
    m = int(rng.integers(half_c, sizes[c] - (a.context - half_c) + 1))
    cand.append((c, m))
cgc = [wgc(c, m) for c, m in cand]
chosen, short_a = match([gbin(g) for g in t_gc], [gbin(g) for g in cgc], list(range(len(cand))))
for j in chosen:
    c, m = cand[j]
    rows.append(("background", c, m, m - 2, m + 3, cgc[j]))        # a 5-bp core so the core sequence exists
info.update(target=len(t_idx), background=len(chosen), background_shortfall=short_a, background_candidates=ncand)

# (b) in-peak vs out-of-peak, matched on CenSat class x GC bin
i_idx = sample(np.flatnonzero(in_pk), a.max_sites)
o_idx = sample(np.flatnonzero(~in_pk), a.candidate_factor * max(len(i_idx), 1))
i_gc = [wgc(sites[i][0], sites[i][3]) for i in i_idx]
o_gc = [wgc(sites[i][0], sites[i][3]) for i in o_idx]
short_b = 0
if len(i_idx) and len(o_idx):
    key = lambda i, g: (cen_class(sites[i][0], sites[i][3]), gbin(g))
    chosen, short_b = match([key(i, g) for i, g in zip(i_idx, i_gc)], [key(i, g) for i, g in zip(o_idx, o_gc)],
                            list(range(len(o_idx))))
    for i, g in zip(i_idx, i_gc):
        c, s0, e, m = sites[i]; rows.append(("in_peak", c, m, s0, e, g))
    for j in chosen:
        c, s0, e, m = sites[o_idx[j]]; rows.append(("out_matched", c, m, s0, e, o_gc[j]))
else:
    chosen = []
info.update(in_peak=len(i_idx), out_matched=len(chosen), out_shortfall=short_b, out_candidates=len(o_idx))
for k, n in (("background", short_a), ("out_matched", short_b)):
    want = len(t_idx) if k == "background" else len(i_idx)
    if want and n / want > 0.1:
        log(f"WARNING: {k}: {n} of {want} ({100 * n / want:.0f}%) could not be matched (strata with too few "
            f"candidates); raise dna_physics.candidate_factor")

# ---------------------------------------------------------------- write
tmp = {s: f"{a.out}.{s}.tmp" for s in ("sites.tsv", "core.fa", "window.fa", "context.fa", "run_info.tsv")}
with open(tmp["sites.tsv"], "w") as st, open(tmp["core.fa"], "w") as co, open(tmp["window.fa"], "w") as wi, \
        open(tmp["context.fa"], "w") as cx:
    st.write("id\tset\tchrom\tmid\tblock\tgc\tcensat_class\n")
    for n, (setname, c, m, s0, e, g) in enumerate(rows):
        sid = f"s{n}"
        st.write(f"{sid}\t{setname}\t{c}\t{m}\t{nblk_before[c] + m // a.block}\t{g:.6g}\t{cen_class(c, m)}\n")
        co.write(f">{sid}\n{fetch(c, s0 - PAD, e + PAD)}\n")
        ws = m - half_w
        wi.write(f">{sid}\n{fetch(c, ws - PAD, ws + a.window + PAD)}\n")
        xs = m - half_c
        cx.write(f">{sid}\n{fetch(c, xs, xs + a.context)}\n")
with open(tmp["run_info.tsv"], "w") as fh:
    fh.write("key\tvalue\n")
    for k, v in info.items():
        fh.write(f"{k}\t{v}\n")
for s, t in tmp.items():
    os.replace(t, f"{a.out}.{s}")
log(", ".join(f"{k} {v}" for k, v in info.items() if k != "family"))
