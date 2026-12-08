#!/usr/bin/env python3
"""Evidence that two motif families belong together, for the co-occupancy modules (step 05, motifs.family_modules).

For every pair of families (A, B), four kinds of evidence, each on [0, 1]:
  cooccupancy  genome-wide site co-occupancy: share of A's genome-wide sites overlapping a B site by at least
               ceil(--overlap x the shorter width) bp, and B's in A; combined by the two-part rule of
               bin/cooccupancy.py (containment when containment >= --containment and mutual >= --floor, else mutual).
               cooccupancy_in_peaks (same rule on the sites in peak windows, work/scan/*.peaks.sites.bed.gz) is
               reported only.
  offset       a fixed distance between the two families' sites: for (up to --offset-max-sites, seeded) sites of the
               family with fewer sites (A), the distance from the site's start to the nearest start of a B site, kept
               when within --offset-window bp. Score = (share at the most frequent distance, +-1 bp, - e) / (1 - e),
               floored at 0, where e is that distance's share when the A sites are first moved by a random 1..window
               bp either way (what B's density alone gives: a very dense B is near everything). Nearest distances
               keep the phase in tandem arrays (A and B every 40 bp, B 7 bp on: every nearest distance is 7). Distance
               0 is the same position (also co-occupancy); d > 0 is the same repeat read in another frame. NA with
               fewer than --min-offset-pairs distances.
  periodicity  Pearson correlation (floored at 0) of the two families' spacing histograms (distance between
               neighbouring same-strand sites, 2..spacing max) from the wide-window scan (work/scan/*.wide.spacing.tsv,
               pooled over samples): families from the same tandem repeat share its period. NA for a family with
               fewer than --min-spacings spacings.
  motif        Tomtom similarity of the two family representatives: 1 - min(1, E / --family-evalue), E the smaller of
               the two directions in work/motifs/tomtom_all_vs_all.tsv (no row: 0), as in the family clustering.
combined = weighted mean of the available kinds (--weights; a missing kind drops out and the rest are renormalised).
Resamples: the genome is cut into --block bp blocks; --resamples times, blocks are drawn with replacement and
cooccupancy and offset are recomputed from the per-block counts (periodicity and motif are kept), giving one
combined similarity per pair per resample (resample 0 = the data).
Coordinates: FIMO --text start/stop are 1-based closed; sites are stored 0-based half-open [start - 1, stop).
Writes PREFIX.pairs.tsv, PREFIX.resamples.tsv.gz, PREFIX.families.tsv (temporary names, renamed on success).
"""
import argparse
import csv
import gzip
import math
import os
import sys
from collections import defaultdict

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cooccupancy import frac_overlapping, load_sites_bed, similarity  # noqa: E402

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--families", required=True, help="work/bins/fimo/families.tsv (genome-wide FIMO, bin/genome_fimo.sh)")
ap.add_argument("--sizes", required=True)
ap.add_argument("--alias")
ap.add_argument("--exclude", nargs="*", default=[])
ap.add_argument("--features", required=True, help="work/motifs/family_rep_features.tsv")
ap.add_argument("--tomtom", required=True, help="work/motifs/tomtom_all_vs_all.tsv")
ap.add_argument("--family-evalue", type=float, required=True)
ap.add_argument("--spacing", nargs="*", default=[], help="spacing histograms (sample_id family_id spacing n)")
ap.add_argument("--peak-sites", nargs="*", default=[], help="work/scan/*.peaks.sites.bed.gz (report only)")
ap.add_argument("--overlap", type=float, default=0.5)
ap.add_argument("--containment", type=float, default=0.85)
ap.add_argument("--floor", type=float, default=0.5)
ap.add_argument("--offset-window", type=int, default=300)
ap.add_argument("--offset-max-sites", type=int, default=20000)
ap.add_argument("--min-offset-pairs", type=int, default=30)
ap.add_argument("--min-spacings", type=int, default=30)
ap.add_argument("--block", type=int, default=10_000_000)
ap.add_argument("--resamples", type=int, default=100)
ap.add_argument("--weights", default="periodicity=0.4,cooccupancy=0.2,motif=0.2,offset=0.2")
ap.add_argument("--seed", type=int, default=7)
ap.add_argument("--out", required=True)
a = ap.parse_args()
KINDS = ("cooccupancy", "offset", "periodicity", "motif")


def die(msg):
    sys.exit(f"[module_evidence] ERROR: {msg}")


def log(msg):
    print(f"[module_evidence] {msg}", file=sys.stderr, flush=True)


W = {}
for part in a.weights.split(","):
    k, _, v = part.partition("=")
    if k.strip() not in KINDS:
        die(f"--weights: unknown kind {k!r} (use {', '.join(KINDS)})")
    W[k.strip()] = float(v)
if any(v < 0 for v in W.values()) or sum(W.values()) <= 0:
    die("--weights must be >= 0 with a positive sum")
for k in KINDS:
    W.setdefault(k, 0.0)

# ---------------------------------------------------------------- genome-wide sites, per family and chromosome
sizes = {}
for line in open(a.sizes):
    f = line.split()
    if len(f) >= 2 and f[0] not in a.exclude:
        sizes[f[0]] = int(f[1])
alias = {}
if a.alias:
    for line in open(a.alias):
        f = line.rstrip("\n").split("\t")
        if len(f) >= 2:
            alias[f[0]] = f[1]
chroms = list(sizes)
coff, nblk_before, off = {}, {}, 0
nb = 0
for c in chroms:                       # one shared axis; blocks never straddle chromosomes
    coff[c] = off
    nblk_before[c] = nb
    off += sizes[c] + 10 * max(a.offset_window, 1000)   # gap: no overlap or offset across chromosomes
    nb += (sizes[c] + a.block - 1) // a.block
NB = nb


fams, fimo_files = [], {}
with open(a.families) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        fams.append(r["family"])
        fimo_files[r["family"]] = os.path.join(os.path.dirname(a.families), f"{r['family']}.{r['key']}.tsv.gz")
if len(fams) < 2:
    die("fewer than 2 families: nothing to pair")
sites, blocks = {}, {}
for fam in fams:
    p = fimo_files[fam]
    if not os.path.exists(p):
        die(f"genome-wide FIMO output missing for {fam}: {p} (run bin/genome_fimo.sh)")
    st, en, bl = [], [], []
    with gzip.open(p, "rt") as fh:
        for line in fh:
            if line.startswith(("motif_id", "#")) or not line.strip():
                continue
            f = line.split("\t", 6)
            c = alias.get(f[2], f[2])
            if c not in sizes:
                continue
            s0 = int(f[3]) - 1                                  # FIMO 1-based closed -> 0-based half-open
            st.append(coff[c] + s0)
            en.append(coff[c] + int(f[4]))
            bl.append(nblk_before[c] + s0 // a.block)
    if st:
        arr = np.unique(np.stack([np.asarray(st, np.int64), np.asarray(en, np.int64), np.asarray(bl, np.int64)], 1), axis=0)
    else:
        arr = np.zeros((0, 3), np.int64)                        # unique (start, end): a palindrome counts once
    sites[fam] = (arr[:, 0].copy(), arr[:, 1].copy())
    blocks[fam] = arr[:, 2].copy()
    log(f"{fam}: {len(arr):,} genome-wide sites")
width = {f: (int(np.median(sites[f][1] - sites[f][0])) if len(sites[f][0]) else 0) for f in fams}
end_sorted = {f: np.sort(sites[f][1]) for f in fams}
nsite_blk = {f: np.bincount(blocks[f], minlength=NB) for f in fams}

# ---------------------------------------------------------------- periodicity: spacing histograms
spc = defaultdict(lambda: defaultdict(int))
smax = 0
for p in a.spacing:
    with open(p) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            d = int(r["spacing"])
            if d >= 2:
                spc[r["family_id"]][d] += int(r["n"])
                smax = max(smax, d)
hist = {}
for f in fams:
    n = sum(spc[f].values())
    if n >= a.min_spacings and smax >= 3:
        h = np.zeros(smax - 1)
        for d, k in spc[f].items():
            h[d - 2] += k
        hist[f] = h / h.sum()

# ---------------------------------------------------------------- motif similarity (Tomtom)
rep = {}
with open(a.features) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        rep[r["family_id"]] = r["rep_motif_uid"]
miss = [f for f in fams if f not in rep]
if miss:
    die(f"families without a representative in {a.features}: {', '.join(miss[:5])}")
uid2fam = {rep[f]: f for f in fams}
emin = {}
with open(a.tomtom) as fh:
    for r in csv.DictReader((l for l in fh if not l.startswith("#") and l.strip()), delimiter="\t"):
        fa, fb = uid2fam.get(r["Query_ID"]), uid2fam.get(r["Target_ID"])
        if fa and fb and fa != fb:
            k = tuple(sorted((fa, fb)))
            emin[k] = min(emin.get(k, math.inf), float(r["E-value"]))

# ---------------------------------------------------------------- in-peak co-occupancy (report only)
inpk = {}
if a.peak_sites:
    S = load_sites_bed(a.peak_sites).finish()
    for i, fa in enumerate(fams):
        for fb in fams[i + 1:]:
            if fa in S and fb in S:
                k = max(1, math.ceil(a.overlap * min(width[fa] or 1, width[fb] or 1)))
                x, _ = frac_overlapping(S[fa], S[fb], k)
                y, _ = frac_overlapping(S[fb], S[fa], k)
                inpk[(fa, fb)] = similarity(min(x, y), max(x, y), a.containment, a.floor)[0]


# ---------------------------------------------------------------- per-pair genome evidence with per-block counts
def hits_per_block(A, B, k):
    """Per block: A's sites overlapping some B site by >= k bp (same rule as cooccupancy.frac_overlapping)."""
    a_s, a_e = sites[A]; b_s, b_e = sites[B]
    if not len(a_s) or not len(b_s):
        return np.zeros(NB)
    n = np.searchsorted(b_s, a_e - k, side="right") - np.searchsorted(end_sorted[B], a_s + k, side="left")
    return np.bincount(blocks[A], weights=(n > 0).astype(float), minlength=NB)


rng = np.random.default_rng(a.seed)
Wn = a.offset_window


def nearest(x, b_s):
    """Distance from each position x to the nearest start in sorted b_s."""
    j = np.searchsorted(b_s, x)
    left = np.where(j > 0, x - b_s[np.maximum(j - 1, 0)], np.iinfo(np.int64).max)
    right = np.where(j < len(b_s), b_s[np.minimum(j, len(b_s) - 1)] - x, np.iinfo(np.int64).max)
    return np.minimum(left, right)


def offsets(A, B):
    """Per block (of the A site): histogram of the distance from each A site start to the nearest B site start
    (within the window), and the same for the A sites moved by a random 1..window bp either way (the null: what the
    density of B alone gives)."""
    a_s = sites[A][0]; b_s = sites[B][0]
    if not len(a_s) or not len(b_s):
        return {}
    idx = np.arange(len(a_s))
    if len(idx) > a.offset_max_sites:
        idx = np.sort(rng.choice(len(a_s), a.offset_max_sites, replace=False))
    x = a_s[idx]; bx = blocks[A][idx]
    shift = rng.integers(1, Wn + 1, len(x)) * rng.choice([-1, 1], len(x))
    out = {}
    ub = np.unique(bx); pos = np.searchsorted(ub, bx)
    for name, q in (("hist", x), ("null", x + shift)):
        dd = nearest(q, b_s)
        ok = dd <= Wn
        out[name] = np.bincount(pos[ok] * (Wn + 1) + dd[ok], minlength=len(ub) * (Wn + 1)).reshape(len(ub), Wn + 1).astype(float)
    if not out["hist"].sum():
        return {}
    out["blocks"] = ub
    return out


def offset_score(h, h0):
    """Share of nearest distances at the most frequent distance (+-1 bp), above its share in the null."""
    tot, tot0 = h.sum(), h0.sum()
    if tot < a.min_offset_pairs:
        return float("nan"), -1
    sm = h.copy(); sm[1:] += h[:-1]; sm[:-1] += h[1:]
    s0 = h0.copy(); s0[1:] += h0[:-1]; s0[:-1] += h0[1:]
    m = int(np.argmax(sm))
    e = s0[m] / tot0 if tot0 > 0 else 3 / (Wn + 1)
    lo = max(0, m - 1)
    mode = lo + int(np.argmax(h[lo:m + 2]))                     # the most frequent distance inside the +-1 window
    return (max(0.0, (sm[m] / tot - e) / (1 - e)) if e < 1 else 0.0), mode


pairs = []
for i, fa in enumerate(fams):
    for fb in fams[i + 1:]:
        k = max(1, math.ceil(a.overlap * min(width[fa] or 1, width[fb] or 1)))
        ha, hb = hits_per_block(fa, fb, k), hits_per_block(fb, fa, k)
        A, B = (fa, fb) if len(sites[fa][0]) <= len(sites[fb][0]) else (fb, fa)
        off = offsets(A, B)
        pc = None
        if fa in hist and fb in hist:
            x, y = hist[fa], hist[fb]
            pc = max(0.0, float(np.corrcoef(x, y)[0, 1])) if x.std() > 0 and y.std() > 0 else 0.0
        e = emin.get((fa, fb), math.inf)
        ms = 1 - min(1.0, e / a.family_evalue) if math.isfinite(e) else 0.0
        pairs.append(dict(fa=fa, fb=fb, k=k, ha=ha, hb=hb, A=A, off=off, period=pc, motif=ms, evalue=e))
    if (i + 1) % 10 == 0:
        log(f"pairs: {i + 1}/{len(fams)} families done")


def evidence(p, w_blk):
    na, nbb = float(nsite_blk[p["fa"]] @ w_blk), float(nsite_blk[p["fb"]] @ w_blk)
    co = co_rule = None
    fab = fba = float("nan")
    if na > 0 and nbb > 0:
        fab, fba = float(p["ha"] @ w_blk) / na, float(p["hb"] @ w_blk) / nbb
        co, co_rule = similarity(min(fab, fba), max(fab, fba), a.containment, a.floor)
    of, om, npairs = float("nan"), -1, 0
    if p["off"]:
        wb = w_blk[p["off"]["blocks"]][:, None]
        h = (wb * p["off"]["hist"]).sum(0); h0 = (wb * p["off"]["null"]).sum(0)
        npairs = int(h.sum())
        of, om = offset_score(h, h0)
    ev = {"cooccupancy": co, "offset": None if math.isnan(of) else of, "periodicity": p["period"], "motif": p["motif"]}
    num = sum(W[k] * v for k, v in ev.items() if v is not None)
    den = sum(W[k] for k, v in ev.items() if v is not None)
    comb = num / den if den > 0 else float("nan")
    return ev, comb, dict(frac_a_in_b=fab, frac_b_in_a=fba, rule=co_rule, offset_mode=om, offset_pairs=npairs,
                          n_evidence=sum(v is not None for v in ev.values()))


def fmt(v):
    if v is None or (isinstance(v, float) and not math.isfinite(v)):
        return "NA"
    return f"{v:.6g}" if isinstance(v, float) else str(v)


ones = np.ones(NB)
with open(a.out + ".pairs.tsv.tmp", "w") as fh:
    fh.write("family_a\tfamily_b\tcooccupancy\tcooccupancy_rule\tfrac_a_in_b\tfrac_b_in_a\tmin_overlap_bp\t"
             "cooccupancy_in_peaks\toffset\toffset_mode_bp\toffset_pairs\tperiodicity\tmotif\ttomtom_evalue\t"
             "n_evidence\tcombined\n")
    for p in pairs:
        ev, comb, x = evidence(p, ones)
        fh.write("\t".join(fmt(v) for v in (
            p["fa"], p["fb"], ev["cooccupancy"], x["rule"], x["frac_a_in_b"], x["frac_b_in_a"], p["k"],
            inpk.get((p["fa"], p["fb"])), ev["offset"], x["offset_mode"] if x["offset_mode"] >= 0 else None,
            x["offset_pairs"], ev["periodicity"], ev["motif"], p["evalue"] if math.isfinite(p["evalue"]) else None,
            x["n_evidence"], comb)) + "\n")
pool = np.flatnonzero(np.ones(NB, bool))
with gzip.open(a.out + ".resamples.tsv.gz.tmp", "wt") as fh:
    fh.write("resample\tfamily_a\tfamily_b\tcombined\n")
    for r in range(a.resamples + 1):
        w_blk = ones if r == 0 else np.bincount(rng.choice(pool, NB, replace=True), minlength=NB).astype(float)
        for p in pairs:
            fh.write(f"{r}\t{p['fa']}\t{p['fb']}\t{fmt(evidence(p, w_blk)[1])}\n")
with open(a.out + ".families.tsv.tmp", "w") as fh:
    fh.write("family_id\tn_genome_sites\twidth\tn_spacings\tperiodicity_available\n")
    for f in fams:
        fh.write(f"{f}\t{len(sites[f][0])}\t{width[f]}\t{sum(spc[f].values())}\t{'TRUE' if f in hist else 'FALSE'}\n")
for s in (".pairs.tsv", ".resamples.tsv.gz", ".families.tsv"):
    os.replace(a.out + s + ".tmp", a.out + s)
log(f"{len(fams)} families, {len(pairs)} pairs, {a.resamples} resamples of {NB} blocks of {a.block:,} bp; "
    f"periodicity for {len(hist)} families; weights {', '.join(f'{k}={W[k]:g}' for k in KINDS)}")
