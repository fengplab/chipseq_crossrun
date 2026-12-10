#!/usr/bin/env python3
"""DNA physical properties, step 3 of 3 (steps/12_dna_physics.sh): compare the site sets, per family and per module.

Units: every family with features (work/dna_physics/<family>.features.tsv), and every co-occupancy module
(--modules, primary members; its sets are the union of its members' sets, a position counted once per set).
Comparisons, per feature:
  background  target (the family's genome-wide sites) vs background (GC-matched random genome positions).
              Only window_*, aww_period, nuc_occ_* and cpg_oe: core_* is the motif itself, and gc is matched.
  bound       in_peak vs out_matched (the family's sites outside peaks, matched on CenSat class x GC): every feature
              except gc (matched). Same motif on both sides, so a difference is the context of the bound sites.
Statistic: difference of means, target minus comparison (in_peak minus out_matched).
p-value: block bootstrap. Sites in one 10-Mb block (--block; the block column of sites.tsv) are not independent
(copies in one array), so whole blocks are resampled: --resamples times, as many blocks as hold a site of either set
are drawn with replacement from those blocks, both sets re-weighted by the same draw. Two-sided p of the centred
bootstrap: p = (1 + #{|d* - d| >= |d|}) / (resamples + 1), so the smallest possible p is 1 / (resamples + 1)
(p_floor; 999999 resamples -> 1e-6). ci_low / ci_high: 2.5 and 97.5 percentiles of d*. Effect sizes on the sites:
smd = d / pooled SD, cliffs_delta = P(target > comparison) - P(target < comparison).
BH q within each comparison x unit type (family, module). A unit or comparison with fewer than --min-sites sites in
either set, or fewer than 2 blocks, is not tested (status column).
Writes OUT (TSV; temporary name, renamed on success).
"""
import argparse
import csv
import math
import os
import sys
from collections import defaultdict

import numpy as np

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--dir", required=True, help="work/dna_physics")
ap.add_argument("--families", nargs="+", required=True)
ap.add_argument("--modules", help="work/motifs/family_modules.tsv (optional)")
ap.add_argument("--resamples", type=int, default=999999)
ap.add_argument("--chunk", type=int, default=20000)
ap.add_argument("--min-sites", type=int, default=30)
ap.add_argument("--seed", type=int, default=7)
ap.add_argument("--out", required=True)
a = ap.parse_args()
COMP = {"background": ("target", "background"), "bound": ("in_peak", "out_matched")}


def log(msg):
    print(f"[dna_physics_test] {msg}", file=sys.stderr, flush=True)


def die(msg):
    sys.exit(f"[dna_physics_test] ERROR: {msg}")


def read_family(f):
    st = {r["id"]: r for r in csv.DictReader(open(os.path.join(a.dir, f + ".sites.tsv")), delimiter="\t")}
    rows, feats = [], None
    with open(os.path.join(a.dir, f + ".features.tsv")) as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        feats = [c for c in rd.fieldnames if c != "id"]
        for r in rd:
            s = st.get(r["id"])
            if s is None:
                die(f"{f}: feature row {r['id']} not in sites.tsv")
            rows.append((s["set"], s["chrom"], int(s["mid"]), int(s["block"]),
                         [float(r[k]) if r[k] not in ("NA", "", "NaN") else np.nan for k in feats]))
    if len(rows) != len(st):
        die(f"{f}: {len(st)} sites but {len(rows)} feature rows")
    return feats, rows


data, feats = {}, None
for f in a.families:
    fe, rows = read_family(f)
    if feats is None:
        feats = fe
    elif fe != feats:
        die(f"{f}: feature columns differ from the other families")
    data[f] = rows
units = [(f, "family", [f]) for f in a.families]
if a.modules and os.path.exists(a.modules):
    mods = defaultdict(list)
    with open(a.modules) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r.get("membership", "primary") == "primary" and r.get("module_id") not in (None, "", "NA") and r["family_id"] in data:
                mods[r["module_id"]].append(r["family_id"])
    units += [(m, "module", sorted(v)) for m, v in sorted(mods.items()) if len(v) >= 2]
log(f"{len(a.families)} families, {sum(u[1] == 'module' for u in units)} modules, {len(feats)} features, "
    f"{a.resamples} resamples (p floor {1 / (a.resamples + 1):.2g})")
rng = np.random.default_rng(a.seed)


def cliffs(x, y):
    ys = np.sort(y)
    gt = np.searchsorted(ys, x, side="left").sum()           # y < x
    lt = (len(ys) - np.searchsorted(ys, x, side="right")).sum()   # y > x
    return (gt - lt) / (len(x) * len(ys))


def bootstrap(blk_t, X_t, blk_c, X_c):
    """Block bootstrap of mean(X_t) - mean(X_c) per column; NaN entries are left out of that column."""
    blocks = np.unique(np.concatenate([blk_t, blk_c]))
    P = len(blocks)
    it, ic = np.searchsorted(blocks, blk_t), np.searchsorted(blocks, blk_c)
    F = X_t.shape[1]
    def sums(idx, X):
        ok = ~np.isnan(X)
        S = np.zeros((P, F)); C = np.zeros((P, F))
        np.add.at(S, idx, np.where(ok, X, 0.0)); np.add.at(C, idx, ok.astype(float))
        return S, C
    St, Ct = sums(it, X_t); Sc, Cc = sums(ic, X_c)
    d0 = St.sum(0) / Ct.sum(0) - Sc.sum(0) / Cc.sum(0)
    ge = np.zeros(F); allb = []
    done = 0
    while done < a.resamples:
        k = min(a.chunk, a.resamples - done)
        W = rng.multinomial(P, np.full(P, 1.0 / P), size=k).astype(float)
        with np.errstate(invalid="ignore", divide="ignore"):
            d = (W @ St) / (W @ Ct) - (W @ Sc) / (W @ Cc)        # a draw without one set's sites: NaN
        ge += ((np.abs(d - d0) >= np.abs(d0)) | np.isnan(d)).sum(0)   # a draw without one set's sites counts as extreme
        allb.append(d.astype(np.float32))
        done += k
    allb = np.concatenate(allb)
    p = (1 + ge) / (a.resamples + 1)
    lo, hi = np.nanpercentile(allb, [2.5, 97.5], axis=0)
    return d0, p, lo, hi, P


def bh(p):
    p = np.asarray(p, float); n = len(p)
    o = np.argsort(p); q = np.empty(n)
    q[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    return np.minimum(q, 1)


out = []
for uid, utype, fams in units:
    pooled = {}
    for f in fams:
        for s, c, m, b, x in data[f]:
            pooled.setdefault((s, c, m), (s, b, x))             # a position once per set
    for comp, (ts, cs) in COMP.items():
        cols = [j for j, k in enumerate(feats) if k != "gc" and not (comp == "background" and k.startswith("core_"))]
        T = [(b, x) for (s, b, x) in pooled.values() if s == ts]
        C = [(b, x) for (s, b, x) in pooled.values() if s == cs]
        base = dict(unit_id=uid, unit_type=utype, families="+".join(fams), comparison=comp)
        status = None
        if len(T) < a.min_sites or len(C) < a.min_sites:
            status = f"fewer than {a.min_sites} sites in a set"
        elif len({b for b, _ in T} | {b for b, _ in C}) < 2:
            status = "fewer than 2 blocks"
        if status:
            for j in cols:
                out.append({**base, "feature": feats[j], "n_target": len(T), "n_comparison": len(C), "status": status})
            continue
        bt = np.array([b for b, _ in T]); bc = np.array([b for b, _ in C])
        Xt = np.array([[x[j] for j in cols] for _, x in T]); Xc = np.array([[x[j] for j in cols] for _, x in C])
        d0, p, lo, hi, P = bootstrap(bt, Xt, bc, Xc)
        for k, j in enumerate(cols):
            xt, xc = Xt[:, k][~np.isnan(Xt[:, k])], Xc[:, k][~np.isnan(Xc[:, k])]
            if len(xt) < a.min_sites or len(xc) < a.min_sites:
                out.append({**base, "feature": feats[j], "n_target": len(xt), "n_comparison": len(xc),
                            "status": f"fewer than {a.min_sites} sites with this feature"})
                continue
            sd = math.sqrt(((len(xt) - 1) * xt.var(ddof=1) + (len(xc) - 1) * xc.var(ddof=1)) / (len(xt) + len(xc) - 2))
            out.append({**base, "feature": feats[j], "n_target": len(xt), "n_comparison": len(xc), "blocks": P,
                        "mean_target": xt.mean(), "mean_comparison": xc.mean(), "diff": d0[k], "ci_low": lo[k],
                        "ci_high": hi[k], "smd": d0[k] / sd if sd > 0 else np.nan, "cliffs_delta": cliffs(xt, xc),
                        "p": p[k], "p_floor": 1 / (a.resamples + 1), "resamples": a.resamples, "status": "tested"})
    log(f"{utype} {uid}: done")
for comp in COMP:
    for ut in ("family", "module"):
        idx = [i for i, r in enumerate(out) if r["comparison"] == comp and r["unit_type"] == ut and r["status"] == "tested"]
        for i, q in zip(idx, bh([out[i]["p"] for i in idx]) if idx else []):
            out[i]["q"] = q
cols = ["unit_id", "unit_type", "families", "comparison", "feature", "n_target", "n_comparison", "blocks", "mean_target",
        "mean_comparison", "diff", "ci_low", "ci_high", "smd", "cliffs_delta", "p", "q", "p_floor", "resamples", "status"]


def fmt(v):
    if v is None or (isinstance(v, float) and not math.isfinite(v)):
        return "NA"
    return f"{v:.6g}" if isinstance(v, (float, np.floating)) else str(v)


with open(a.out + ".tmp", "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for r in out:
        fh.write("\t".join(fmt(r.get(c)) for c in cols) + "\n")
os.replace(a.out + ".tmp", a.out)
log(f"wrote {a.out}: {sum(r['status'] == 'tested' for r in out)} tests")
