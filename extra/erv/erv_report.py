#!/usr/bin/env python3
"""One ERV report folder from a finished chipseq_crossrun output: where LTR/ERVK (optionally plus named
elements such as LTR7 and LTR17) sits in the genome, in the peaks, in the motif families and in CenSat.

Nothing in the crossrun is changed. Every table and figure is written to one folder (--out), together with
copies of the relevant tables and figures the pipeline already made, and a README naming each file.

Why this script exists: step 01 collapses the RepeatMasker annotation to class/family
(work/annot/repeatmasker.class.bed), so element names (LTR7, LTR17, HERVH-int ...) exist only in the original
annotation, and the bin table collapses RepeatMasker further to the class (LTR), so the binding models cannot
see ERVK at all. This script goes back to the original annotation and keeps the names.

Usage (cluster login node, crossrun environment active; minutes):
  python3 extra/erv/erv_report.py --crossrun <outdir> [--annotation <bigBed|bed|rmsk.txt|.out>]
      [--out DIR] [--family ERVK ...] [--name LTR7 --name LTR17] [--erv-like-pct 20]
      [--q12 chr1:START-END] [--q12-gap 100000] [--top20-fasta peaks.fa] [--top-n 20]
  --annotation defaults to the repeatmasker: path recorded in work/config.env (the file step 01 read).
  --family matches the RepeatMasker family field exactly (ERVK); --name matches the element name, either
  exactly or as a prefix when it ends in '*' (LTR7* takes LTR7, LTR7B, LTR7Y ...). Names are reported one by
  one and as the union ("ERV set").
  --genome-wide also counts the genome-wide FIMO sites (work/bins/fimo) in the ERV set: it reads ~10^8 sites,
  so submit that with sbatch rather than running it on the login node.

Coordinates: BED, 0-based half-open, throughout (bigBedToBed and the pipeline's own files are BED; UCSC
rmsk.txt is BED; a RepeatMasker .out line is 1-based closed and is converted on read).
"""
import argparse
import glob
import gzip
import os
import re
import shutil
import subprocess
import sys
from math import lgamma
from datetime import datetime, timezone

import numpy as np
import pandas as pd

# ---------------------------------------------------------------------------------------------- helpers

def log(*a):
    print("[erv_report]", *a, file=sys.stderr, flush=True)


def die(*a):
    log("ERROR:", *a)
    sys.exit(1)


def open_any(path):
    with open(path, "rb") as fh:
        magic = fh.read(2)
    return gzip.open(path, "rt") if magic == b"\x1f\x8b" else open(path)


def read_env(work):
    """work/config.env: 'export KEY=value' lines written by step 0."""
    env = {}
    with open(os.path.join(work, "config.env")) as fh:
        for line in fh:
            m = re.match(r'\s*export\s+([A-Za-z_][A-Za-z0-9_]*)=(.*)', line)
            if m:
                env[m.group(1)] = m.group(2).strip().strip('"').strip("'")
    return env


def parse_rmsk(line):
    """(chrom, start, end, name, cls, family) from one annotation line, or None.

    Mirrors the format detection of bin/features_to_classbed.py (UCSC rmsk.txt, RepeatMasker .out, BED6+2 with
    class in column 7 and family in column 8, and BED whose name is 'LTR7#LTR/ERV1'), but keeps the element name."""
    s = line.rstrip("\n")
    if not s or s.startswith(("#", "track", "browser")):
        return None
    f = s.split("\t")
    # UCSC rmsk.txt: bin sw div del ins genoName genoStart genoEnd genoLeft strand repName repClass repFamily
    if len(f) >= 13 and f[0].isdigit() and f[6].isdigit() and f[7].isdigit() and f[9] in "+-":
        return f[5], int(f[6]), int(f[7]), f[10], f[11].rstrip("?"), f[12].rstrip("?")
    ws = s.split()
    # RepeatMasker .out: score div del ins query qbegin qend (left) strand repeat class/family   (1-based closed)
    if len(ws) >= 11 and ws[0].isdigit() and ws[5].isdigit() and ws[6].isdigit() and ws[8] in ("+", "C"):
        cls, _, fam = ws[10].partition("/")
        return ws[4], int(ws[5]) - 1, int(ws[6]), ws[9], cls.rstrip("?"), (fam or cls).rstrip("?")
    if len(f) < 4 or not f[1].isdigit() or not f[2].isdigit():
        return None
    chrom, start, end, name = f[0], int(f[1]), int(f[2]), f[3]
    if len(f) >= 8 and f[6] not in ("", ".", "NA") and not f[6].replace(".", "").isdigit():
        return chrom, start, end, name, f[6].rstrip("?"), (f[7] or f[6]).rstrip("?")
    if "#" in name:
        nm, _, cf = name.partition("#")
        cls, _, fam = cf.partition("/")
        return chrom, start, end, nm, cls.rstrip("?"), (fam or cls).rstrip("?")
    return None                                   # no class/family: cannot tell ERVK from anything else


def read_annotation(path, tmpdir):
    """The annotation as a DataFrame chrom, start, end, name, class, family."""
    if path.lower().endswith((".bb", ".bigbed")):
        if not shutil.which("bigBedToBed"):
            die("bigBedToBed is needed for ", path, " (conda package ucsc-bigbedtobed)")
        bed = os.path.join(tmpdir, "annotation.bed")
        log(f"bigBedToBed {path}")
        subprocess.run(["bigBedToBed", path, bed], check=True)
        handle, close = open(bed), True
    else:
        handle, close = open_any(path), True
    rows, skipped = [], 0
    with handle as fh:
        for line in fh:
            r = parse_rmsk(line)
            if r is None:
                skipped += 1
            else:
                rows.append(r)
    if not rows:
        die(path, ": no record with a class/family field could be parsed (", skipped, " lines skipped). ",
            "A BED without class and family cannot distinguish ERVK; use the full annotation.")
    df = pd.DataFrame(rows, columns=["chrom", "start", "end", "name", "class", "family"])
    log(f"{path}: {len(df):,} records parsed, {skipped:,} lines skipped (headers and unparsable lines)")
    return df


def read_bed4(path, names=("chrom", "start", "end", "label")):
    df = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2, 3], names=list(names),
                     dtype={names[0]: str, names[3]: str}, comment="#")
    return df.dropna(subset=[names[1], names[2]])


def overlap_pairs(a, b):
    """Indices (ia, ib) of every overlapping pair between two interval frames (chrom, start, end), BED half-open.

    Per chromosome: for each a-interval, the b-intervals whose start is before a.end are candidates (searchsorted
    on sorted b starts) and those whose running maximum end is after a.start overlap. Done by scanning the
    candidate block, which is small here (repeat copies and peaks, not whole-genome tilings)."""
    out_a, out_b = [], []
    for chrom, ga in a.groupby("chrom", sort=False):
        gb = b[b.chrom == chrom]
        if gb.empty:
            continue
        bs = gb.start.values
        be = gb.end.values
        order = np.argsort(bs, kind="mergesort")
        bs, be, bidx = bs[order], be[order], gb.index.values[order]
        hi = np.searchsorted(bs, ga.end.values, side="left")     # b.start < a.end
        for ai, h, s0 in zip(ga.index.values, hi, ga.start.values):
            if h == 0:
                continue
            j = np.nonzero(be[:h] > s0)[0]                       # b.end > a.start
            if j.size:
                out_a.append(np.full(j.size, ai))
                out_b.append(bidx[j])
    if not out_a:
        return np.array([], dtype=np.int64), np.array([], dtype=np.int64)
    return np.concatenate(out_a), np.concatenate(out_b)


def in_any(points, merged):
    """Boolean per point (chrom, pos): does a merged, non-overlapping interval of `merged` cover it?

    Vectorised: the candidate is the last interval whose start is at or before the point, and it covers the point
    when its end is past it. Only correct for merged intervals, which is why callers merge first."""
    hit = np.zeros(len(points), dtype=bool)
    if not len(points) or not len(merged):
        return hit
    for chrom, gp in points.groupby("chrom", sort=False):
        gi = merged[merged.chrom == chrom]
        if gi.empty:
            continue
        s_, e_ = gi.start.values, gi.end.values              # merge_intervals returns them sorted per chromosome
        pos = gp.pos.values
        h = np.searchsorted(s_, pos, side="right") - 1
        ok = h >= 0
        if ok.any():
            covered = np.zeros(len(pos), dtype=bool)
            covered[ok] = e_[h[ok]] > pos[ok]
            hit[gp.index.values] = covered
    return hit


def fisher_2x2(a, b, c, d):
    """Two-sided Fisher's exact p for [[a, b], [c, d]]: the sum of hypergeometric probabilities no greater than the
    observed one (the rule R's fisher.test uses). scipy is not a dependency of this project, so this is by hand."""
    n = a + b + c + d
    if min(a, b, c, d) < 0 or n == 0:
        return float("nan")
    r1, c1 = a + b, a + c
    lo, hi = max(0, c1 - (n - r1)), min(r1, c1)
    lchoose = lambda m, k: lgamma(m + 1) - lgamma(k + 1) - lgamma(m - k + 1)
    const = lchoose(n, c1)
    logp = np.array([lchoose(r1, k) + lchoose(n - r1, c1 - k) - const for k in range(lo, hi + 1)])
    pr = np.exp(logp - logp.max())
    pr /= pr.sum()
    obs = pr[a - lo]
    return float(min(1.0, pr[pr <= obs * (1 + 1e-7)].sum()))


def merge_intervals(df, gap=0):
    """Merge overlapping or nearly touching intervals per chromosome."""
    out = []
    for chrom, g in df.sort_values(["chrom", "start"]).groupby("chrom", sort=False):
        cs = ce = None
        for s, e in zip(g.start.values, g.end.values):
            if cs is None:
                cs, ce = s, e
            elif s - ce <= gap:
                ce = max(ce, e)
            else:
                out.append((chrom, cs, ce)); cs, ce = s, e
        if cs is not None:
            out.append((chrom, cs, ce))
    return pd.DataFrame(out, columns=["chrom", "start", "end"])


def _count_chunk(chrom_list, pos_list, merged_any, per_name, counts):
    """Count a chunk of site midpoints inside the ERV set and inside each element name. Returns the chunk size."""
    P = pd.DataFrame({"chrom": chrom_list, "pos": pos_list})
    counts["__any__"] = counts.get("__any__", 0) + int(in_any(P, merged_any).sum())
    for nm, m in per_name.items():
        counts[nm] = counts.get(nm, 0) + int(in_any(P, m).sum())
    return len(P)


def write(df, out, name, note, readme):
    """Write one table and record a line for the README."""
    path = os.path.join(out, name + ".tsv")
    tmp = path + ".tmp"
    df.to_csv(tmp, sep="\t", index=False, na_rep="")
    os.replace(tmp, path)                                     # written only on success
    readme.append((name + ".tsv", f"{len(df)} rows. {note}"))
    log(f"wrote {name}.tsv ({len(df)} rows)")


# ---------------------------------------------------------------------------------------------- chr1q12

def define_q12(cen, opt, readme):
    """chr1q12 as the Hsat2/Hsat3 block on the q arm of chr1, from the CenSat annotation.

    The classes hsat2 and hsat3 on chr1 are merged with a gap tolerance (--q12-gap), blocks that start before the
    end of the chr1 alpha-satellite higher-order array (classes active_hor / hor, the centromere) are dropped, and
    the largest remaining block is used. --q12 chr1:START-END overrides this (BED, 0-based half-open).
    This is the satellite block people mean by 1q12; it is not a cytoband call, and the project has no cytoband
    annotation. The coordinates used are written to the README and to erv00_inputs.tsv."""
    if opt.q12:
        m = re.fullmatch(r"(\w+):(\d+)-(\d+)", opt.q12.replace(",", ""))
        if not m:
            die("--q12 must look like chr1:123000-456000")
        q = (m.group(1), int(m.group(2)), int(m.group(3)))
        how = "given with --q12"
    else:
        hs = cen[(cen.chrom == "chr1") & (cen.label.str.lower().isin(["hsat2", "hsat3"]))]
        hor = cen[(cen.chrom == "chr1") & (cen.label.str.lower().isin(["active_hor", "hor"]))]
        if hs.empty:
            log("WARNING: no hsat2 / hsat3 record on chr1 in the CenSat annotation: no chr1q12 column")
            return None, "not defined (no chr1 hsat2 / hsat3 records)"
        blocks = merge_intervals(hs, gap=opt.q12_gap)
        if not hor.empty:
            cen_end = int(hor.end.max())
            after = blocks[blocks.start >= cen_end]
            if after.empty:
                log(f"WARNING: no chr1 hsat2 / hsat3 block starts after the alpha-satellite array (ends {cen_end:,}); "
                    "using the largest block on the chromosome instead")
                after = blocks
        else:
            log("WARNING: no active_hor / hor record on chr1: the q-arm side cannot be checked")
            after = blocks
        b = after.assign(w=after.end - after.start).sort_values("w").iloc[-1]
        q = ("chr1", int(b.start), int(b.end))
        how = (f"largest merged hsat2 / hsat3 block on the q arm of chr1 (gap tolerance {opt.q12_gap:,} bp"
               + (f", after the alpha-satellite array ending at {int(hor.end.max()):,}" if not hor.empty else "") + ")")
    log(f"chr1q12 = {q[0]}:{q[1]:,}-{q[2]:,} ({(q[2] - q[1]) / 1e6:.2f} Mb), {how}")
    return q, f"{q[0]}:{q[1]}-{q[2]} ({(q[2] - q[1]) / 1e6:.2f} Mb), {how}"


# ---------------------------------------------------------------------------------------------- main

def main():
    ap = argparse.ArgumentParser(description="ERV report from a finished chipseq_crossrun output folder")
    ap.add_argument("--crossrun", required=True, help="the run's output folder (holds work/, tables/, figures/)")
    ap.add_argument("--annotation", help="RepeatMasker annotation with element names (default: repeatmasker: from work/config.env)")
    ap.add_argument("--out", help="output folder (default <crossrun>/extra/erv)")
    ap.add_argument("--family", action="append", default=[], help="RepeatMasker family, exact (default ERVK)")
    ap.add_argument("--name", action="append", default=[], help="element name; 'LTR7*' takes every name starting with LTR7")
    ap.add_argument("--erv-like-pct", type=float, default=20.0, help="a motif family is ERV-like when this %% of its peak sites are in the ERV set")
    ap.add_argument("--top20-fasta", help="FASTA of the top peaks: the motif families are scanned in it with FIMO")
    ap.add_argument("--top-n", type=int, default=20, help="how many top peaks by signal_value to tabulate (default 20)")
    ap.add_argument("--q12", help="chr1q12 as chr1:START-END (BED, 0-based half-open); default: worked out from CenSat")
    ap.add_argument("--q12-gap", type=int, default=100000, help="gap tolerance when merging the chr1 hsat2/hsat3 arrays")
    ap.add_argument("--genome-wide", action="store_true", help="also count the genome-wide FIMO sites in the ERV set (slow: use sbatch)")
    opt = ap.parse_args()
    if not opt.family and not opt.name:
        opt.family = ["ERVK"]

    run = os.path.abspath(opt.crossrun)
    work, tables, figures = (os.path.join(run, d) for d in ("work", "tables", "figures"))
    for d in (work, tables):
        os.path.isdir(d) or die(d, " not found: --crossrun must be a finished run's output folder")
    out = os.path.abspath(opt.out) if opt.out else os.path.join(run, "extra", "erv")
    os.makedirs(out, exist_ok=True)
    tmpdir = os.path.join(out, ".tmp")
    os.makedirs(tmpdir, exist_ok=True)
    env = read_env(work)
    readme, inputs = [], []
    stamp = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

    ann_path = opt.annotation or env.get("REPEATMASKER", "")
    ann_path or die("no annotation: pass --annotation (work/config.env has no repeatmasker path)")
    os.path.exists(ann_path) or die(ann_path, " not found")
    A = read_annotation(ann_path, tmpdir)

    # ---- the ERV set: families by exact match, names exactly or by prefix with '*'
    sel = pd.Series(False, index=A.index)
    chosen = {}
    for fam in opt.family:
        m = A.family == fam
        chosen[f"family:{fam}"] = int(m.sum())
        sel |= m
    for nm in opt.name:
        m = A.name.str.startswith(nm[:-1]) if nm.endswith("*") else (A.name == nm)
        chosen[f"name:{nm}"] = int(m.sum())
        sel |= m
    for k, n in chosen.items():
        log(f"selected {k}: {n:,} records")
        if n == 0:
            log(f"WARNING: {k} matched nothing. Families present: {', '.join(sorted(A.family.unique())[:15])} ...")
    E = A[sel].copy().reset_index(drop=True)
    if E.empty:
        die("the ERV set is empty: nothing matched --family / --name in ", ann_path)
    E["element"] = E["class"] + "/" + E["family"] + ":" + E["name"]
    log(f"ERV set: {len(E):,} copies, {int((E.end - E.start).sum()) / 1e6:.2f} Mb, "
        f"{E.name.nunique()} distinct element names")
    write(E[["chrom", "start", "end", "name", "class", "family"]].sort_values(["chrom", "start"]),
          out, "erv00_sites", "Every selected repeat copy (BED, 0-based half-open) with its element name, class "
          "and family. The source of every count in this folder.", readme)
    inputs += [("annotation", ann_path), ("selection", "; ".join(f"{k}={v}" for k, v in chosen.items())),
               ("erv_copies", str(len(E))), ("erv_bp", str(int((E.end - E.start).sum())))]

    # ---- 1. copies and bp per chromosome, with a chr1q12 column
    cen_path = env.get("CENSAT") and os.path.join(work, "annot", "censat.class.bed")
    cen = read_bed4(cen_path) if cen_path and os.path.exists(cen_path) else pd.DataFrame(columns=["chrom", "start", "end", "label"])
    q12, q12_note = define_q12(cen, opt, readme) if len(cen) else (None, "not defined (no CenSat annotation)")
    inputs.append(("chr1q12", q12_note))
    E["in_q12"] = False
    if q12:
        E.loc[(E.chrom == q12[0]) & (E.end > q12[1]) & (E.start < q12[2]), "in_q12"] = True
    E["bp"] = E.end - E.start
    by_chrom = E.groupby(["name", "chrom"], as_index=False).agg(copies=("bp", "size"), bp=("bp", "sum"))
    wide = by_chrom.pivot(index="name", columns="chrom", values="copies").fillna(0).astype(int)
    wide.insert(0, "copies_total", wide.sum(axis=1))
    wide.insert(1, "bp_total", E.groupby("name").bp.sum().reindex(wide.index).fillna(0).astype(int))
    wide.insert(2, "copies_chr1q12", E[E.in_q12].groupby("name").size().reindex(wide.index).fillna(0).astype(int))
    wide.insert(3, "bp_chr1q12", E[E.in_q12].groupby("name").bp.sum().reindex(wide.index).fillna(0).astype(int))
    wide = wide.reset_index()
    total = {"name": "ALL"}
    for c in wide.columns[1:]:
        total[c] = int(wide[c].sum())
    wide = pd.concat([wide, pd.DataFrame([total])], ignore_index=True)
    write(wide, out, "erv01_sites_by_chromosome",
          "Copies of each element name per chromosome, plus copies and bp in chr1q12 (see erv00_inputs.tsv for the "
          "coordinates used). Row ALL = the whole ERV set. bp_total counts the copies' own lengths.", readme)

    # ---- 2. peaks overlapping the ERV set, with their signal
    peaks_dir = os.path.join(work, "peaks")
    pk_files = sorted(glob.glob(os.path.join(peaks_dir, "*.bed5")))
    pk_files or die("no work/peaks/*.bed5: run step 01 first")
    Emerged = merge_intervals(E[["chrom", "start", "end"]])
    per_name_merged = {nm: merge_intervals(g[["chrom", "start", "end"]]) for nm, g in E.groupby("name")}
    cen_merged = {lb: merge_intervals(g[["chrom", "start", "end"]]) for lb, g in cen.groupby("label")} if len(cen) else {}
    peak_rows, overlap_rows = [], []
    for f in pk_files:
        s = os.path.basename(f)[:-5]
        P = pd.read_csv(f, sep="\t", header=None, names=["chrom", "start", "end", "peak_id", "summit"],
                        dtype={"chrom": str, "peak_id": str})
        info_f = os.path.join(peaks_dir, s + ".info.tsv")
        if os.path.exists(info_f):
            I = pd.read_csv(info_f, sep="\t", dtype={"chrom": str})
            P = P.merge(I[["chrom", "start", "end", "width", "signal_value", "neglog10_p", "neglog10_q"]],
                        on=["chrom", "start", "end"], how="left")
        else:
            log(f"WARNING: {info_f} missing: no signal_value for {s}")
            for c in ("width", "signal_value", "neglog10_p", "neglog10_q"):
                P[c] = np.nan
        P["sample_id"] = s
        P["mid"] = (P.start + P.end) // 2
        mid = P[["chrom"]].assign(pos=P["mid"].values)
        P["erv_overlap"] = False
        ia, ib = overlap_pairs(P[["chrom", "start", "end"]], E[["chrom", "start", "end"]])
        if len(ia):
            P.loc[np.unique(ia), "erv_overlap"] = True
            ov = pd.DataFrame({"sample_id": s, "peak_id": P.peak_id.values[ia], "chrom": P.chrom.values[ia],
                               "peak_start": P.start.values[ia], "peak_end": P.end.values[ia],
                               "signal_value": P.signal_value.values[ia], "element": E.name.values[ib],
                               "element_class_family": (E["class"] + "/" + E["family"]).values[ib],
                               "element_start": E.start.values[ib], "element_end": E.end.values[ib]})
            ov["overlap_bp"] = (np.minimum(ov.peak_end, ov.element_end) - np.maximum(ov.peak_start, ov.element_start))
            ov["summit_in_element"] = (P["mid"].values[ia] >= E.start.values[ib]) & (P["mid"].values[ia] < E.end.values[ib])
            overlap_rows.append(ov)
        P["erv_midpoint"] = in_any(mid, Emerged)
        P["censat_class"] = ""
        for lb, m in cen_merged.items():
            hit = in_any(mid, m)
            P.loc[hit & (P.censat_class == ""), "censat_class"] = lb
        P.loc[P.censat_class == "", "censat_class"] = "outside_censat"
        if q12:
            P["in_chr1q12"] = (P.chrom == q12[0]) & (P["mid"] >= q12[1]) & (P["mid"] < q12[2])
        else:
            P["in_chr1q12"] = False
        peak_rows.append(P)
    PK = pd.concat(peak_rows, ignore_index=True)
    OV = pd.concat(overlap_rows, ignore_index=True) if overlap_rows else pd.DataFrame(
        columns=["sample_id", "peak_id", "chrom", "peak_start", "peak_end", "signal_value", "element",
                 "element_class_family", "element_start", "element_end", "overlap_bp", "summit_in_element"])
    write(OV.sort_values(["sample_id", "chrom", "peak_start"]), out, "erv02_peaks_in_erv",
          "One row per peak x overlapping repeat copy: the peak, its signal_value (MACS fold enrichment), the "
          "element, the overlap in bp, and whether the peak midpoint falls inside the element. A peak overlapping "
          "two copies has two rows.", readme)

    # ---- 3. tested and summarised, per sample
    uni = PK.copy()
    rows = []
    for s, g in uni.groupby("sample_id"):
        others = uni[uni.sample_id != s]
        a = int(g.erv_overlap.sum()); b = len(g) - a
        c = int(others.erv_overlap.sum()); d = len(others) - c
        odds = (a * d / (b * c)) if b and c else np.nan
        p = fisher_2x2(a, b, c, d)
        rows.append(dict(sample_id=s, n_peaks=len(g), peaks_in_erv=a, pct_peaks_in_erv=100 * a / max(len(g), 1),
                         peaks_with_midpoint_in_erv=int(g.erv_midpoint.sum()),
                         peaks_in_chr1q12=int(g.in_chr1q12.sum()),
                         peaks_in_erv_other_samples=c, n_peaks_other_samples=len(others),
                         odds_ratio_vs_other_samples=odds, p_value_vs_other_samples=p,
                         median_signal_in_erv=g.loc[g.erv_overlap, "signal_value"].median(),
                         median_signal_outside_erv=g.loc[~g.erv_overlap, "signal_value"].median()))
    SUM = pd.DataFrame(rows)
    pv = SUM.p_value_vs_other_samples.values
    ok = np.isfinite(pv)
    q = np.full(len(pv), np.nan)
    if ok.sum():
        o = np.argsort(pv[ok]); r = np.empty(ok.sum()); r[o] = np.arange(1, ok.sum() + 1)
        q[ok] = np.minimum.accumulate((pv[ok] * ok.sum() / r)[o][::-1])[::-1][np.argsort(o)]
    SUM["q_value_bh"] = q
    write(SUM, out, "erv03_peaks_in_erv_summary",
          "Per sample: peaks overlapping the ERV set and the share of its peaks, peaks whose midpoint is inside an "
          "element (the pipeline's own overlap rule), peaks in chr1q12, and a two-sided Fisher test of this "
          "sample's share against all other samples pooled (BH over samples), with the median signal_value in and "
          "outside the ERV set. The shuffled-peak null for the whole LTR/ERVK class is in "
          "table03a_repeat_enrichment_erv.tsv, copied here.", readme)

    # ---- 4. motif sites inside the ERV set (sites in peak windows; --genome-wide adds the whole-genome scans)
    site_files = sorted(glob.glob(os.path.join(work, "scan", "*.peaks.sites.bed.gz")))
    fam_rows = []
    for f in site_files:
        s = os.path.basename(f)[: -len(".peaks.sites.bed.gz")]
        S = pd.read_csv(f, sep="\t", header=None, usecols=[0, 1, 2, 3],
                        names=["chrom", "start", "end", "family_id"], dtype={"chrom": str, "family_id": str})
        if S.empty:
            continue
        S["pos"] = (S.start + S.end) // 2                       # the site midpoint, as the pipeline labels sites
        mid = S[["chrom"]].assign(pos=S["pos"].values)
        S["in_erv"] = in_any(mid, Emerged)
        for nm, mg in per_name_merged.items():
            S["e_" + nm] = in_any(mid, mg)
        g = S.groupby("family_id")
        agg = g.agg(sites_in_peaks=("in_erv", "size"), sites_in_erv=("in_erv", "sum"))
        for nm in per_name_merged:
            agg["sites_in_" + nm] = g["e_" + nm].sum()
        agg["sample_id"] = s
        fam_rows.append(agg.reset_index())
    if not fam_rows:
        log("WARNING: no work/scan/*.peaks.sites.bed.gz: no motif-site tables")
        MS = pd.DataFrame(columns=["family_id", "sample_id", "sites_in_peaks", "sites_in_erv"])
    else:
        MS = pd.concat(fam_rows, ignore_index=True)
        write(MS.sort_values(["sample_id", "family_id"]), out, "erv04_motif_sites_in_erv_per_sample",
              "Per sample and motif family: motif sites in the sample's peak windows, how many of them fall in the "
              "ERV set (site midpoint inside a copy) and in each element name.", readme)
    if len(MS):
        tot = MS.groupby("family_id", as_index=False).agg(
            sites_in_peaks=("sites_in_peaks", "sum"), sites_in_erv=("sites_in_erv", "sum"),
            **{("sites_in_" + nm): (("sites_in_" + nm), "sum") for nm in per_name_merged})
        tot["pct_sites_in_erv"] = 100 * tot.sites_in_erv / tot.sites_in_peaks.clip(lower=1)
        tot["erv_like"] = tot.pct_sites_in_erv >= opt.erv_like_pct
    else:
        tot = pd.DataFrame(columns=["family_id", "sites_in_peaks", "sites_in_erv", "pct_sites_in_erv", "erv_like"])

    # Dfam evidence: families whose matched repeat consensus names look like an ERV / LTR element
    dfam_f = os.path.join(tables, "table02m_dfam_matches.tsv")
    if os.path.exists(dfam_f) and len(tot):
        DF = pd.read_csv(dfam_f, sep="\t")
        key = "dfam_sequence" if "dfam_sequence" in DF.columns else DF.columns[1]
        pat = "|".join([re.escape(x) for x in opt.name] + [re.escape(f) for f in opt.family] + ["ERV", "HERV", "LTR"])
        hit = DF[DF[key].astype(str).str.contains(pat, case=False, regex=True)]
        best = hit.sort_values("best_p").groupby("family_id", as_index=False).first() if "family_id" in hit.columns else pd.DataFrame()
        if len(best):
            tot = tot.merge(best[["family_id", key, "best_p"]].rename(
                columns={key: "dfam_best_erv_like_match", "best_p": "dfam_best_p"}), on="family_id", how="left")
    if len(tot):
        write(tot.sort_values("pct_sites_in_erv", ascending=False), out, "erv05_erv_like_families",
              f"Per motif family, pooled over samples: motif sites in peak windows, how many fall in the ERV set, "
              f"the percentage, and erv_like = percentage at or above --erv-like-pct ({opt.erv_like_pct:g}%). Where "
              "table02m_dfam_matches.tsv exists, the family's best-matching repeat consensus whose name contains "
              "ERV, HERV, LTR or a selected element, with its p-value. The threshold is a reporting cut, not a test.",
              readme)

    # ---- 4b. genome-wide motif sites in the ERV set (optional: reads the whole FIMO cache)
    if opt.genome_wide:
        fam_index = os.path.join(work, "bins", "fimo", "families.tsv")
        os.path.exists(fam_index) or die(fam_index, " missing: --genome-wide needs the genome-wide scans of step 05")
        alias = {}
        al = os.path.join(work, "annot", "chrom_alias.tsv")
        if os.path.exists(al):
            for line in open(al):
                f = line.rstrip("\n").split("\t")
                if len(f) >= 2 and f[0] and f[1]:
                    alias[f[0]] = f[1]
        FI = pd.read_csv(fam_index, sep="\t", dtype=str)
        rows = []
        for _, fr in FI.iterrows():
            fpath = os.path.join(work, "bins", "fimo", f"{fr['family']}.{fr['key']}.tsv.gz")
            if not os.path.exists(fpath):
                log(f"WARNING: {fpath} missing: {fr['family']} skipped")
                continue
            seen, n_read, n_dup, counts = set(), 0, 0, {}
            total = 0
            with gzip.open(fpath, "rt") as fh:
                buf_c, buf_p = [], []
                for line in fh:
                    if line.startswith(("motif_id", "#")) or not line.strip():
                        continue
                    f = line.split("\t", 6)
                    n_read += 1
                    c = alias.get(f[2], f[2])
                    st, sp = int(f[3]), int(f[4])
                    k = (c, st, sp)
                    if k in seen:                       # the same site on the other strand (as genome_sites.py)
                        n_dup += 1
                        continue
                    seen.add(k)
                    buf_c.append(c)
                    buf_p.append((st - 1 + sp) // 2)    # FIMO is 1-based closed -> 0-based midpoint
                    if len(buf_c) >= 2_000_000:
                        total += _count_chunk(buf_c, buf_p, Emerged, per_name_merged, counts)
                        buf_c, buf_p = [], []
                if buf_c:
                    total += _count_chunk(buf_c, buf_p, Emerged, per_name_merged, counts)
            row = dict(family_id=fr["family"], sites_genome_wide=total, sites_in_erv=counts.get("__any__", 0))
            for nm in per_name_merged:
                row["sites_in_" + nm] = counts.get(nm, 0)
            row["pct_sites_in_erv"] = 100 * row["sites_in_erv"] / max(total, 1)
            rows.append(row)
            log(f"genome-wide {fr['family']}: {n_read:,} rows, {n_dup:,} palindrome duplicates, "
                f"{total:,} sites, {row['sites_in_erv']:,} in the ERV set")
        if rows:
            GW = pd.DataFrame(rows)
            write(GW.sort_values("pct_sites_in_erv", ascending=False), out, "erv04b_motif_sites_in_erv_genome_wide",
                  "Per motif family, over the whole genome (work/bins/fimo, the same scans step 05 and step 17 use): "
                  "sites whose midpoint falls in the ERV set and in each element name. Palindromic duplicates are "
                  "counted once, as in genome_sites.py. Not restricted to peaks.", readme)

    # ---- 5. modules
    fm_f = os.path.join(work, "motifs", "family_modules.tsv")
    if os.path.exists(fm_f) and len(tot):
        FM = pd.read_csv(fm_f, sep="\t", dtype=str)
        FM = FM[FM.membership == "primary"][["family_id", "module_id"]]
        MOD = tot.merge(FM, on="family_id", how="left")
        MOD["module_id"] = MOD.module_id.fillna("(no module)")
        mod = MOD.groupby("module_id", as_index=False).agg(
            n_families=("family_id", "size"), n_families_erv_like=("erv_like", "sum"),
            sites_in_peaks=("sites_in_peaks", "sum"), sites_in_erv=("sites_in_erv", "sum"),
            families=("family_id", lambda x: ";".join(sorted(x))))
        mod["pct_sites_in_erv"] = 100 * mod.sites_in_erv / mod.sites_in_peaks.clip(lower=1)
        mod["erv_like"] = mod.pct_sites_in_erv >= opt.erv_like_pct
        write(mod.sort_values("pct_sites_in_erv", ascending=False), out, "erv06_erv_like_modules",
              "Per motif module (primary memberships from work/motifs/family_modules.tsv, families without a module "
              "pooled as '(no module)'): member families, how many of them are ERV-like, and the module's own share "
              "of motif sites in the ERV set.", readme)
    else:
        mod = pd.DataFrame()

    # ---- 6. CenSat classes by ERV copies and by ERV-like family sites
    if len(cen):
        rows = []
        erv_like_fams = set(tot.loc[tot.erv_like, "family_id"]) if len(tot) else set()
        emid = E[["chrom"]].assign(pos=((E.start + E.end) // 2).values)
        for lb, m in cen_merged.items():
            hit = in_any(emid, m)
            rows.append(dict(censat_class=lb, censat_bp=int((m.end - m.start).sum()),
                             erv_copies=int(hit.sum()), erv_bp=int(E.bp.values[hit].sum())))
        CS = pd.DataFrame(rows)
        CS.loc[len(CS)] = dict(censat_class="outside_censat", censat_bp=np.nan,
                               erv_copies=int(len(E) - CS.erv_copies.sum()),
                               erv_bp=int(E.bp.sum() - CS.erv_bp.sum()))
        CS["pct_of_erv_copies"] = 100 * CS.erv_copies / max(len(E), 1)
        CS["erv_bp_per_mb_of_class"] = CS.erv_bp / (CS.censat_bp / 1e6)
        gs_f = os.path.join(tables, "table02f_genome_sites_by_censat.tsv")
        if os.path.exists(gs_f) and erv_like_fams:
            GS = pd.read_csv(gs_f, sep="\t")
            sub = GS[GS.family_id.isin(erv_like_fams)].groupby("label", as_index=False).agg(
                erv_like_family_sites=("n_sites", "sum"), erv_like_family_sites_in_peaks=("n_sites_in_peaks", "sum"))
            CS = CS.merge(sub.rename(columns={"label": "censat_class"}), on="censat_class", how="left")
        write(CS.sort_values("erv_copies", ascending=False), out, "erv07_censat_by_erv",
              "Per CenSat class: its bp, how many ERV copies have their midpoint in it, their bp, the share of all "
              "ERV copies, and ERV bp per Mb of the class. Where table02f exists, the genome-wide motif sites of the "
              "ERV-like families in that class, in total and in peaks.", readme)

    # ---- 7. the top peaks by signalValue, and the ERV-like motif sites in a FASTA of them
    top = PK.dropna(subset=["signal_value"]).sort_values("signal_value", ascending=False)
    topn = top.groupby("sample_id", group_keys=False).head(opt.top_n)[
        ["sample_id", "peak_id", "chrom", "start", "end", "width", "signal_value", "neglog10_q",
         "erv_overlap", "erv_midpoint", "censat_class", "in_chr1q12"]]
    topn = topn.sort_values(["sample_id", "signal_value"], ascending=[True, False])
    topn["rank_in_sample"] = topn.groupby("sample_id").cumcount() + 1
    write(topn, out, "erv08_top_peaks",
          f"The top {opt.top_n} peaks of each sample by signal_value, with whether they overlap the ERV set, "
          "whether their midpoint is inside an element, their CenSat class and whether they lie in chr1q12.", readme)

    if opt.top20_fasta:
        os.path.exists(opt.top20_fasta) or die(opt.top20_fasta, " not found")
        reps = os.path.join(work, "motifs", "family_reps.meme")
        os.path.exists(reps) or die(reps, " missing (step 04): cannot scan the FASTA")
        thresh = env.get("FIMO_THRESH", "1e-4")
        pre = env.get("MEME_PREFIX", "")
        ver = subprocess.run(([pre] if pre else []) + ["fimo", "--version"], capture_output=True, text=True).stdout.strip()
        # --no-pgc from fimo 5.5.4 on, as bin/lib.sh's pgc_flag does; it must come before the positional arguments
        pgc = ["--no-pgc"] if ver and tuple(int(x) for x in re.findall(r"\d+", ver)[:3]) >= (5, 5, 4) else []
        cmd = ([pre] if pre else []) + ["fimo", "--text", "--skip-matched-sequence"] + pgc + \
            ["--verbosity", "1", "--thresh", str(thresh), reps, opt.top20_fasta]
        log("scanning the FASTA: " + " ".join(cmd))
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode != 0:
            die("fimo failed: " + (r.stderr.strip().splitlines() or [""])[-1])
        F = pd.read_csv(pd.io.common.StringIO(r.stdout), sep="\t") if hasattr(pd.io.common, "StringIO") else \
            pd.read_csv(__import__("io").StringIO(r.stdout), sep="\t")
        F.columns = [c.strip() for c in F.columns]
        seqcol = "sequence_name" if "sequence_name" in F.columns else F.columns[2]
        famcol = "motif_id" if "motif_id" in F.columns else F.columns[0]
        F = F[~F[famcol].astype(str).str.startswith("#")]
        erv_like_fams = set(tot.loc[tot.erv_like, "family_id"]) if len(tot) else set()
        F["erv_like_family"] = F[famcol].isin(erv_like_fams)
        sites = F.groupby([seqcol, famcol], as_index=False).agg(n_sites=("start", "size"), best_p=("p-value", "min"))
        sites["erv_like_family"] = sites[famcol].isin(erv_like_fams)
        sites = sites.rename(columns={seqcol: "sequence_name", famcol: "family_id"})
        write(sites.sort_values(["sequence_name", "n_sites"], ascending=[True, False]), out,
              "erv09_top_peak_fasta_sites",
              f"FIMO (threshold {thresh}, the pipeline's motifs.fimo_thresh) of every motif family representative in "
              "the sequences of --top20-fasta: sites per sequence and family, the best p-value, and whether the "
              "family is ERV-like by erv05. One row per sequence x family.", readme)
        per_seq = sites.groupby("sequence_name", as_index=False).agg(
            families_with_sites=("family_id", "nunique"), sites_total=("n_sites", "sum"),
            erv_like_families=("erv_like_family", "sum"),
            erv_like_sites=("n_sites", lambda x: int(x[sites.loc[x.index, "erv_like_family"]].sum())))
        per_seq["pct_sites_from_erv_like_families"] = 100 * per_seq.erv_like_sites / per_seq.sites_total.clip(lower=1)
        write(per_seq.sort_values("pct_sites_from_erv_like_families", ascending=False), out,
              "erv10_top_peak_fasta_summary",
              "Per sequence of --top20-fasta: motif families with at least one site, total sites, and how many of "
              "them come from ERV-like families.", readme)

    # ---- figures
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        w = wide[wide.name != "ALL"]
        chrom_cols = [c for c in w.columns if c.startswith("chr")]
        order = sorted(chrom_cols, key=lambda c: (len(c), c))
        fig, ax = plt.subplots(figsize=(max(7, 0.35 * len(order) + 3), 3 + 0.3 * len(w)))
        bottom = np.zeros(len(order))
        for _, row in w.iterrows():
            v = row[order].values.astype(float)
            ax.bar(order, v, bottom=bottom, label=str(row["name"]))
            bottom += v
        ax.set_ylabel("repeat copies"); ax.set_xlabel(None)
        ax.set_title("ERV set copies per chromosome" + (f" (chr1q12: {int(wide.loc[wide.name == 'ALL', 'copies_chr1q12'].iloc[0])} copies)" if q12 else ""))
        ax.tick_params(axis="x", rotation=90)
        if len(w) <= 12:
            ax.legend(fontsize=7, frameon=False)
        fig.tight_layout(); fig.savefig(os.path.join(out, "erv_fig1_copies_by_chromosome.png"), dpi=150); plt.close(fig)
        readme.append(("erv_fig1_copies_by_chromosome.png", "Copies of each element name per chromosome (erv01)."))

        if PK.signal_value.notna().any():
            fig, ax = plt.subplots(figsize=(max(5, 1.1 * PK.sample_id.nunique() + 2), 4))
            samples = sorted(PK.sample_id.unique())
            data = [[PK[(PK.sample_id == s) & (PK.erv_overlap == v)].signal_value.dropna().values
                     for s in samples] for v in (False, True)]
            for k, (dat, lab, off) in enumerate(zip(data, ["outside ERV", "in ERV"], [-0.18, 0.18])):
                pos = np.arange(len(samples)) + off
                bp = ax.boxplot(dat, positions=pos, widths=0.3, patch_artist=True, showfliers=False,
                                medianprops=dict(color="black"))
                for b in bp["boxes"]:
                    b.set_facecolor(["#bfd4ea", "#e3a7a2"][k])
                ax.plot([], [], color=["#bfd4ea", "#e3a7a2"][k], lw=6, label=lab)
            ax.set_xticks(np.arange(len(samples))); ax.set_xticklabels(samples, rotation=45, ha="right", fontsize=7)
            ax.set_ylabel("signal_value (MACS fold enrichment)"); ax.legend(fontsize=8, frameon=False)
            ax.set_title("Peak signal in and outside the ERV set")
            fig.tight_layout(); fig.savefig(os.path.join(out, "erv_fig2_peak_signal.png"), dpi=150); plt.close(fig)
            readme.append(("erv_fig2_peak_signal.png", "Peak signal_value in and outside the ERV set, per sample "
                                                       "(outliers not drawn; medians are in erv03)."))
        if len(tot):
            t = tot.sort_values("pct_sites_in_erv", ascending=False).head(30)
            fig, ax = plt.subplots(figsize=(6, max(3, 0.22 * len(t) + 1.2)))
            ax.barh(t.family_id[::-1], t.pct_sites_in_erv[::-1],
                    color=np.where(t.erv_like[::-1], "#e34948", "#9fb6cd"))
            ax.axvline(opt.erv_like_pct, color="grey", ls="--", lw=1)
            ax.set_xlabel("% of the family's peak motif sites inside the ERV set")
            ax.set_title(f"ERV-like motif families (line: --erv-like-pct {opt.erv_like_pct:g}%)")
            ax.tick_params(axis="y", labelsize=7)
            fig.tight_layout(); fig.savefig(os.path.join(out, "erv_fig3_erv_like_families.png"), dpi=150); plt.close(fig)
            readme.append(("erv_fig3_erv_like_families.png", "Share of each motif family's peak sites in the ERV set "
                                                            "(up to 30 families, erv05)."))
    except Exception as e:                       # a missing matplotlib must not lose the tables
        log("WARNING: figures not drawn:", e)

    # ---- copies of what the pipeline already made
    copied = []
    t03 = os.path.join(tables, "table03a_repeat_enrichment.tsv")
    if os.path.exists(t03):
        T = pd.read_csv(t03, sep="\t")
        lab = T.label.astype(str)
        keep = T[(T.feature_set == "repeatmasker") & (lab.str.contains("ERV", case=False) | lab.str.startswith("LTR"))]
        if len(keep):
            write(keep, out, "table03a_repeat_enrichment_erv",
                  "The rows of tables/table03a_repeat_enrichment.tsv for the LTR classes: peaks observed versus the "
                  "shuffled-peak null, per sample. Class level (LTR/ERVK, LTR/ERV1, ...), not element names.", readme)
    for f in ("table03c_log2oe_repeatmasker.tsv", "table02a_master_motifs.tsv", "table02m_dfam_matches.tsv",
              "table02h_family_modules.tsv", "table02f_genome_sites_by_censat.tsv"):
        src = os.path.join(tables, f)
        if os.path.exists(src):
            shutil.copy2(src, os.path.join(out, f)); copied.append(f)
    for pat in ("fig03a_log2oe_repeatmasker*", "fig02d_family_modules*"):
        for src in glob.glob(os.path.join(figures, pat)):
            shutil.copy2(src, os.path.join(out, os.path.basename(src))); copied.append(os.path.basename(src))
    if copied:
        readme.append(("(copies)", "Copied unchanged from the run: " + ", ".join(sorted(copied))))

    # ---- inputs and README
    inputs += [("crossrun", run), ("censat", cen_path or "(none)"), ("erv_like_pct", str(opt.erv_like_pct)),
               ("top_n", str(opt.top_n)), ("top20_fasta", opt.top20_fasta or "(none)"),
               ("fimo_thresh", str(env.get("FIMO_THRESH", ""))), ("generated_utc", stamp),
               ("pipeline_commit", (env.get("CROSSRUN_COMMIT") or "(not recorded)"))]
    write(pd.DataFrame(inputs, columns=["key", "value"]), out, "erv00_inputs",
          "What this folder was made from: the annotation, the selection, the chr1q12 definition and the settings.", readme)
    with open(os.path.join(out, "README.txt"), "w") as fh:
        fh.write(f"ERV report, generated {stamp}\n{'=' * 60}\n\n")
        fh.write(f"ERV set: {'; '.join(f'{k}={v}' for k, v in chosen.items())}\n")
        fh.write(f"  {len(E):,} repeat copies, {int(E.bp.sum()) / 1e6:.2f} Mb, from {ann_path}\n")
        fh.write(f"chr1q12: {q12_note}\n\n")
        for name, note in readme:
            fh.write(f"{name}\n    {note}\n")
        fh.write("\nCoordinates are BED, 0-based half-open. 'Overlap' means the peak and the repeat copy share at\n"
                 "least one base; 'midpoint inside' is the pipeline's own overlap rule for peaks in a class.\n")
    shutil.rmtree(tmpdir, ignore_errors=True)
    log(f"done: {out}")


if __name__ == "__main__":
    main()
