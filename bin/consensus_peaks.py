#!/usr/bin/env python3

"""
Consensus peaks: how well each sample's peak is supported, at the locus rather than over a merged range.

Step 08's regions merge every sample's peak intervals, so a region says "this range holds peaks from N samples".
Over a wide satellite region that can be N different peaks at N different places. For choosing sequences to test,
the question is whether the SAME POSITION is a peak in other samples, so support here is anchored on the summit.

  support (primary)    another sample has a summit within --radius bp of this peak's summit
  support (covering)   another sample has a peak whose interval covers this peak's summit (the looser question,
                       "is the locus bound", reported beside the primary one)

Consensus peaks are clusters of summits built with the anchor rule of bin/bin_table.py distinct_clusters: a summit
joins the open cluster when it is within --radius of the cluster's FIRST summit and its sample is not already in the
cluster; otherwise it opens a new cluster. Summits are compared only with the anchor, never chained, so peaks tiling
a satellite array cannot merge into one long consensus peak -- which is the same failure, one level down, as the
merged regions this replaces. One sample contributes at most one peak to a consensus peak, so support counts are
sample counts.

Coordinates are BED throughout (0-based, half-open); the summit in work/peaks/<sample>.bed5 column 5 is an absolute
0-based position (narrowPeak start + its column-10 offset). For a peak format without that offset the summit is the
interval midpoint, which is not a real summit: pass --summit-is-midpoint to record that in the output and the log.

Outputs (--out-prefix):
  <prefix>.peak_support.tsv.gz  one row per peak of every eligible sample: its consensus peak, how many other
                                samples support it, which, and how far the nearest supporting summit is
  <prefix>.peaks.tsv            one row per consensus peak: members, breadth over --condition-vars, signal summary
  <prefix>.sensitivity.tsv      the support distribution at each radius in --sensitivity, to show whether support
                                holds up as the radius tightens
  <prefix>.summits.bed          BED of each consensus peak's representative summit, for the annotation in step 08
"""

import argparse
import csv
import gzip
import os
import sys

import numpy as np


def die(msg):
    sys.exit(f"[consensus_peaks] ERROR: {msg}")


def log(msg):
    print(f"[consensus_peaks] {msg}", file=sys.stderr)


def read_peaks(pdir, sample):
    """bed5 joined with info.tsv on (chrom, start, end).

    Both files are written by step 01 from the same peak file with the same filters, but each is sorted by
    chromosome and start only, so rows at the same (chrom, start) can be ordered differently between them: the
    join is on the interval, and a repeated interval would make it ambiguous, so it is an error.
    """
    b = os.path.join(pdir, f"{sample}.bed5")
    i = os.path.join(pdir, f"{sample}.info.tsv")
    if not os.path.exists(b):
        return None
    rows = []
    with open(b) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 5:
                die(f"{b}: expected 5 columns, got {len(f)}")
            rows.append((f[0], int(f[1]), int(f[2]), f[3], int(f[4])))
    info = {}
    if os.path.exists(i):
        with open(i) as fh:
            rd = csv.DictReader(fh, delimiter="\t")
            for r in rd:
                k = (r["chrom"], int(r["start"]), int(r["end"]))
                if k in info:
                    die(f"{i}: {k[0]}:{k[1]}-{k[2]} appears twice; the interval must identify a peak")
                info[k] = r
    out = []
    for chrom, start, end, name, summit in rows:
        if not start <= summit < end:
            die(f"{b}: summit {summit} of {name} is outside {chrom}:{start}-{end}")
        r = info.get((chrom, start, end), {})
        out.append((chrom, start, end, name, summit,
                    r.get("signal_value", "NA"), r.get("neglog10_q", "NA")))
    return out


def cluster(summits, samples, radius):
    """Anchor-rule clusters over summits sorted ascending within one chromosome.

    Returns an array of cluster ids. A summit joins the open cluster when summit - anchor <= radius and its sample
    is not in it yet; otherwise it becomes the anchor of a new cluster. Never chained: every comparison is with the
    anchor, so a run of summits each close to the previous one does not become one cluster.
    """
    cid = np.empty(len(summits), dtype=np.int64)
    cur = -1
    anchor = None
    seen = set()
    for k, (p, s) in enumerate(zip(summits.tolist(), samples.tolist())):
        if anchor is None or p - anchor > radius or s in seen:
            cur += 1
            anchor = p
            seen = {s}
        else:
            seen.add(s)
        cid[k] = cur
    return cid


def support_counts(cid, samples, summits):
    """Per peak: the cluster's size, the other samples in it, and the distance to the nearest of their summits."""
    n = len(cid)
    size = np.zeros(n, dtype=np.int32)
    nearest = np.full(n, -1, dtype=np.int64)
    members = [None] * n
    start = 0
    while start < n:
        stop = start
        while stop + 1 < n and cid[stop + 1] == cid[start]:
            stop += 1
        idx = list(range(start, stop + 1))
        size[idx] = len(idx)
        if len(idx) > 1:
            pos = summits[idx]
            for j, k in enumerate(idx):
                d = np.abs(pos - pos[j])
                d[j] = np.iinfo(np.int64).max
                nearest[k] = int(d.min())
                members[k] = ",".join(sorted(samples[m] for m in idx if m != k))
        start = stop + 1
    return size, nearest, members


def covering_support(by_sample_iv, chrom, summits, samples):
    """How many OTHER samples have a peak covering each summit (the looser support definition)."""
    out = np.zeros(len(summits), dtype=np.int32)
    for s, iv in by_sample_iv.items():
        st, en = iv.get(chrom, (None, None))
        if st is None:
            continue
        j = np.searchsorted(st, summits, side="right") - 1          # the last peak starting at or before the summit
        hit = (j >= 0) & (en[np.clip(j, 0, len(en) - 1)] > summits)  # half-open: end is exclusive
        out += hit & (samples != s)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--peaks-dir", required=True, help="work/peaks")
    ap.add_argument("--samples", required=True, help="the sample ids to use, one per line (step 08 applies the QC filter)")
    ap.add_argument("--metadata", required=True, help="work/samples.tsv, for the condition variables")
    ap.add_argument("--sizes", required=True, help="chrom sizes; a peak on another contig is an error")
    ap.add_argument("--condition-vars", default="", help="comma-separated manifest columns defining a condition")
    ap.add_argument("--radius", type=int, default=150,
                    help="summit-to-summit distance counted as the same locus, bp (default 150: a summit is "
                         "localised to about half a fragment, and these libraries run 127-185 bp median insert)")
    ap.add_argument("--sensitivity", default="50,100,150,250,500", help="radii for the sensitivity table")
    ap.add_argument("--summit-is-midpoint", action="store_true",
                    help="the peak format carries no summit offset, so the summit is the interval midpoint")
    ap.add_argument("--out-prefix", required=True)
    a = ap.parse_args(argv)

    sizes = {}
    with open(a.sizes) as fh:
        for line in fh:
            c, n = line.split("\t")[:2]
            sizes[c] = int(n)
    want = [l.strip() for l in open(a.samples) if l.strip()]
    if not want:
        die(f"{a.samples} is empty: no samples to build consensus peaks from")
    cv = [c for c in a.condition_vars.split(",") if c]
    meta = {}
    with open(a.metadata) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            meta[r["sample_id"]] = r
    missing = [s for s in want if s not in meta]
    if missing:
        die(f"{a.metadata} has no row for {', '.join(missing[:5])}")
    cond = {s: "|".join(meta[s].get(c, "") for c in cv) if cv else s for s in want}

    rows, no_peaks = [], []
    for s in want:
        p = read_peaks(a.peaks_dir, s)
        if not p:
            no_peaks.append(s)
            continue
        for chrom, start, end, name, summit, sig, q in p:
            if chrom not in sizes:
                die(f"{s}: peak on {chrom}, which is not in {a.sizes}")
            rows.append((chrom, summit, s, name, start, end, sig, q))
    if not rows:
        die("no peaks in any eligible sample")
    if no_peaks:
        log(f"{len(no_peaks)} eligible sample(s) have no peak file and count only in the denominator: "
            + ", ".join(no_peaks))
    n_elig = len(want)
    log(f"{len(rows):,} peaks from {n_elig - len(no_peaks)} of {n_elig} eligible samples; radius {a.radius} bp"
        + (" (summits are interval midpoints)" if a.summit_is_midpoint else ""))

    rows.sort(key=lambda r: (r[0], r[1]))
    chrom = np.array([r[0] for r in rows])
    summit = np.array([r[1] for r in rows], dtype=np.int64)
    sample = np.array([r[2] for r in rows])

    # peak intervals per sample and chromosome, sorted by start, for the covering-peak definition
    by_sample_iv = {}
    for r in rows:
        by_sample_iv.setdefault(r[2], {}).setdefault(r[0], []).append((r[4], r[5]))
    for s, d in by_sample_iv.items():
        for c, v in list(d.items()):
            v.sort()
            d[c] = (np.array([x[0] for x in v], dtype=np.int64), np.array([x[1] for x in v], dtype=np.int64))

    size = np.zeros(len(rows), dtype=np.int32)
    nearest = np.full(len(rows), -1, dtype=np.int64)
    members = [None] * len(rows)
    cov = np.zeros(len(rows), dtype=np.int32)
    cid_all = np.zeros(len(rows), dtype=np.int64)
    next_id = 0
    i = 0
    while i < len(rows):
        j = i
        while j + 1 < len(rows) and chrom[j + 1] == chrom[i]:
            j += 1
        sl = slice(i, j + 1)
        cid = cluster(summit[sl], sample[sl], a.radius)
        sz, nr, mb = support_counts(cid, sample[sl], summit[sl])
        size[sl], nearest[sl], cov[sl] = sz, nr, covering_support(by_sample_iv, chrom[i], summit[sl], sample[sl])
        members[i:j + 1] = mb
        cid_all[sl] = cid + next_id
        next_id += cid.max() + 1
        i = j + 1
    log(f"{next_id:,} consensus peaks; {int((size > 1).sum()):,} of {len(rows):,} peaks "
        f"({100 * (size > 1).mean():.1f}%) have at least one supporting sample")

    # ---- per peak ----------------------------------------------------------------------------------
    order = {}
    for k, r in enumerate(rows):                      # rank within the sample by signal (1 = strongest)
        order.setdefault(r[2], []).append((float(r[6]) if r[6] not in ("NA", "") else -1.0, k))
    rank = np.zeros(len(rows), dtype=np.int32)
    for s, v in order.items():
        for pos, (_, k) in enumerate(sorted(v, key=lambda x: -x[0]), start=1):
            rank[k] = pos
    ncond = np.zeros(len(rows), dtype=np.int32)
    for k in range(len(rows)):
        mem = members[k].split(",") if members[k] else []
        ncond[k] = len({cond[m] for m in mem} | {cond[rows[k][2]]})
    with gzip.open(a.out_prefix + ".peak_support.tsv.gz", "wt") as fh:
        fh.write("sample_id\tpeak_id\tchrom\tstart\tend\tsummit\tsignal_value\tneglog10_q\trank_in_sample\t"
                 "consensus_peak_id\tn_samples\tn_support\tsupport_fraction\tn_conditions\tsupporting_samples\t"
                 "nearest_support_bp\tn_support_covering\tsupport_fraction_covering\tsummit_is_midpoint\n")
        for k, r in enumerate(rows):
            fh.write("\t".join(map(str, (
                r[2], r[3], r[0], r[4], r[5], r[1], r[6], r[7], rank[k], f"CP{cid_all[k] + 1:07d}",
                size[k], size[k] - 1, round((size[k] - 1) / max(n_elig - 1, 1), 4), ncond[k],
                members[k] or "NA", nearest[k] if nearest[k] >= 0 else "NA",
                cov[k], round(cov[k] / max(n_elig - 1, 1), 4),
                "yes" if a.summit_is_midpoint else "no"))) + "\n")

    # ---- per consensus peak -------------------------------------------------------------------------
    with open(a.out_prefix + ".peaks.tsv", "w") as fh, open(a.out_prefix + ".summits.bed", "w") as bed:
        fh.write("consensus_peak_id\tchrom\tanchor_summit\trep_summit\trep_sample\tfirst_summit\tlast_summit\t"
                 "n_samples\tn_conditions\tsamples\tmedian_signal\tmin_signal\tmax_signal\n")
        i = 0
        while i < len(rows):
            j = i
            while j + 1 < len(rows) and cid_all[j + 1] == cid_all[i]:
                j += 1
            idx = list(range(i, j + 1))
            sig = [float(rows[k][6]) for k in idx if rows[k][6] not in ("NA", "")]
            rep = max(idx, key=lambda k: float(rows[k][6]) if rows[k][6] not in ("NA", "") else -1.0)
            ss = sorted(rows[k][2] for k in idx)
            fh.write("\t".join(map(str, (
                f"CP{cid_all[i] + 1:07d}", rows[i][0], rows[i][1], rows[rep][1], rows[rep][2],
                min(rows[k][1] for k in idx), max(rows[k][1] for k in idx), len(idx),
                len({cond[s] for s in ss}), ",".join(ss),
                round(float(np.median(sig)), 4) if sig else "NA",
                round(min(sig), 4) if sig else "NA", round(max(sig), 4) if sig else "NA"))) + "\n")
            bed.write(f"{rows[i][0]}\t{rows[rep][1]}\t{rows[rep][1] + 1}\tCP{cid_all[i] + 1:07d}\t{len(idx)}\n")
            i = j + 1

    # ---- the radius sensitivity ----------------------------------------------------------------------
    with open(a.out_prefix + ".sensitivity.tsv", "w") as fh:
        fh.write("radius_bp\tn_consensus_peaks\tpct_peaks_with_support\tpct_peaks_2_or_more\tmedian_support\n")
        for R in sorted({int(x) for x in a.sensitivity.split(",") if x.strip()} | {a.radius}):
            sz = np.zeros(len(rows), dtype=np.int32)
            npk = 0
            i = 0
            while i < len(rows):
                j = i
                while j + 1 < len(rows) and chrom[j + 1] == chrom[i]:
                    j += 1
                sl = slice(i, j + 1)
                c = cluster(summit[sl], sample[sl], R)
                s_, _, _ = support_counts(c, sample[sl], summit[sl])
                sz[sl] = s_
                npk += int(c.max()) + 1
                i = j + 1
            fh.write("\t".join(map(str, (R, npk, round(100 * float((sz > 1).mean()), 2),
                                         round(100 * float((sz > 2).mean()), 2),
                                         int(np.median(sz - 1))))) + "\n")
    log(f"wrote {a.out_prefix}.peak_support.tsv.gz, .peaks.tsv, .sensitivity.tsv and .summits.bed")


if __name__ == "__main__":
    sys.exit(main())
