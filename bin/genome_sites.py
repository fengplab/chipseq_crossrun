#!/usr/bin/env python3
"""Genome-wide motif sites per family, by CenSat class and by chromosome, in and outside peaks.

Reads the cached genome-wide FIMO scans of bin/genome_fimo.sh (one file per family representative), so no new scan.

Usage: genome_sites.py --families work/bins/fimo/families.tsv --sizes work/annot/genome.sizes
          --alias work/annot/chrom_alias.tsv --censat work/annot/censat.class.bed --peaks work/peaks/*.bed5
          [--exclude chrM ...] --out work/scan/genome_sites
Writes (to temporary names, renamed when everything succeeded):
  PREFIX.by_censat_secondary.tsv  the same columns by CenSat secondary class (--censat-secondary-sets), plus
                         no_secondary for records without one. A site is counted under every secondary class of
                         its record, so the labels are not mutually exclusive and do not sum to the family total.
  PREFIX.by_censat.tsv   family_id, label (CenSat class or outside_censat), class_bp, n_sites, n_sites_in_peaks,
                         n_sites_outside_peaks, total_sites, pct_of_family_sites, pct_in_peaks, sites_per_mb,
                         log2_density_ratio
  PREFIX.by_chrom.tsv    family_id, chrom, chrom_length, n_sites, n_sites_in_peaks, n_sites_outside_peaks,
                         total_sites, pct_of_family_sites, pct_in_peaks, sites_per_mb, log2_density_ratio
  PREFIX.run_info.tsv    inputs, per-family sites read / kept / on excluded or unknown contigs
Rules:
  - A site is placed by its midpoint. FIMO reports 1-based closed [start, stop]; the 0-based midpoint is
    (start - 1 + stop) // 2, the same rule as the bin table (bin_table.py sites), so per-family totals match
    work/bins/w<size>/sites.tsv.gz.
  - Sites of one family at the same start/stop on both strands (palindromes) count once, as everywhere else.
  - CenSat class: the class of the censat.class.bed record (BED, 0-based half-open) holding the midpoint;
    outside_censat otherwise. In peaks: the midpoint lies in any sample's peak (work/peaks/<sample>.bed5, BED).
  - Contigs: FASTA names are mapped to canonical names with the alias table; contigs not in genome.sizes, and
    --exclude contigs (contigs.host_exclude, e.g. chrM), are dropped and counted in run_info.
  - log2_density_ratio = log2((sites in the class / family sites) / (class bp / genome bp)); 0 = as many sites as
    the class's share of the genome; NA when the class has no sites.
"""
import argparse
import bisect
import gzip
import math
import os
import sys
from collections import defaultdict

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--families", required=True)
ap.add_argument("--sizes", required=True)
ap.add_argument("--alias")
ap.add_argument("--censat", required=True)
ap.add_argument("--censat-secondary-sets", default=None,
                help="work/annot/censat.secondary_sets.tsv: also write PREFIX.by_censat_secondary.tsv")
ap.add_argument("--peaks", nargs="*", default=[])
ap.add_argument("--exclude", nargs="*", default=[])
ap.add_argument("--out", required=True)
a = ap.parse_args()


def die(msg):
    sys.exit(f"[genome_sites] ERROR: {msg}")


def log(msg):
    print(f"[genome_sites] {msg}", file=sys.stderr)


sizes = {}
for line in open(a.sizes):
    f = line.split()
    if len(f) >= 2:
        sizes[f[0]] = int(f[1])
excl = set(a.exclude)
sizes = {c: L for c, L in sizes.items() if c not in excl}
if not sizes:
    die(f"no chromosomes left in {a.sizes} after excluding {sorted(excl)}")
genome_bp = sum(sizes.values())

alias = {}                                                  # chrom_alias.tsv: no header, name <TAB> canonical name
if a.alias:
    with open(a.alias) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 2:
                alias[f[0]] = f[1]

def intervals(path, with_label):
    """BED (0-based half-open) -> {chrom: (starts, ends, labels)}, sorted, on kept chromosomes only."""
    d = defaultdict(list)
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 3 or f[0].startswith(("#", "track", "browser")):
                continue
            c = alias.get(f[0], f[0])
            if c in sizes:
                d[c].append((int(f[1]), int(f[2]), f[3] if with_label and len(f) > 3 else ""))
    return d


cen_raw = intervals(a.censat, True)
cen, class_bp, n_overlap = {}, defaultdict(int), 0
for c, v in cen_raw.items():
    v.sort()
    for i in range(1, len(v)):
        if v[i][0] < v[i - 1][1]:
            n_overlap += 1
    cen[c] = ([x[0] for x in v], [x[1] for x in v], [x[2] for x in v])
    for s, e, lab in v:
        class_bp[lab] += e - s
if n_overlap:
    die(f"{a.censat}: {n_overlap} records overlap the previous one; the midpoint rule needs non-overlapping classes")
censat_bp = sum(class_bp.values())
class_bp["outside_censat"] = genome_bp - censat_bp

# CenSat secondary classes: the member list of the record holding each site. A site midpoint is in exactly one
# record, so it is counted once per secondary class of that record -- the labels are not mutually exclusive and
# n_sites does not sum to the family total. Records with no secondary class are 'no_secondary'.
sec, sec_bp = {}, defaultdict(int)
if a.censat_secondary_sets:
    mem = {}
    with open(a.censat_secondary_sets) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        need = ["chrom", "start", "end", "primary_class", "set_id", "n_secondary", "members"]
        if hdr[:len(need)] != need:
            die(f"{a.censat_secondary_sets}: expected columns {need}, got {hdr}")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            mem[(f[0], int(f[1]), int(f[2]))] = [] if f[6] == "NA" else f[6].split(",")
    miss = 0
    for c, v in cen_raw.items():
        lst = []
        for st, en, _lab in sorted(v):
            m = mem.get((c, st, en))
            if m is None:
                miss += 1
                m = []
            lst.append(m)
            for t in (m or ["no_secondary"]):
                sec_bp[t] += en - st
        sec[c] = lst
    if miss:
        die(f"{a.censat_secondary_sets}: {miss} records of {a.censat} are not in it; both are written by step 01 "
            f"from the same annotation, so one of them is stale -- delete work/annot/censat.stamp and rerun step 01")
    sec_bp["outside_censat"] = genome_bp - censat_bp

# peaks of every sample, merged into one sorted, non-overlapping set per chromosome
pk = defaultdict(list)
for p in a.peaks:
    for c, v in intervals(p, False).items():
        pk[c].extend((s, e) for s, e, _ in v)
peaks = {}
for c, v in pk.items():
    v.sort()
    m = []
    for s, e in v:
        if m and s <= m[-1][1]:
            m[-1][1] = max(m[-1][1], e)
        else:
            m.append([s, e])
    peaks[c] = ([x[0] for x in m], [x[1] for x in m])
peak_bp = sum(e - s for v in peaks.values() for s, e in zip(*v))


def find(tab, c, x):
    """Index of the interval of tab[c] holding 0-based position x, or -1."""
    t = tab.get(c)
    if not t:
        return -1
    i = bisect.bisect_right(t[0], x) - 1
    return i if i >= 0 and x < t[1][i] else -1


fams = []
with open(a.families) as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    for line in fh:
        f = dict(zip(hdr, line.rstrip("\n").split("\t")))
        fams.append((f["family"], os.path.join(os.path.dirname(a.families), f"{f['family']}.{f['key']}.tsv.gz")))
if not fams:
    die(f"no families in {a.families}")

by_cen = defaultdict(lambda: [0, 0])                     # (family, label) -> [sites, in peaks]
by_chr = defaultdict(lambda: [0, 0])                     # (family, chrom) -> [sites, in peaks]
by_sec = defaultdict(lambda: [0, 0])                     # (family, secondary class) -> [sites, in peaks]
info = []
for fam, path in fams:
    if not os.path.exists(path):
        die(f"genome-wide FIMO output missing for {fam}: {path} (run bin/genome_fimo.sh)")
    seen = defaultdict(set)
    n_read = n_dup = n_excl = n_unknown = n_kept = 0
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith(("motif_id", "#")) or not line.strip():
                continue
            f = line.split("\t", 6)
            if f[0] != fam:
                die(f"{path}: motif {f[0]} in the file of family {fam}")
            n_read += 1
            c = alias.get(f[2], f[2])
            if c not in sizes:
                if c in excl:
                    n_excl += 1
                else:
                    n_unknown += 1
                continue
            st, sp = int(f[3]), int(f[4])
            if (st, sp) in seen[c]:                      # same site on the other strand (palindrome)
                n_dup += 1
                continue
            seen[c].add((st, sp))
            mid = (st - 1 + sp) // 2                     # FIMO 1-based closed -> 0-based midpoint
            i = find(cen, c, mid)
            lab = cen[c][2][i] if i >= 0 else "outside_censat"
            inp = 1 if find(peaks, c, mid) >= 0 else 0
            by_cen[(fam, lab)][0] += 1
            by_cen[(fam, lab)][1] += inp
            if sec:
                for t in (["outside_censat"] if i < 0 else (sec[c][i] or ["no_secondary"])):
                    by_sec[(fam, t)][0] += 1
                    by_sec[(fam, t)][1] += inp
            by_chr[(fam, c)][0] += 1
            by_chr[(fam, c)][1] += inp
            n_kept += 1
    info.append((fam, os.path.basename(path), n_read, n_dup, n_excl, n_unknown, n_kept))
    log(f"{fam}: {n_read:,} FIMO rows, {n_dup:,} palindrome duplicates, {n_excl:,} on excluded contigs, "
        f"{n_unknown:,} on unknown contigs, {n_kept:,} sites kept")
    if n_read and n_unknown > 0.5 * n_read:
        die(f"{fam}: {n_unknown:,} of {n_read:,} sites are on contigs that are neither in {a.sizes} nor excluded: "
            f"the FASTA names do not match the alias table {a.alias}")
    if n_unknown:
        log(f"WARNING: {fam}: {n_unknown:,} sites on contigs outside {a.sizes} (e.g. unplaced contigs) are dropped")
if not any(x[6] for x in info):
    die("no genome-wide site in any family: check motifs.fimo_thresh and the FIMO outputs")

total = defaultdict(int)
for (fam, _), v in by_cen.items():
    total[fam] += v[0]


def fmt(x):
    if x is None or (isinstance(x, float) and not math.isfinite(x)):
        return "NA"
    return f"{x:.6g}" if isinstance(x, float) else str(x)


def rows(tab, keys, size_of):
    out = []
    for fam, _ in fams:
        for k in keys:
            n, ip = tab.get((fam, k), (0, 0))
            bp, tot = size_of(k), total[fam]
            share = n / tot if tot else float("nan")
            out.append((fam, k, bp, n, ip, n - ip, tot, 100 * share if tot else float("nan"),
                        100 * ip / n if n else float("nan"), 1e6 * n / bp if bp else float("nan"),
                        math.log2(share / (bp / genome_bp)) if n and bp else float("nan")))
    return out


labels = sorted(class_bp, key=lambda k: (k == "outside_censat", k))
sec_labels = sorted(sec_bp, key=lambda k: (k in ("no_secondary", "outside_censat"), k))
chroms = list(sizes)
head = ["n_sites", "n_sites_in_peaks", "n_sites_outside_peaks", "total_sites", "pct_of_family_sites", "pct_in_peaks",
        "sites_per_mb", "log2_density_ratio"]
for name, key_col, size_col, keys, size_of, tab in (
        ("by_censat", "label", "class_bp", labels, lambda k: class_bp[k], by_cen),
        ("by_chrom", "chrom", "chrom_length", chroms, lambda k: sizes[k], by_chr)) + (
        (("by_censat_secondary", "label", "class_bp", sec_labels, lambda k: sec_bp[k], by_sec),) if sec else ()):
    with open(f"{a.out}.{name}.tsv.tmp", "w") as fh:
        fh.write("\t".join(["family_id", key_col, size_col] + head) + "\n")
        for r in rows(tab, keys, size_of):
            fh.write("\t".join(fmt(x) for x in r) + "\n")
with open(f"{a.out}.run_info.tsv.tmp", "w") as fh:
    fh.write("family_id\tfimo_file\tfimo_rows\tpalindrome_duplicates\ton_excluded_contigs\ton_unknown_contigs\t"
             "sites_kept\n")
    for r in info:
        fh.write("\t".join(map(str, r)) + "\n")
    fh.write(f"#genome_bp\t{genome_bp}\n#peak_bp_union\t{peak_bp}\n#peak_files\t{len(a.peaks)}\n"
             f"#excluded_contigs\t{','.join(sorted(excl))}\n")
for name in ("by_censat", "by_chrom", "run_info") + (("by_censat_secondary",) if sec else ()):
    os.replace(f"{a.out}.{name}.tsv.tmp", f"{a.out}.{name}.tsv")
log(f"{len(fams)} families, {sum(total.values()):,} genome-wide sites; {len(a.peaks)} peak files "
    f"({peak_bp / 1e6:.1f} Mb merged); wrote {a.out}.by_censat.tsv, .by_chrom.tsv, .run_info.tsv")
