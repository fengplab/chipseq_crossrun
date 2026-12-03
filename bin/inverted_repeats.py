#!/usr/bin/env python3
"""Inverted repeats (possible hairpins / cruciforms) in one sample's windows, found with EMBOSS einverted.

Usage: inverted_repeats.py --sample S --set NAME FASTA BED [--set ...] --out PREFIX --tmp DIR
          [--einverted einverted] [--match 3] [--mismatch -4] [--gap 12] [--threshold 50] [--maxrepeat 200]
          [--min-trimers 4] [--strip-suffix _shuf] [--censat work/annot/censat.class.bed]
  --set NAME FASTA BED   a window set: its sequences and a BED (chrom start end name) giving each window's genomic
                         position by name. A set of shuffled copies takes the BED of the windows it was shuffled
                         from; --strip-suffix removes the tag the shuffler appended to the names.
Writes (to temporary names first, renamed when everything succeeded):
  PREFIX.ir_windows.tsv   set, window, chrom, start, end, censat_class, n_ir, n_ir_lowcx, best_score
  PREFIX.ir_list.tsv.gz   one row per inverted repeat: set, window, chrom, start, end (genomic BED span from the
                          left arm's first base to the right arm's last), score, left_arm, right_arm, loop, matches,
                          aligned, gaps, trimer_types, low_complexity
  PREFIX.ir_summary.tsv   per set: windows, windows with >= 1 inverted repeat (low-complexity stems excluded),
                          windows with only low-complexity ones, repeats per kb, median arm and loop length
Coordinates: einverted reports 1-based closed positions within each window; a window starts at BED position
`start` (0-based), so window position x (1-based) is genomic 0-based position start + x - 1. Spans are written as
BED (0-based half-open): [start + left_first - 1, start + right_last).
A stem is low-complexity when its left arm has fewer than --min-trimers distinct trinucleotides ((AT)n, (CA)n...):
such stems are self-complementary by composition and are counted separately.
The CenSat class of a window is the class at its midpoint (none outside CenSat), like the pipeline's midpoint rule.
"""
import argparse
import bisect
import gzip
import os
import re
import statistics
import subprocess
import sys

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--sample", required=True)
ap.add_argument("--set", nargs=3, action="append", metavar=("NAME", "FASTA", "BED"), required=True)
ap.add_argument("--out", required=True)
ap.add_argument("--tmp", required=True)
ap.add_argument("--einverted", default="einverted")
ap.add_argument("--match", type=int, default=3)
ap.add_argument("--mismatch", type=int, default=-4)
ap.add_argument("--gap", type=int, default=12)
ap.add_argument("--threshold", type=int, default=50)
ap.add_argument("--maxrepeat", type=int, default=200)
ap.add_argument("--min-trimers", type=int, default=4)
ap.add_argument("--strip-suffix", default="")
ap.add_argument("--censat")
a = ap.parse_args()


def die(msg):
    sys.exit(f"[inverted_repeats] ERROR: {msg}")


def log(msg):
    print(f"[inverted_repeats] {a.sample}: {msg}", file=sys.stderr)


def read_fasta(path):
    name, buf = None, []
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(buf)
                name, buf = line[1:].split()[0], []
            elif line:
                buf.append(line.upper())
    if name is not None:
        yield name, "".join(buf)


censat = {}
if a.censat:
    with open(a.censat) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 4:
                censat.setdefault(f[0], []).append((int(f[1]), int(f[2]), f[3]))
    for c in censat:
        censat[c].sort()
starts = {c: [x[0] for x in v] for c, v in censat.items()}


def censat_class(chrom, s, e):
    mid = (s + e) // 2                         # 0-based midpoint of the half-open window
    v = censat.get(chrom)
    if not v:
        return "none"
    i = bisect.bisect_right(starts[chrom], mid) - 1
    return v[i][2] if i >= 0 and v[i][0] <= mid < v[i][1] else "none"


HEAD = re.compile(r"^(\S+): Score (\d+): (\d+)/(\d+) \(\s*(\d+)%\) matches, (\d+) gaps")
ARM = re.compile(r"^\s*(\d+)\s+([A-Za-z\-]+)\s+(\d+)\s*$")


def parse_einverted(path):
    """Yield (seq_id, score, matches, aligned, gaps, left_first, left_last, right_first, right_last, left_arm_seq)."""
    lines = open(path).read().splitlines()
    i = 0
    while i < len(lines):
        m = HEAD.match(lines[i])
        if not m:
            i += 1
            continue
        if i + 3 >= len(lines):
            die(f"{path}: truncated block at line {i + 1}")
        top, bot = ARM.match(lines[i + 1]), ARM.match(lines[i + 3])
        if not top or not bot:
            die(f"{path}: cannot read the arms after line {i + 1}: {lines[i + 1]!r} / {lines[i + 3]!r}")
        lf, ll = int(top.group(1)), int(top.group(3))          # left arm, 1-based, increasing
        rl, rf = int(bot.group(1)), int(bot.group(3))          # right arm printed from its last base down to its first
        if not (lf <= ll < rf <= rl):
            die(f"{path}: unexpected arm order at line {i + 1}: {lf}-{ll} / {rf}-{rl}")
        yield (m.group(1), int(m.group(2)), int(m.group(3)), int(m.group(4)), int(m.group(6)), lf, ll, rf, rl,
               top.group(2).replace("-", "").upper())
        i += 4


def trimer_types(s):
    return len({s[k:k + 3] for k in range(len(s) - 2)})


os.makedirs(a.tmp, exist_ok=True)
win_rows, ir_rows, summ = [], [], []
for name, fa, bed in a.set:
    pos = {}
    with open(bed) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 4:
                pos[f[3]] = (f[0], int(f[1]), int(f[2]))
    tmp_fa, ids = os.path.join(a.tmp, f"einverted_input.{name}.fa"), {}
    if os.path.abspath(tmp_fa) == os.path.abspath(fa):
        die(f"input {fa} would be overwritten by the temporary copy: use another --tmp")
    n_win = total_bp = 0
    with open(tmp_fa, "w") as out:
        for k, (wid, seq) in enumerate(read_fasta(fa), 1):
            orig = wid[:-len(a.strip_suffix)] if a.strip_suffix and wid.endswith(a.strip_suffix) else wid
            if orig not in pos:
                die(f"{fa}: window {wid} has no position in {bed}")
            sid = f"w{k:07d}"
            ids[sid] = (orig, len(seq))
            out.write(f">{sid}\n{seq}\n")
            n_win += 1
            total_bp += len(seq)
    if n_win == 0:
        die(f"{fa}: no sequences")
    inv = os.path.join(a.tmp, f"einverted_output.{name}.txt")
    cmd = a.einverted.split() + ["-sequence", tmp_fa, "-gap", str(a.gap), "-threshold", str(a.threshold),
                                 "-match", str(a.match), "-mismatch", str(a.mismatch), "-maxrepeat", str(a.maxrepeat),
                                 "-outfile", inv, "-outseq", os.path.join(a.tmp, f"einverted_output.{name}.fasta"), "-auto"]
    r = subprocess.run(cmd, capture_output=True, text=True, errors="replace")
    if r.returncode != 0:
        die(f"einverted failed on {name} ({r.returncode}): {r.stderr.strip()[-500:]}")
    per = {sid: [0, 0, None] for sid in ids}
    arms, loops = [], []
    n_ir = n_low = 0
    for sid, score, mt, al, gp, lf, ll, rf, rl, arm in parse_einverted(inv):
        if sid not in ids:
            die(f"einverted reported unknown sequence {sid}")
        orig, ln = ids[sid]
        if rl > ln:
            die(f"einverted position {rl} beyond window {orig} of length {ln}")
        c, s0, _e0 = pos[orig]
        tt = trimer_types(arm)
        low = tt < a.min_trimers
        per[sid][1 if low else 0] += 1
        per[sid][2] = score if per[sid][2] is None else max(per[sid][2], score)
        if low:
            n_low += 1
        else:
            n_ir += 1
            arms.append(((ll - lf + 1) + (rl - rf + 1)) / 2)
            loops.append(rf - ll - 1)
        ir_rows.append((name, orig, c, s0 + lf - 1, s0 + rl, score, ll - lf + 1, rl - rf + 1, rf - ll - 1, mt, al, gp, tt,
                        "TRUE" if low else "FALSE"))
    w_ir = sum(1 for v in per.values() if v[0] > 0)
    w_low_only = sum(1 for v in per.values() if v[0] == 0 and v[1] > 0)
    for sid, (orig, _ln) in ids.items():
        c, s0, e0 = pos[orig]
        v = per[sid]
        win_rows.append((name, orig, c, s0, e0, censat_class(c, s0, e0), v[0], v[1], "NA" if v[2] is None else v[2]))
    summ.append((a.sample, name, n_win, total_bp, w_ir, w_low_only, n_ir, n_low,
                 1000 * n_ir / total_bp if total_bp else float("nan"),
                 statistics.median(arms) if arms else float("nan"), statistics.median(loops) if loops else float("nan")))
    log(f"{name}: {n_win} windows, {w_ir} with an inverted repeat ({n_ir} repeats), {n_low} low-complexity stems")


def fmt(v):
    return f"{v:.6g}" if isinstance(v, float) else str(v)


with open(a.out + ".ir_windows.tsv.tmp", "w") as fh:
    fh.write("set\twindow\tchrom\tstart\tend\tcensat_class\tn_ir\tn_ir_lowcx\tbest_score\n")
    for r in win_rows:
        fh.write("\t".join(map(str, r)) + "\n")
with gzip.open(a.out + ".ir_list.tsv.gz.tmp", "wt") as fh:
    fh.write("set\twindow\tchrom\tstart\tend\tscore\tleft_arm\tright_arm\tloop\tmatches\taligned\tgaps\ttrimer_types\t"
             "low_complexity\n")
    for r in ir_rows:
        fh.write("\t".join(map(str, r)) + "\n")
with open(a.out + ".ir_summary.tsv.tmp", "w") as fh:
    fh.write("sample_id\tset\tn_windows\ttotal_bp\tn_windows_with_ir\tn_windows_lowcx_only\tn_ir\tn_ir_lowcx\tir_per_kb\t"
             "median_arm\tmedian_loop\n")
    for r in summ:
        fh.write("\t".join(fmt(x) for x in r) + "\n")
for suf in (".ir_windows.tsv", ".ir_list.tsv.gz", ".ir_summary.tsv"):
    os.replace(a.out + suf + ".tmp", a.out + suf)
