#!/usr/bin/env python3
"""Tidy qPCR Cq exports (Bio-Rad CFX "Quantification Cq Results", .xlsx or .csv) into ddCq tables.

Built for the oligo-transfection assay (cGAS activation by peak-sequence oligos), but nothing about one experiment
is hard-coded: the plates and the sample layout come from two small TSV files.

--plates TSV, one row per block of wells measured for one target:
    file      the CFX export (path relative to the TSV, or absolute)
    target    gene measured in that block (e.g. ACTB, IFNB1, IFIT1)
    rows      first-last plate rows of the block, e.g. A-F
--layout TSV, one row per well of the sample block (the same layout is repeated in every block):
    block_well  well within the block: row letter counted from the block's first row (A = first row) + column,
                e.g. A01 = first row of the block, column 1
    sample      what was transfected (an oligo name, PEI, HT, ...)
    dose        dose label (e.g. 1, 2 for ug/mL); may be empty
    condition   one name per transfection (e.g. top1_1); the wells of a condition are its technical replicates
    role        oligo | negative_control | positive_control
    oligo_id    for role oligo: the sequence's id in the oligo FASTA; empty otherwise
    calibrator  condition whose mean dCq is subtracted (ddCq); empty = none (no fold reported)

Every target well is paired with the reference-gene well (--reference, default ACTB) at the same block position,
which must be on a block of the reference target. dCq = Cq(target) - Cq(reference) per well; mean dCq per
condition; ddCq = mean dCq - mean dCq of the calibrator condition (same target); log2 fold = -ddCq; fold = 2^-ddCq.
fold_mean_of_wells is the mean of the per-well folds (2^-(dCq_well - calibrator dCq)), the arithmetic often used in
spreadsheets, kept only for comparison. Wells without a Cq (undetermined) are counted and left out of the means.
A condition with no fold (all its wells, or all its calibrator's wells, undetermined) does not stop the run: it is
written as NA with a loud WARNING, and oligo_motif_activation.R skips that oligo (also with a loud warning).
Technical triplicates whose Cq spans more than --range-flag (default 0.5) are flagged, never removed.

Usage (cluster, login node, from the bundle directory with the crossrun environment active):
  python3 extra/oligo_activation/tidy_qpcr.py --plates plates.tsv --layout layout.tsv --out PREFIX
        [--reference ACTB] [--range-flag 0.5] [--oligos oligos.fa]
Writes PREFIX.wells.tsv, PREFIX.summary.tsv, PREFIX.run_info.tsv and PREFIX.xlsx (the same calculation as
spreadsheet formulas, recalculated when the workbook is opened; with --oligos it also lists the sequences).
Outputs are written to temporary names and renamed only when everything succeeded.
"""
import argparse
import csv
import datetime
import math
import os
import re
import statistics
import sys

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--plates", required=True)
ap.add_argument("--layout", required=True)
ap.add_argument("--out", required=True, help="output prefix")
ap.add_argument("--reference", default="ACTB", help="reference gene (a target in --plates)")
ap.add_argument("--range-flag", type=float, default=0.5, help="flag triplicates whose Cq range exceeds this")
ap.add_argument("--oligos", help="oligo FASTA (adds an Oligos sheet to the workbook)")
a = ap.parse_args()


def die(msg):
    sys.exit(f"[tidy_qpcr] ERROR: {msg}")


def read_tsv(path):
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    return [{k.strip(): (v or "").strip() for k, v in r.items() if k is not None} for r in rows]


def norm_well(w):
    m = re.fullmatch(r"([A-Pa-p])0*([0-9]{1,2})", (w or "").strip())
    if not m:
        return None
    return f"{m.group(1).upper()}{int(m.group(2)):02d}"


def read_cfx(path):
    """Well -> Cq (None if undetermined) from a CFX Cq export (.xlsx first sheet, or .csv)."""
    if path.lower().endswith((".xlsx", ".xlsm")):
        import openpyxl
        ws = openpyxl.load_workbook(path, data_only=True, read_only=True).worksheets[0]
        rows = [list(r) for r in ws.iter_rows(values_only=True)]
    else:
        with open(path, newline="") as fh:
            rows = list(csv.reader(fh))
    hi = next((i for i, r in enumerate(rows) if r and "Well" in [str(x).strip() for x in r if x is not None]), None)
    if hi is None:
        die(f"{path}: no header row with a 'Well' column")
    head = [str(x).strip() if x is not None else "" for x in rows[hi]]
    if "Cq" not in head:
        die(f"{path}: no 'Cq' column")
    iw, ic = head.index("Well"), head.index("Cq")
    it = head.index("Target") if "Target" in head else None
    isa = head.index("Sample") if "Sample" in head else None
    out = {}
    for r in rows[hi + 1:]:
        if len(r) <= max(iw, ic) or r[iw] in (None, ""):
            continue
        w = norm_well(str(r[iw]))
        if w is None:
            die(f"{path}: cannot read well '{r[iw]}'")
        v = r[ic]
        if v in (None, "") or (isinstance(v, str) and v.strip().lower() in ("", "nan", "undetermined", "n/a")):
            cq = None
        else:
            try:
                cq = float(v)
            except ValueError:
                die(f"{path}: well {w}: Cq '{v}' is not a number")
            if math.isnan(cq):
                cq = None
        lab = " / ".join(str(r[i]).strip() for i in (it, isa) if i is not None and r[i] not in (None, ""))
        if w in out:
            die(f"{path}: well {w} appears twice")
        out[w] = (cq, lab)
    return out


# ---- inputs ------------------------------------------------------------------------------------------------
plates = read_tsv(a.plates)
for c in ("file", "target", "rows"):
    if not plates or c not in plates[0]:
        die(f"--plates needs columns file, target, rows")
layout = read_tsv(a.layout)
for c in ("block_well", "sample", "dose", "condition", "role", "oligo_id", "calibrator"):
    if not layout or c not in layout[0]:
        die(f"--layout needs columns block_well, sample, dose, condition, role, oligo_id, calibrator (missing {c})")
lay = {}
cond_info = {}
for r in layout:
    bw = norm_well(r["block_well"])
    if bw is None:
        die(f"layout: bad block_well '{r['block_well']}'")
    if bw in lay:
        die(f"layout: block_well {bw} listed twice")
    if r["role"] not in ("oligo", "negative_control", "positive_control"):
        die(f"layout {bw}: role must be oligo, negative_control or positive_control, not '{r['role']}'")
    if not r["condition"]:
        die(f"layout {bw}: empty condition")
    if r["role"] == "oligo" and not r["oligo_id"]:
        die(f"layout {bw}: role oligo needs an oligo_id (the sequence id in the oligo FASTA)")
    lay[bw] = r
    key = (r["sample"], r["dose"], r["role"], r["oligo_id"], r["calibrator"])
    if cond_info.setdefault(r["condition"], key) != key:
        die(f"layout: condition {r['condition']} has wells with different sample/dose/role/oligo_id/calibrator")
for c, (_s, _d, _r, _o, cal) in cond_info.items():
    if cal and cal not in cond_info:
        die(f"layout: calibrator '{cal}' of condition {c} is not a condition")
n_block_rows = len({bw[0] for bw in lay})

tsv_dir = os.path.dirname(os.path.abspath(a.plates))
wells = []          # dicts
ref_cq = {}         # (plate file, block_well) is not enough: reference blocks are looked up by block_well only
targets = []
cache = {}
for p in plates:
    f = p["file"] if os.path.isabs(p["file"]) else os.path.join(tsv_dir, p["file"])
    if not os.path.exists(f):
        die(f"plate file not found: {f}")
    m = re.fullmatch(r"([A-P])\s*-\s*([A-P])", p["rows"].upper())
    if not m:
        die(f"plates: rows must look like A-F, not '{p['rows']}'")
    r0, r1 = ord(m.group(1)), ord(m.group(2))
    if r1 - r0 + 1 != n_block_rows:
        die(f"plates: block {p['rows']} of {p['target']} has {r1 - r0 + 1} rows, the layout has {n_block_rows}")
    data = cache.setdefault(f, read_cfx(f))
    if p["target"] not in targets:
        targets.append(p["target"])
    for bw, L in lay.items():
        w = f"{chr(r0 + ord(bw[0]) - ord('A'))}{bw[1:]}"
        if w not in data:
            die(f"{os.path.basename(f)}: well {w} ({p['target']}, layout {bw} = {L['condition']}) is missing")
        cq, lab = data[w]
        rec = dict(plate=os.path.basename(f), well=w, target=p["target"], block_well=bw, sample=L["sample"],
                   dose=L["dose"], condition=L["condition"], role=L["role"], oligo_id=L["oligo_id"], Cq=cq,
                   file_label=lab)
        wells.append(rec)
        if p["target"] == a.reference:
            if bw in ref_cq:
                die(f"reference {a.reference} is measured twice for layout well {bw}")
            ref_cq[bw] = (cq, f"{os.path.basename(f)}:{w}")
if a.reference not in targets:
    die(f"--reference {a.reference} is not a target in --plates")
if len(targets) < 2:
    die("--plates needs the reference and at least one other target")

# ---- per-well dCq --------------------------------------------------------------------------------------------
tech_rep = {}
for r in sorted(lay):
    c = lay[r]["condition"]
    tech_rep[r] = tech_rep.setdefault(("n", c), 0) + 1
    tech_rep[("n", c)] = tech_rep[r]
for w in wells:
    w["tech_rep"] = tech_rep[w["block_well"]]
    rc, rw = ref_cq[w["block_well"]]
    w["ref_well"], w["ref_Cq"] = rw, rc
    w["dCq"] = None if (w["target"] == a.reference or w["Cq"] is None or rc is None) else w["Cq"] - rc

# ---- per-condition summary -------------------------------------------------------------------------------------
summary = []
mean_dcq = {}
for t in targets:
    if t == a.reference:
        continue
    for c in dict.fromkeys(L["condition"] for L in lay.values()):
        ws_ = [w for w in wells if w["target"] == t and w["condition"] == c]
        d = [w["dCq"] for w in ws_ if w["dCq"] is not None]
        mean_dcq[(t, c)] = statistics.mean(d) if d else None
for t in targets:
    if t == a.reference:
        continue
    for c in dict.fromkeys(L["condition"] for L in lay.values()):
        ws_ = [w for w in wells if w["target"] == t and w["condition"] == c]
        s, dose, role, oid, cal = cond_info[c]
        cqs = [w["Cq"] for w in ws_ if w["Cq"] is not None]
        refs = [w["ref_Cq"] for w in ws_ if w["ref_Cq"] is not None]
        d = [w["dCq"] for w in ws_ if w["dCq"] is not None]
        md = mean_dcq[(t, c)]
        cd = mean_dcq.get((t, cal)) if cal else None
        dd = (md - cd) if (md is not None and cd is not None) else None
        rng = (max(cqs) - min(cqs)) if len(cqs) > 1 else None
        fw = (statistics.mean(2 ** -(x - cd) for x in d) if (d and cd is not None) else None)
        summary.append(dict(
            target=t, condition=c, sample=s, dose=dose, role=role, oligo_id=oid, calibrator=cal,
            n_wells=len(ws_), n_undetermined=len(ws_) - len(cqs), n_dCq=len(d),
            mean_Cq=statistics.mean(cqs) if cqs else None, mean_ref_Cq=statistics.mean(refs) if refs else None,
            Cq_range=rng, range_flag="CHECK" if (rng is not None and rng > a.range_flag) else "",
            mean_dCq=md, sd_dCq=statistics.stdev(d) if len(d) > 1 else None, calibrator_dCq=cd, ddCq=dd,
            log2_fold=None if dd is None else -dd, fold=None if dd is None else 2 ** -dd, fold_mean_of_wells=fw))

n_undet = sum(1 for w in wells if w["Cq"] is None)
print(f"[tidy_qpcr] {len(wells)} wells ({n_undet} without Cq) on {len(cache)} plate file(s); targets "
      f"{', '.join(targets)} (reference {a.reference}); {len(cond_info)} conditions; "
      f"{sum(1 for s in summary if s['range_flag'])} of {len(summary)} target triplicates flagged "
      f"(Cq range > {a.range_flag})", file=sys.stderr)
# A condition whose target wells (or whose calibrator's wells) all lack a Cq gets no fold: it is written with NA
# and announced loudly, and oligo_motif_activation.R skips the oligo. Undetermined can mean the transcript was below
# detection (a real, very low value) as well as a failed reaction: check the wells before trusting the skip.
nofold = [s for s in summary if s["calibrator"] and s["ddCq"] is None]
if nofold:
    bar = "!" * 100
    print(bar, file=sys.stderr)
    print(f"[tidy_qpcr] WARNING: NO FOLD FOR {len(nofold)} TARGET x CONDITION(S) - written as NA; "
          f"oligo_motif_activation.R will skip these oligos:", file=sys.stderr)
    for s in nofold:
        why = ("no target well has a Cq" if s["mean_dCq"] is None and s["n_wells"] == s["n_undetermined"]
               else "no well has both a target and a reference Cq" if s["mean_dCq"] is None
               else f"calibrator {s['calibrator']} has no dCq")
        print(f"[tidy_qpcr] WARNING:   {s['target']} {s['condition']} ({s['role']}"
              f"{', ' + s['oligo_id'] if s['oligo_id'] else ''}): {why}", file=sys.stderr)
    print(bar, file=sys.stderr)


# ---- write ---------------------------------------------------------------------------------------------------
def fmt(v):
    if v is None:
        return "NA"
    if isinstance(v, float):
        return f"{v:.6g}"
    return str(v)


tmp = []


def write_tsv(path, rows, cols):
    with open(path + ".tmp", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(fmt(r[c]) for c in cols) + "\n")
    tmp.append(path)


wcols = ["plate", "well", "target", "block_well", "sample", "dose", "condition", "role", "oligo_id", "tech_rep",
         "Cq", "ref_well", "ref_Cq", "dCq", "file_label"]
scols = ["target", "condition", "sample", "dose", "role", "oligo_id", "calibrator", "n_wells", "n_undetermined",
         "n_dCq", "mean_Cq", "mean_ref_Cq", "Cq_range", "range_flag", "mean_dCq", "sd_dCq", "calibrator_dCq", "ddCq",
         "log2_fold", "fold", "fold_mean_of_wells"]
write_tsv(a.out + ".wells.tsv", wells, wcols)
write_tsv(a.out + ".summary.tsv", summary, scols)
info = [("date_utc", datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d %H:%M:%S")),
        ("plates", os.path.abspath(a.plates)), ("layout", os.path.abspath(a.layout)),
        ("plate_files", ";".join(cache)), ("reference", a.reference), ("range_flag", a.range_flag),
        ("oligos", os.path.abspath(a.oligos) if a.oligos else ""), ("python", sys.version.split()[0])]
try:
    import openpyxl
    info.append(("openpyxl", openpyxl.__version__))
except ImportError:
    die("openpyxl is needed (it is in environment.yml)")
with open(a.out + ".run_info.tsv.tmp", "w") as fh:
    fh.write("setting\tvalue\n")
    for k, v in info:
        fh.write(f"{k}\t{v}\n")
tmp.append(a.out + ".run_info.tsv")

# ---- workbook: same calculation as live formulas ---------------------------------------------------------------
from openpyxl.comments import Comment
from openpyxl.styles import Font, PatternFill
from openpyxl.utils import get_column_letter

ARIAL = Font(name="Arial", size=10)
BOLD = Font(name="Arial", size=10, bold=True)
BLUE = Font(name="Arial", size=10, color="0000FF")
HEAD = PatternFill("solid", fgColor="DDE5F0")
YEL = PatternFill("solid", fgColor="FFFF00")
wb = openpyxl.Workbook()
rd = wb.active
rd.title = "README"
cals = sorted({f"{c} -> {v[4]}" for c, v in cond_info.items() if v[4]})
text = [
    "Cleaned qPCR data (written by extra/oligo_activation/tidy_qpcr.py)",
    "",
    f"Plate files: {', '.join(os.path.basename(f) for f in cache)}. Blocks: "
    + "; ".join(f"{p['target']} rows {p['rows']} of {os.path.basename(p['file'])}" for p in plates) + ".",
    "Raw Cq values are copied unchanged (blue). Everything else is a formula and recalculates if a Cq is edited.",
    "",
    f"Each target well is paired with the {a.reference} well at the same position of the sample block "
    "(column 'ref_well' of sheet Wells).",
    "A condition is one transfection; its wells are technical replicates (no biological replicates are implied).",
    "dCq = Cq(target) - Cq(reference), per well. ddCq = mean dCq - mean dCq of the calibrator condition (same "
    "target). log2 fold = -ddCq; fold = 2^-ddCq.",
    "fold_mean_of_wells = mean of the per-well folds (the arithmetic of many lab spreadsheets), for comparison.",
    "Calibrators: " + ("; ".join(cals) if cals else "none"),
    "Cq range flag: max-min Cq of a target triplicate above Summary!B1. Flagged wells are kept, never removed.",
    "Wells without a Cq (undetermined) are blank in Wells and left out of the means.",
]
if a.oligos:
    text += ["", "Oligos: sequences from " + os.path.basename(a.oligos) + "; GC_fraction is a formula."]
for i, t in enumerate(text, 1):
    rd.cell(i, 1, t).font = BOLD if i == 1 else ARIAL
rd.column_dimensions["A"].width = 150

ws = wb.create_sheet("Wells")
hdr = ["plate", "well", "target", "block_well", "sample", "dose", "condition", "role", "oligo_id", "tech_rep", "Cq",
       "ref_well", "ref_Cq", "dCq", "key", "file_label", "calibrator", "sq_dev_dCq", "well_fold"]
for j, h in enumerate(hdr, 1):
    c = ws.cell(1, j, h)
    c.font, c.fill = BOLD, HEAD
last = len(wells) + 1
for i, w in enumerate(wells, 2):
    vals = [w["plate"], w["well"], w["target"], w["block_well"], w["sample"], w["dose"] or None, w["condition"],
            w["role"], w["oligo_id"] or None, w["tech_rep"], w["Cq"], w["ref_well"]]
    for j, v in enumerate(vals, 1):
        if isinstance(v, str) and re.fullmatch(r"-?\d+(\.\d+)?", v) and j == 6:
            v = float(v) if "." in v else int(v)
        ws.cell(i, j, v).font = BLUE if j == 11 else ARIAL
    ws.cell(i, 13, f'=IF(INDEX($K$2:$K${last},MATCH("{a.reference}|"&D{i},$O$2:$O${last},0))="","",'
                   f'INDEX($K$2:$K${last},MATCH("{a.reference}|"&D{i},$O$2:$O${last},0)))').font = ARIAL
    ws.cell(i, 14, f'=IF(OR(C{i}="{a.reference}",K{i}="",M{i}=""),"",K{i}-M{i})').font = ARIAL
    ws.cell(i, 15, f'=C{i}&"|"&D{i}').font = ARIAL
    ws.cell(i, 16, w["file_label"]).font = ARIAL
    ws.cell(i, 17, cond_info[w["condition"]][4] or None).font = ARIAL
    # helper columns (plain SUMIFS/AVERAGEIFS in Summary, no array formulas): squared deviation of dCq from its
    # condition's mean, and the per-well fold against the calibrator's mean dCq
    ws.cell(i, 18, f'=IF(N{i}="","",(N{i}-AVERAGEIFS($N$2:$N${last},$C$2:$C${last},C{i},$G$2:$G${last},G{i}))^2)').font = ARIAL
    ws.cell(i, 19, f'=IF(OR(N{i}="",Q{i}=""),"",IFERROR(2^-(N{i}-AVERAGEIFS($N$2:$N${last},$C$2:$C${last},C{i},$G$2:$G${last},Q{i})),""))').font = ARIAL
    ws.cell(i, 18).number_format = "0.000"
    ws.cell(i, 19).number_format = "0.00"
    for j in (11, 13, 14):
        ws.cell(i, j).number_format = "0.00"
ws.cell(1, 15).comment = Comment("Lookup key (target|block_well) used to find each well's reference Cq.", "tidy_qpcr")
ws.freeze_panes = "A2"
ws.auto_filter.ref = f"A1:S{last}"
for j, wd in enumerate([28, 6, 14, 10, 8, 6, 11, 16, 9, 8, 8, 34, 8, 8, 18, 24, 11, 11, 10], 1):
    ws.column_dimensions[get_column_letter(j)].width = wd

sm = wb.create_sheet("Summary")
sm["A1"] = "Cq range flag threshold (Cq)"
sm["A1"].font = BOLD
sm["B1"] = a.range_flag
sm["B1"].font, sm["B1"].fill = BLUE, YEL
sm["B1"].comment = Comment("Editable: a technical triplicate whose target Cq spans more than this is flagged.",
                           "tidy_qpcr")
cols = ["target", "condition", "sample", "dose", "role", "oligo_id", "calibrator", "n_wells", "n_with_Cq",
        "mean_Cq", "mean_ref_Cq", "Cq_range", "range_flag", "mean_dCq", "sd_dCq", "calibrator_dCq", "ddCq",
        "log2_fold", "fold", "fold_mean_of_wells"]
for j, h in enumerate(cols, 1):
    c = sm.cell(3, j, h)
    c.font, c.fill = BOLD, HEAD
T, C = f"Wells!$C$2:$C${last}", f"Wells!$G$2:$G${last}"
K, M, N = f"Wells!$K$2:$K${last}", f"Wells!$M$2:$M${last}", f"Wells!$N$2:$N${last}"
R, S = f"Wells!$R$2:$R${last}", f"Wells!$S$2:$S${last}"
for i, s in enumerate(summary, 4):
    d = s["dose"]
    d = (float(d) if "." in d else int(d)) if re.fullmatch(r"-?\d+(\.\d+)?", d) else (d or None)
    for j, v in enumerate([s["target"], s["condition"], s["sample"], d, s["role"], s["oligo_id"] or None,
                           s["calibrator"] or None], 1):
        sm.cell(i, j, v).font = ARIAL
    crit = f"{T},$A{i},{C},$B{i}"
    f = {
        8: f"=COUNTIFS({crit})",
        9: f'=COUNTIFS({crit},{K},"<>")',
        10: f'=IFERROR(AVERAGEIFS({K},{crit}),"")',
        11: f'=IFERROR(AVERAGEIFS({M},{crit}),"")',
        12: f'=IF(I{i}<2,"",_xlfn.MAXIFS({K},{crit})-_xlfn.MINIFS({K},{crit}))',
        13: f'=IF(L{i}="","",IF(L{i}>$B$1,"CHECK",""))',
        14: f'=IFERROR(AVERAGEIFS({N},{crit}),"")',
        15: f'=IFERROR(IF(COUNTIFS({crit},{N},">-1E+300")<2,"",SQRT(SUMIFS({R},{crit})/(COUNTIFS({crit},{N},">-1E+300")-1))),"")',
        16: f'=IF(G{i}="","",IFERROR(AVERAGEIFS({N},{T},$A{i},{C},$G{i}),""))',
        17: f'=IF(OR(G{i}="",N{i}="",P{i}=""),"",N{i}-P{i})',
        18: f'=IF(Q{i}="","",-Q{i})',
        19: f'=IF(Q{i}="","",2^-Q{i})',
        20: f'=IF(Q{i}="","",IFERROR(AVERAGEIFS({S},{crit}),""))',
    }
    for j, v in f.items():
        c = sm.cell(i, j, v)
        c.font = ARIAL
        if j in (10, 11, 12, 14, 15, 16, 17, 18):
            c.number_format = "0.00"
        if j in (19, 20):
            c.number_format = "0.0"
sm.cell(3, 7).comment = Comment("Condition whose mean dCq is subtracted (from the layout file).", "tidy_qpcr")
sm.cell(3, 20).comment = Comment("Mean of the per-well folds, for comparison with spreadsheets that average folds.",
                                 "tidy_qpcr")
sm.freeze_panes = "C4"
sm.auto_filter.ref = f"A3:T{3 + len(summary)}"
for j, wd in enumerate([14, 12, 8, 6, 16, 9, 10, 8, 9, 9, 11, 9, 10, 9, 8, 13, 8, 9, 7, 17], 1):
    sm.column_dimensions[get_column_letter(j)].width = wd

if a.oligos:
    ol = wb.create_sheet("Oligos")
    for j, h in enumerate(["oligo_id", "header", "sequence", "length", "GC_fraction"], 1):
        c = ol.cell(1, j, h)
        c.font, c.fill = BOLD, HEAD
    recs, name, buf = [], None, []
    for line in open(a.oligos):
        line = line.strip()
        if line.startswith(">"):
            if name is not None:
                recs.append((name, "".join(buf)))
            name, buf = line[1:], []
        elif line:
            buf.append(line.upper())
    if name is not None:
        recs.append((name, "".join(buf)))
    for i, (h, sq) in enumerate(recs, 2):
        ol.cell(i, 1, h.split()[0]).font = ARIAL
        ol.cell(i, 2, h).font = ARIAL
        ol.cell(i, 3, sq).font = BLUE
        ol.cell(i, 4, f"=LEN(C{i})").font = ARIAL
        ol.cell(i, 5, f'=(LEN(C{i})-LEN(SUBSTITUTE(SUBSTITUTE(C{i},"G",""),"C","")))/LEN(C{i})').font = ARIAL
        ol.cell(i, 5).number_format = "0.00"
    for j, wd in enumerate([9, 70, 64, 7, 11], 1):
        ol.column_dimensions[get_column_letter(j)].width = wd
    ol.freeze_panes = "B2"
wb.save(a.out + ".xlsx.tmp")
tmp.append(a.out + ".xlsx")
for p in tmp:
    os.replace(p + ".tmp", p)
print(f"[tidy_qpcr] wrote {a.out}.wells.tsv, .summary.tsv, .run_info.tsv, .xlsx", file=sys.stderr)
