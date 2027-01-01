#!/usr/bin/env bash
# CenSat secondary classes, end to end on synthetic data:
#   1. bin/censat_classes.py against the fixture and the expected classification of fengplab/chipseq (if that
#      repository is checked out next to this one), and against this test's own small annotation
#   2. bin/bin_table.py annotate: the per-bin secondary_set resolves to the record holding the bin midpoint
#   3. the censat_secondary feature set of step 06: a peak overlapping a record with several secondary classes is
#      counted once under each, and the labels do not partition the peaks
# Usage: bash tests/test_censat_secondary.sh [outdir]      (needs bedtools)
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
O="${1:-$(mktemp -d)}"; rm -rf "$O"; mkdir -p "$O"

# ---- a small CenSat annotation whose names carry secondary classes ------------------------------
# chr1 is 10,000 bp; records are 1,000 bp apart so every record holds exactly 10 bins of 100 bp.
printf "chr1\t10000\nchr2\t10000\n" > "$O/genome.sizes"
cat > "$O/censat.bed" <<'BED'
chr1	0	1000	hor_1_1(S1C1H1L)	0	.	0	0	0,0,0
chr1	1000	2000	hsat2_1_1(A1,B)	0	.	0	0	0,0,0
chr1	2000	3000	hsat3_1_1(Unknown)	0	.	0	0	0,0,0
chr1	3000	4000	gsat_1_1(GSATII;GSATX)	0	.	0	0	0,0,0
chr1	4000	5000	ct_1_1	0	.	0	0	0,0,0
chr2	0	1000	hor_X_1(S3CXH1L)	0	.	0	0	0,0,0
chr2	1000	2000	hsat3_Y_1(A4)	0	.	0	0	0,0,0
chr2	2000	3000	hor_1_2(S2C2H2)	0	.	0	0	0,0,0
chr2	3000	4000	hor_1_3	0	.	0	0	0,0,0
chr2	4000	5000	dhor_1_1(S2C3H1L)	0	.	0	0	0,0,0
chr2	5000	6000	hor_Y_1(S3CYH1L,S3CYH2)	0	.	0	0	0,0,0
BED
python3 "$ROOT/bin/censat_classes.py" "$O/censat.bed" --genome "$O/genome.sizes" \
    --class-map "$ROOT/assets/censat_class_map.tsv" --secondary-rules "$ROOT/assets/censat_secondary_rules.tsv" \
    --out-primary "$O/primary.bed" --out-secondary "$O/secondary.bed" --out-sets "$O/sets.tsv" \
    --report-prefix "$O/censat" 2> "$O/parse.err"
sort -k1,1 -k2,2n "$O/primary.bed" -o "$O/primary.bed"
sort -k1,1 -k2,2n "$O/secondary.bed" -o "$O/secondary.bed"

python3 - "$O" <<'PY'
import sys, csv
O = sys.argv[1]
def rows(p, hdr=False):
    with open(p) as fh:
        r = list(csv.reader(fh, delimiter="\t"))
    return r[1:] if hdr else r
ok = lambda c, w: (print("  ok:", w) if c else sys.exit("FAIL: " + w))

pri = {(r[0], int(r[1])): r[3] for r in rows(O + "/primary.bed")}
ok(pri[("chr1", 1000)] == "hsat2", "primary class from the name without the parenthetical and the _n_n parts")
ok(pri[("chr1", 4000)] == "ct", "a name without a parenthetical still gets its primary class")
ok(pri[("chr2", 0)] == "hor_X", "hor_X stays a primary class of its own (class map)")
ok(pri[("chr2", 1000)] == "hsat3_Y", "hsat3_Y stays a primary class of its own (class map)")

sec = sorted((r[0], int(r[1]), r[3]) for r in rows(O + "/secondary.bed"))
ok(("chr1", 1000, "HSat2A1") in sec and ("chr1", 1000, "HSat2B") in sec,
   "short labels get the primary-class prefix (A1, B -> HSat2A1, HSat2B)")
ok(("chr1", 3000, "GSATII") in sec and ("chr1", 3000, "GSATX") in sec, "the description is split on ';' as well as ','")
ok(not any(s[0] == "chr1" and s[1] == 2000 for s in sec), "'Unknown' leaves the record with no secondary class")
ok(("chr2", 1000, "HSat3A4") in sec, "the Y twin uses the autosomal prefix (A4 on hsat3_Y -> HSat3A4)")
ok(len([s for s in sec if s[1] == 1000 and s[0] == "chr1"]) == 2, "a record with two secondary classes has two rows")

## the activity aggregate derived from the trailing L of the array name
act = {(r[0], int(r[1])): r[3] for r in rows(O + "/secondary.bed") if r[3].startswith("hor_")}
ok(act.get(("chr1", 0)) == "hor_active", "a HOR array ending in L is hor_active")
ok(act.get(("chr2", 0)) == "hor_active", "hor_X with an L array is hor_active")
ok(act.get(("chr2", 2000)) == "hor_not_active", "a named HOR array without L is hor_not_active")
ok(("chr2", 3000) not in act, "a HOR record with no array name gets neither label (not called inactive)")
ok(("chr2", 4000) not in act, "dhor is left alone even with an L array")
ok(act.get(("chr2", 5000)) == "hor_active", "a record with both an L and a non-L array counts as active")
ok(not any(k[0] == "chr1" and k[1] == 1000 for k in act), "hsat2 gets no activity label")
hact = rows(O + "/censat.hor_activity.tsv", hdr=True)
ok(len(hact) == 5, "one row per HOR record in the activity table (5 here)")
byh = {(r[0], int(r[1])): r for r in hact}
ok(byh[("chr2", 3000)][5] == "unknown", "the unnamed HOR array is recorded as unknown, not inactive")
ok(byh[("chr2", 5000)][7] == "yes", "the both-L-and-non-L record is flagged in the activity table")

st = rows(O + "/sets.tsv", hdr=True)
ok(all(len(r) == 7 for r in st), "the sets file has one row per record")
ok(not any("hor_active" in r[6] or "hor_not_active" in r[6] for r in st),
   "the activity labels are NOT in the sets file: they must not make HOR bins multi-label in the models")
ok(len(st) == len(pri), "every CenSat record is in the sets file exactly once")
ok(len(pri) == 11, "all eleven records of the fixture are classified")
by = {(r[0], int(r[1])): r for r in st}
ok(by[("chr1", 1000)][6] == "HSat2A1,HSat2B" and by[("chr1", 1000)][5] == "2", "the set lists both members")
ok(by[("chr1", 2000)][4] == "0" and by[("chr1", 2000)][6] == "NA", "a record without a secondary class has set_id 0")
ids = {r[4]: r[6] for r in st}
ok(len(ids) == len({v for v in ids.values()}), "one set_id per distinct member list")
print("[test] parsing: ok")
PY

# ---- the per-bin secondary_set column ----------------------------------------------------------
python3 "$ROOT/bin/bin_table.py" annotate --sizes "$O/genome.sizes" --bin 100 --out "$O/bins" \
    --censat "$O/primary.bed" --rmsk /dev/null --censat-secondary-sets "$O/sets.tsv" > "$O/annotate.log" 2>&1 \
    || { cat "$O/annotate.log"; exit 1; }
python3 - "$O" <<'PY'
import sys, numpy as np, csv
O = sys.argv[1]
ok = lambda c, w: (print("  ok:", w) if c else sys.exit("FAIL: " + w))
D = O + "/bins/w100"
sets = {int(r["set_id"]): r["members"] for r in csv.DictReader(open(D + "/secondary_sets.tsv"), delimiter="\t")}
v = np.fromfile(D + "/chr1/secondary_set.int32", dtype="<i4")
ok(len(v) == 100, "one value per bin")
mem = [sets[x] for x in v]
ok(all(m == "S1C1H1L" for m in mem[0:10]), "bins 0-9 (record chr1:0-1000) carry its single secondary class")
ok(all(m == "HSat2A1,HSat2B" for m in mem[10:20]), "bins 10-19 carry both secondary classes of their record")
ok(all(m == "NA" for m in mem[20:30]), "bins of a record with no secondary class carry set 0")
ok(all(m == "NA" for m in mem[50:]), "bins outside every CenSat record carry set 0")
ok(sets[int(np.fromfile(D + "/chr2/secondary_set.int32", dtype="<i4")[15])] == "HSat3A4",
   "chr2 bins resolve to their own record, not to chr1's")
print("[test] bin table: ok")
PY

# ---- the censat_secondary feature set of the enrichment ------------------------------------------
# One peak in each of three records: the hor record (1 secondary class), the hsat2 record (2) and the hsat3
# record (none). count_labels must count the hsat2 peak under both of its labels and the hsat3 peak under none.
cat > "$O/peaks.bed" <<'BED'
chr1	400	600	chr1|p1
chr1	1400	1600	chr1|p2
chr1	2400	2600	chr1|p3
BED
cat > "$O/env.sh" <<EOF
export WORK="$O" OVERLAP_RULE=midpoint OVERLAP_FRACTION=0.5 CHROM_SIZES="$O/genome.sizes"
EOF
bash -c '
set -euo pipefail
source "'"$O"'/env.sh"; source "'"$ROOT"'/bin/lib.sh"
genome_file() { echo "'"$O"'/genome.sizes"; }   # no genome FASTA here: the chromosome order is all bedtools needs
count_labels "'"$O"'/peaks.bed" "'"$O"'/secondary.bed" | sort > "'"$O"'/counts.secondary.tsv"
count_labels "'"$O"'/peaks.bed" "'"$O"'/primary.bed" | sort > "'"$O"'/counts.primary.tsv"
label_peaks "'"$O"'/peaks.bed" "'"$O"'/secondary.bed" | sort > "'"$O"'/labels.secondary.tsv"
'
python3 - "$O" <<'PY'
import sys
O = sys.argv[1]
ok = lambda c, w: (print("  ok:", w) if c else sys.exit("FAIL: " + w))
cs = dict(l.split("\t") for l in open(O + "/counts.secondary.tsv").read().split("\n") if l)
cp = dict(l.split("\t") for l in open(O + "/counts.primary.tsv").read().split("\n") if l)
ok(cs.get("S1C1H1L") == "1", "the peak in the hor record is counted under its secondary class")
ok(cs.get("hor_active") == "1", "and under the activity aggregate of that record")
ok("hor_not_active" not in cs, "no peak is in a not-active HOR record here")
ok(cs.get("HSat2A1") == "1" and cs.get("HSat2B") == "1", "the peak in the two-class record is counted under each")
ok(sum(int(v) for k, v in cs.items() if k != "ANY") == 4 > 2,
   "the secondary labels do not partition the peaks: 4 label counts for 2 labelled peaks")
ok(cp.get("ANY") == "3", "all three peaks are in a CenSat record (the primary feature set's ANY)")
lab = [l.split("\t") for l in open(O + "/labels.secondary.tsv").read().split("\n") if l]
ok(sorted(x[2] for x in lab) == ["HSat2A1", "HSat2B", "S1C1H1L", "hor_active"],
   "per-peak labels list every secondary class and the activity aggregate")
ok(not any(x[0] == "chr1|p3" for x in lab), "the peak in the record without a secondary class gets no label")
print("[test] enrichment feature set: ok")
PY

# ---- the port against the upstream fixture, when that repository is available ---------------------
UP="${CHIPSEQ_REPO:-$ROOT/../fengplab/chipseq}"
if [[ -f "$UP/tests/censat_classification/make_fixture.py" ]]; then
    python3 "$UP/tests/censat_classification/make_fixture.py" "$O/fix" >/dev/null
    for src in censat.bed censat_old.bed; do
        python3 "$ROOT/bin/censat_classes.py" "$O/fix/$src" --genome "$O/fix/genome.sizes" \
            --class-map "$ROOT/assets/censat_class_map.tsv" --secondary-rules "$ROOT/assets/censat_secondary_rules.tsv" \
            --out-primary "$O/fix/p.bed" --out-secondary "$O/fix/s.bed" --out-sets "$O/fix/sets.tsv" 2>/dev/null
        awk 'BEGIN{FS=OFS="\t"} NR>1 { print $1,$2,$3,$4,$7 }' "$O/fix/sets.tsv" | sort -k1,1 -k2,2n > "$O/fix/got"
        sort -k1,1 -k2,2n "$O/fix/expected.tsv" > "$O/fix/exp"
        diff -q "$O/fix/exp" "$O/fix/got" >/dev/null \
            && echo "  ok: matches the expected classification of fengplab/chipseq ($src, $(wc -l < "$O/fix/got") records)" \
            || { echo "FAIL: differs from the expected classification of fengplab/chipseq ($src)"; diff "$O/fix/exp" "$O/fix/got" | head -20; exit 1; }
    done
else
    echo "  skipped: fengplab/chipseq not checked out at $UP (set CHIPSEQ_REPO to compare with its fixture)"
fi
grep -q "RULES THAT CHANGED NOTHING" "$O/censat.censat_classification.txt" \
    && echo "  ok: the classification summary flags the rules that changed nothing in this file" \
    || { echo "FAIL: no rule report in the classification summary"; exit 1; }
echo "[test] CenSat secondary classes: all checks passed"
