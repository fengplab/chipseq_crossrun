#!/usr/bin/env python3
"""Synthetic bin table, FIMO sites and libraries for the binding-model module / exclusion / site-gate test.

Genome: chr1, chr2 of 40,000 bins of 100 bp. CenSat arrays: 20 'hor' arrays and 8 'hsat3' arrays of 300 bins,
the rest outside CenSat. Families (12-bp sites, FIMO 1-based closed coordinates):
  F1, F2   module M01 (summed): each +0.5 per log2(1 + sites)
  F3, F4   module M02 (distinct sites): both match the same underlying sites (F4 shifted 2 bp, overlap 10 of 12 bp),
           plus some sites of their own. Binding follows the distinct sites: +0.6 per log2(1 + distinct)
  F5       no module, no effect
  F6       no module; sites in only 3 'hor' arrays, +2.0 there (sparse: below the site gate)
In 'hsat3' bins F1 has a +3.0 effect (the class excluded by binding_models.exclude_censat_classes).
CenSat secondary classes (written as the bin table's secondary_set column and secondary_sets.tsv, as step 01 and
step 17 would): the hor arrays alternate between 'S1CxH1L' and 'S1CxH2L', every third hor array also carries
'HSat2B' (a multi-label record: held out of the secondary strata by default), and the hsat3 arrays carry
'HSat3A1'. F2 has an extra +0.8 effect in S1CxH2L arrays only, and bins of S1CxH2L shift by +0.4 on their own
(the covariate the primary fits adjust for). Bins outside CenSat have no secondary class.
4 samples, binding = planted effect + GC effect + noise; input ~ gamma. Writes everything under <outdir>.
"""
import gzip, json, os, sys
import numpy as np

out = sys.argv[1]
rng = np.random.default_rng(11)
W, NB = 100, 40000
chroms = ["chr1", "chr2"]
work = os.path.join(out, "work"); B = os.path.join(work, "bins"); D = os.path.join(B, f"w{W}")
for d in (D, os.path.join(work, "models"), os.path.join(work, "motifs"), os.path.join(out, "tables"), os.path.join(out, "figures")):
    os.makedirs(d, exist_ok=True)
with open(os.path.join(out, "genome.sizes"), "w") as fh:
    for c in chroms:
        fh.write(f"{c}\t{NB * W}\n")
with open(os.path.join(work, "config.env"), "w") as fh:
    fh.write(f"export BINS_SIZE={W}\n")

def manifest(d):
    with open(os.path.join(d, "manifest.tsv"), "w") as fh:
        fh.write("chrom\tn_bins\tbin_size\tlength\n")
        for c in chroms:
            fh.write(f"{c}\t{NB}\t{W}\t{NB * W}\n")

manifest(D)
with open(os.path.join(D, "classes.tsv"), "w") as fh:
    fh.write("code\tclass\tsource\n1\thor\tcensat\n2\thsat3\tcensat\n")

# arrays: 14 hor + 4 hsat3 on chr1... spread over both chromosomes, 300 bins each, gaps between
cls, arr = {}, {}
aid = 0
hor_arrays = []
for ci, c in enumerate(chroms):
    k = np.zeros(NB, np.int16); a = np.full(NB, -1, np.int32)
    starts = np.arange(2000, NB - 1000, 2600)[:14]
    for j, s0 in enumerate(starts):
        code = 2 if j % 3 == 2 and (aid % 7) < 5 else 1
        k[s0:s0 + 300] = code; a[s0:s0 + 300] = aid
        if code == 1:
            hor_arrays.append((c, aid, s0))
        aid += 1
    cls[c], arr[c] = k, a
# secondary-class sets, by array: set 0 = none, then one id per distinct member list (as censat_classes.py writes)
SETS = {1: "S1CxH1L", 2: "S1CxH2L", 3: "S1CxH2L,HSat2B", 4: "HSat3A1"}
sec = {}
h2 = {c: np.zeros(NB, bool) for c in chroms}        # bins in an S1CxH2L array (single or multi-label)
hor_i = 0
for c in chroms:
    v = np.zeros(NB, np.int32)
    for j in range(aid):
        m = arr[c] == j
        if not m.any():
            continue
        if cls[c][m][0] == 2:
            v[m] = 4
        else:
            v[m] = (3 if hor_i % 3 == 2 else (2 if hor_i % 2 else 1))
            if v[m][0] in (2, 3):
                h2[c][m] = True
            hor_i += 1
    sec[c] = v
with open(os.path.join(D, "secondary_sets.tsv"), "w") as fh:
    fh.write("set_id\tmembers\tn_secondary\n0\tNA\t0\n")
    for k, v in SETS.items():
        fh.write(f"{k}\t{v}\t{len(v.split(','))}\n")

gc = {c: rng.uniform(0.3, 0.6, NB).astype(np.float32) for c in chroms}
for c in chroms:
    os.makedirs(os.path.join(D, c), exist_ok=True)
    cls[c].astype("<i2").tofile(os.path.join(D, c, "class.int16"))
    arr[c].astype("<i4").tofile(os.path.join(D, c, "array_id.int32"))
    sec[c].astype("<i4").tofile(os.path.join(D, c, "secondary_set.int32"))
    np.ones(NB, "<f4").tofile(os.path.join(D, c, "mappability.float32"))
    gc[c].astype("<f4").tofile(os.path.join(D, c, "gc.float32"))
    np.zeros(NB, "<f4").tofile(os.path.join(D, c, "n_frac.float32"))

# sites: per family a list of (chrom, start0) 12-bp sites
sites = {f: [] for f in ("F1", "F2", "F3", "F4", "F5", "F6")}
cnt = {f: {c: np.zeros(NB, int) for c in chroms} for f in sites}
distinct34 = {c: np.zeros(NB, int) for c in chroms}
def place(f, c, b, off=0):
    s0 = b * W + 10 + off
    sites[f].append((c, s0)); cnt[f][c][b] += 1
for c in chroms:
    for f in ("F1", "F2", "F5"):
        for b in rng.choice(NB, 6000, replace=False):
            for _ in range(rng.integers(1, 4)):
                place(f, c, b, off=int(rng.integers(0, 60)))
    # shared F3/F4 sites: F3 at x, F4 at x + 2 (overlap 10 of 12 bp: one distinct site)
    for b in rng.choice(NB, 5000, replace=False):
        for _ in range(rng.integers(1, 3)):
            off = int(rng.integers(0, 70))
            place("F3", c, b, off); place("F4", c, b, off + 2); distinct34[c][b] += 1
    own = rng.choice(NB, 3000, replace=False)                # own sites (disjoint bins for F3 and F4), at least 18 bp
    for f, bins in (("F3", own[:1500]), ("F4", own[1500:])):  # past the shared sites' starts: overlap < half a site
        for b in bins:
            place(f, c, b, off=80); distinct34[c][b] += 1
# F6: 2-3 sites in a few bins of 3 hor arrays only
for (c, a_id, s0) in hor_arrays[:3]:
    for b in s0 + rng.choice(300, 20, replace=False):
        place("F6", c, int(b))

fimo_dir = os.path.join(B, "fimo"); os.makedirs(fimo_dir, exist_ok=True)
with open(os.path.join(fimo_dir, "families.tsv"), "w") as fam_fh:
    fam_fh.write("family\tkey\tmeme\n")
    for f, lst in sites.items():
        fam_fh.write(f"{f}\tk{f}\tnone\n")
        with gzip.open(os.path.join(fimo_dir, f"{f}.k{f}.tsv.gz"), "wt") as fh:
            fh.write("motif_id\tmotif_alt_id\tsequence_name\tstart\tstop\tstrand\tscore\tp-value\tq-value\n")
            for c, s0 in sorted(lst):
                fh.write(f"{f}\t{f}\t{c}\t{s0 + 1}\t{s0 + 12}\t+\t10\t1e-5\t\n")   # 0-based s0 -> 1-based closed

with open(os.path.join(work, "motifs", "family_modules.tsv"), "w") as fh:
    fh.write("family_id\tmodule_id\tmembership\taffinity\tmodule_size\n")
    for f, m in (("F1", "M01"), ("F2", "M01"), ("F3", "M02"), ("F4", "M02")):
        fh.write(f"{f}\t{m}\tprimary\tNA\t2\n")
    fh.write("F5\tNA\tnone\tNA\tNA\nF6\tNA\tnone\tNA\tNA\n")
    fh.write("F5\tM01\tsecondary\t0.4\t2\n")                 # secondary memberships must be ignored

l2 = lambda x: np.log2(1 + x)
libs = ["sample_id\tlibrary\tname"]
for si in range(4):
    sid = f"S{si + 1}"
    for lib in ("IP", "control"):
        name = f"{sid}_{lib}"
        d = os.path.join(D, name); os.makedirs(d, exist_ok=True); manifest(d)
        for c in chroms:
            os.makedirs(os.path.join(d, c), exist_ok=True)
        libs.append(f"{sid}\t{lib}\t{name}")
    for c in chroms:
        inp = rng.gamma(20, 1.0, NB)
        y = (0.5 * l2(cnt["F1"][c]) + 0.5 * l2(cnt["F2"][c]) + 0.6 * l2(distinct34[c]) + 0.0 * l2(cnt["F5"][c])
             + 2.0 * l2(cnt["F6"][c]) + 1.5 * (gc[c] - 0.45) + rng.normal(0, 0.3, NB) + 0.1 * si)
        y = y + np.where(cls[c] == 2, 3.0 * l2(cnt["F1"][c]) + 1.0, 0.0)
        y = y + np.where(h2[c], 0.8 * l2(cnt["F2"][c]) + 0.4, 0.0)      # S1CxH2L: extra F2 effect and a level shift
        ip = inp * 2 ** y
        for lib, v in (("IP", ip), ("control", inp)):
            for col in ("all", "uniq"):
                v.astype("<f4").tofile(os.path.join(D, f"{sid}_{lib}", c, f"{col}.float32"))
    for lib in ("IP", "control"):
        json.dump({"fragments": 1e6, "unique": 1e6}, open(os.path.join(D, f"{sid}_{lib}", "library.json"), "w"))
open(os.path.join(D, "libraries.tsv"), "w").write("\n".join(libs) + "\n")
with open(os.path.join(work, "models", "design_matrix.tsv"), "w") as fh:
    fh.write("sample_id\n" + "".join(f"S{i + 1}\n" for i in range(4)))
open(os.path.join(work, "models", "estimable_terms.tsv"), "w").write("term\tcovariate\tlevel\treference\n")
open(os.path.join(out, "tables", "table09b_design_estimability.tsv"), "w").write("covariate\tlevel\tstatus\taliased_with\n")
print("ok", {f: len(v) for f, v in sites.items()},
      "secondary bins:", {SETS[k]: int(sum((sec[c] == k).sum() for c in chroms)) for k in SETS})
