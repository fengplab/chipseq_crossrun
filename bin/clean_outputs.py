#!/usr/bin/env python3

"""
Delete the outputs of chosen pipeline steps, so a rerun cannot pick up stale results.

  python3 bin/clean_outputs.py CONFIG --steps 5-9,17-21        # dry run: lists what would go
  python3 bin/clean_outputs.py CONFIG --steps 6 --downstream    # step 6 and every step after it
  python3 bin/clean_outputs.py CONFIG --steps 5-9 --yes         # delete
  python3 bin/clean_outputs.py CONFIG --all --yes               # every output of every step
  python3 bin/clean_outputs.py --check                          # only check this script against the code

Nothing is deleted without --yes. Everything deleted must lie inside the config's outdir: the raw data, the
config, the repository and anything else outside it is never touched, and a path that resolves outside stops
the run. The deletion is logged to <outdir>/logs/clean_outputs_<YYYYmmdd-HHMMSS>.log.

Two caches are kept unless --include-cache, because they are keyed by content and not made stale by a
configuration change, and both cost hours to rebuild:
  work/bins/fimo/                   genome-wide FIMO sites per family representative (steps 05 and 17)
  work/qc/mappability_k*.bedgraph*  the GenMap per-base track (step 15; the index itself usually lives
                                    outside outdir and is never touched)
Step logs under <outdir>/logs/ are kept unless --logs: they are the record of what was run.

Which tables and figures belong to a step is worked out from the step's own source files, not from a list
kept here, so it cannot drift as outputs are added or renamed. --check verifies that every table and figure
the code writes is claimed by exactly one step and that no step claims an output the code never writes;
run it after adding a step or an output (bin/check_names.py checks the names themselves).
"""

import argparse
import datetime
import glob
import os
import re
import shutil
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TABLE_RX = re.compile(r"""["'](table\d\d[a-z]?_[A-Za-z0-9_]+)["']""")
FIG_RX = re.compile(r"""["'](fig\d\d[a-z]?)_""")
XSTREME_RX = re.compile(r"\b(xstreme_(?:motifs|run_info|sea))\.tsv")      # step 2 intermediates in tables/

# Per step: the source files it runs (for the table and figure names) and the paths it writes under outdir.
# A path ending in '/' is a directory; the others are glob patterns. Keep in step with run_all.sh.
STEPS = {
    0:  ("setup", ["bin/00_setup.py"],
         ["work/config.env", "work/samples.tsv", "work/layouts.tsv", "work/missing_files.tsv"]),
    1:  ("prepare inputs", ["steps/01_prepare_inputs.sh", "bin/features_to_classbed.py", "bin/censat_classes.py",
                            "bin/chrom_alias.py"],
         ["work/annot/", "work/peaks/"]),
    2:  ("motif discovery", ["steps/02_motif_discovery.sh", "bin/02_parse_xstreme.py", "bin/assemble_discovery.py"],
         ["work/meme/", "work/xstreme/", "work/control_seqs/", "work/discovery/"]),
    3:  ("sequences", ["steps/03_sequences.sh"], ["work/seqs/"]),
    4:  ("motif families", ["steps/04_motif_families.sh", "R/04_cluster_families.R", "R/family_clustering.R",
                            "bin/write_family_reps.py", "bin/cooccupancy.py"],
         ["work/motifs/tomtom_all_vs_all.tsv", "work/motifs/families*.tsv", "work/motifs/family_reps.meme",
          "work/motifs/family_rep_features.tsv", "work/motifs/cooccupancy/", "work/motifs/family_tuning*"]),
    5:  ("motif scans", ["steps/05_motif_scan.sh", "bin/genome_sites.py", "bin/inverted_repeats.py",
                         "bin/module_evidence.py", "R/module_cluster.R", "bin/motif_best_p.py"],
         ["work/scan/", "work/known/", "work/motifs/module_evidence*", "work/motifs/family_module*",
          "work/motifs/dropped_low_information.tsv", "work/motifs/family_best_p.tsv",
          "work/motifs/reps_vs_repeat_consensus.tsv"]),
    6:  ("repeat enrichment", ["steps/06_repeat_enrichment.sh"], ["work/repeats/"]),
    7:  ("reads in repeats", ["steps/07_reads_in_repeats.sh"], ["work/reads/"]),
    8:  ("regions", ["steps/08_regions.sh"], ["work/regions/"]),
    9:  ("sample overview, Q1 motifs", ["steps/09_peak_info.sh", "R/05_peaks.R", "R/06_contigs.R", "R/10_motifs.R"],
         ["work/contigs/"]),
    10: ("Q2 repeats", ["R/20_repeats.R"], []),
    11: ("Q3 known motifs", ["R/30_known_motifs.R", "R/31_known_tf_terms.R"], ["work/tf_terms/"]),
    12: ("DNA physical properties", ["steps/12_dna_physics.sh", "bin/dna_physics_sites.py", "bin/dna_physics_test.py",
                                     "R/dna_physics_features.R", "R/80_dna_physics.R"],
         ["work/dna_physics/"]),
    13: ("Q4 regions", ["R/40_regions.R"], []),
    14: ("Q5 metadata", ["R/50_metadata.R"], []),
    15: ("QC computations", ["steps/15_qc.sh", "bin/qc_mappability.py"], ["work/qc/"]),
    16: ("QC analysis", ["R/60_qc.R"], []),
    17: ("bin table", ["steps/17_bin_table.sh", "bin/bin_table.py", "bin/genome_fimo.sh", "R/16_drift_check.R",
                      "R/tune_bins.R"],
         ["work/bins/"]),
    18: ("binding models: design", ["R/65_design.R", "R/66_term_coverage.R"],
         ["work/models/design_matrix.tsv", "work/models/estimable_terms.tsv", "work/models/term_coverage.tsv",
          "work/models/gate_report/"]),
    19: ("binding models: Level 1", ["steps/19_level1.sh", "R/70_level1.R"],
         ["work/models/level1/", "work/models/level1_tasks.tsv"]),
    20: ("binding models: Levels 2-3", ["R/72_levels23.R"], []),
    21: ("binding models: similarity", ["R/74_similarity.R"], []),
    22: ("extra figures", ["steps/22_extra_plots.sh", "R/plot_pies.R", "R/plot_chrom_coverage.R"], ["work/coverage/"]),
    ## figures/figure_notes.tsv is appended to by every R step (R/utils.R fig_note, which replaces the row of
    ## the figure it is called for) and read by the report, so a note left behind by a cleaned step is overwritten
    ## on the rerun and never reaches the report; it is removed here with the report itself.
    23: ("report", ["bin/build_report.py"], ["report/", "figures/figure_notes.tsv"]),
}
# Outputs that more than one step's sources mention, because later steps read them: the step that writes them.
OWNER = {"xstreme_motifs": 2, "xstreme_run_info": 2, "xstreme_sea": 2}
# Kept unless --include-cache: (step, pattern, what it is)
CACHES = [(5, "work/bins/fimo/", "genome-wide FIMO sites per family representative"),
          (17, "work/bins/fimo/", "genome-wide FIMO sites per family representative"),
          (15, "work/qc/mappability_k*.bedgraph*", "the GenMap per-base mappability track")]


def read_sources(step):
    out = []
    for rel in STEPS[step][1]:
        p = os.path.join(ROOT, rel)
        if not os.path.isfile(p):
            raise SystemExit(f"[clean] {rel} is listed for step {step} but does not exist (update STEPS)")
        with open(p, encoding="utf-8") as fh:
            out.append(fh.read())
    return "\n".join(out)


def outputs_of(step):
    """(tables, figures) written by the step's own sources."""
    code = read_sources(step)
    t = set(TABLE_RX.findall(code)) | set(XSTREME_RX.findall(code))
    f = set(FIG_RX.findall(code))
    drop = {n for n in t | f if OWNER.get(n, step) != step}      # mentioned here but written by another step
    return t - drop, f - drop


def check():
    """Every table and figure the code writes is claimed by exactly one step, and no step claims a phantom."""
    import collections
    owners = collections.defaultdict(list)
    for st in STEPS:
        t, f = outputs_of(st)
        for name in t | f:
            owners[name].append(st)
    everything = []
    for pat in ("R/*.R", "bin/*.py", "bin/*.sh", "steps/*.sh"):
        for p in sorted(glob.glob(os.path.join(ROOT, pat))):
            if os.path.basename(p) in ("check_names.py", "clean_outputs.py"):
                continue
            with open(p, encoding="utf-8") as fh:
                everything.append(fh.read())
    everything = "\n".join(everything)
    written = set(TABLE_RX.findall(everything)) | set(FIG_RX.findall(everything)) | set(XSTREME_RX.findall(everything))
    bad = []
    for name in sorted(written - set(owners)):
        bad.append(f"written by the code but by no step listed here: {name}")
    for name, st in sorted(OWNER.items()):
        if name not in written:
            bad.append(f"OWNER names an output the code never writes: {name}")
        elif owners.get(name) != [st]:
            bad.append(f"OWNER says step {st} writes {name}, but the step sources give {owners.get(name)}")
    for name, sts in sorted(owners.items()):
        if len(sts) > 1:
            bad.append(f"claimed by more than one step ({', '.join(map(str, sts))}): {name}")
    for st, (_, _, paths) in sorted(STEPS.items()):
        for p in paths:
            if p.startswith(("/", "..")) or ".." in p.split("/"):
                bad.append(f"step {st}: path escapes outdir: {p}")
    if bad:
        print("[clean] --check found problems:", file=sys.stderr)
        for b in bad:
            print("  " + b, file=sys.stderr)
        return 1
    print(f"[clean] --check: {len(STEPS)} steps, {len(written)} tables and figures, each claimed once; no problems")
    return 0


def parse_steps(spec):
    want = set()
    for part in spec.split(","):
        part = part.strip()
        if not part:
            continue
        if "-" in part.lstrip("-"):
            a, b = part.split("-", 1)
            want |= set(range(int(a), int(b) + 1))
        else:
            want.add(int(part))
    bad = sorted(want - set(STEPS))
    if bad:
        raise SystemExit(f"[clean] no such step: {', '.join(map(str, bad))} (steps are 0-{max(STEPS)})")
    return sorted(want)


def size_of(path):
    if os.path.islink(path) or os.path.isfile(path):
        try:
            return os.path.getsize(path), 1
        except OSError:
            return 0, 1
    n = b = 0
    for root, _, files in os.walk(path):
        for f in files:
            p = os.path.join(root, f)
            try:
                b += os.path.getsize(p)
            except OSError:
                pass
            n += 1
    return b, n


def expand_excluding(path, keeps):
    """path, or its children with any kept subtree left out.

    A step's path list can name a directory that contains a cache meant to survive (work/bins/ holds
    work/bins/fimo/), so such a directory is replaced by its children, recursing only along the branches that
    lead to a kept path."""
    path = path.rstrip(os.sep)
    if path in keeps:
        return []
    if not any(k.startswith(path + os.sep) for k in keeps):
        return [path]
    out = []
    for child in sorted(glob.glob(os.path.join(path, "*"))):
        out += expand_excluding(child, keeps)
    return out


def human(n):
    for u in ("B", "KB", "MB", "GB", "TB"):
        if n < 1024 or u == "TB":
            return f"{n:.0f} {u}" if u == "B" else f"{n:.1f} {u}"
        n /= 1024.0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("config", nargs="?", help="the pipeline config (its outdir is the only place touched)")
    ap.add_argument("--steps", help="steps to clean, e.g. 5-9,17-21")
    ap.add_argument("--all", action="store_true", help="every step")
    ap.add_argument("--downstream", action="store_true",
                    help="also clean every step after the highest one given (their results are stale too)")
    ap.add_argument("--include-cache", action="store_true", help="also delete the FIMO and GenMap caches")
    ap.add_argument("--logs", action="store_true", help="also delete the step logs under <outdir>/logs/")
    ap.add_argument("--yes", action="store_true", help="actually delete; without it nothing is removed")
    ap.add_argument("--check", action="store_true", help="only check this script against the code, then exit")
    a = ap.parse_args()
    if a.check and not (a.steps or a.all):
        return check()
    if not a.config:
        ap.error("CONFIG is required (or use --check on its own)")
    if bool(a.steps) == bool(a.all):
        ap.error("give either --steps or --all")

    import yaml
    if not os.path.isfile(a.config):
        raise SystemExit(f"[clean] no such file: {a.config}")
    with open(a.config) as fh:
        text = fh.read()
    ## the manifest is the other file on the command line of every step, and it is a TSV: name it rather than
    ## letting the YAML parser report a stray tab from somewhere in the middle of it
    first = text.split("\n", 1)[0]
    if a.config.endswith((".tsv", ".csv")) or ("\t" in first and "sample_id" in first):
        raise SystemExit(f"[clean] {a.config} looks like the manifest (one row per sample), not the config.\n"
                         f"        Pass the config that names outdir, the same one run_all.sh takes, "
                         f"e.g. config/<run>.yaml")
    try:
        cfg = yaml.safe_load(text) or {}
    except yaml.YAMLError as e:
        raise SystemExit(f"[clean] {a.config} is not valid YAML: {str(e).splitlines()[0]}")
    if not isinstance(cfg, dict):
        raise SystemExit(f"[clean] {a.config} does not contain a YAML mapping of settings; "
                         f"pass the config that names outdir")
    if "outdir" not in cfg:
        raise SystemExit(f"[clean] {a.config} has no 'outdir' setting, so there is nothing to clean; "
                         f"is this the config that run_all.sh takes?")
    ## exactly as bin/00_setup.py resolves it: a relative outdir is relative to the current directory, not to the
    ## config file, so this must be run from the same directory as run_all.sh was
    out = os.path.realpath(os.path.abspath(cfg.get("outdir", "crossrun_out")))
    if not os.path.isdir(out):
        raise SystemExit(f"[clean] outdir does not exist: {out}\n"
                         f"        outdir is '{cfg.get('outdir', 'crossrun_out')}' in {a.config}, and a relative one "
                         f"resolves against the current directory ({os.getcwd()}),\n"
                         f"        as it does for run_all.sh: run this from the directory you launch the pipeline from.")
    ## never a code checkout, the home directory or a filesystem root: a wrong outdir must fail, not wipe
    if out == os.path.realpath(ROOT) or os.path.exists(os.path.join(out, "run_all.sh")) or os.path.isdir(os.path.join(out, ".git")):
        raise SystemExit(f"[clean] outdir looks like a code checkout ({out}): refusing")
    if out in (os.path.realpath(os.path.expanduser("~")), os.sep) or out.count(os.sep) < 2:
        raise SystemExit(f"[clean] refusing to clean {out}")

    steps = sorted(STEPS) if a.all else parse_steps(a.steps)
    if a.downstream and steps:
        steps = sorted(set(steps) | set(range(max(steps), max(STEPS) + 1)))

    ## the caches to survive this run, resolved to the paths that exist
    keeps, kept = set(), []
    if not a.include_cache:
        for st, pat, what in CACHES:
            if st not in steps:
                continue
            hits = [q.rstrip(os.sep) for q in glob.glob(os.path.join(out, pat)) or
                    ([os.path.join(out, pat.rstrip("/"))] if os.path.exists(os.path.join(out, pat.rstrip("/"))) else [])]
            if hits:
                keeps |= set(hits)
                kept.append((st, pat, what))

    plan = []        # (step, path, bytes, files)
    for st in steps:
        name, _, paths = STEPS[st]
        tabs, figs = outputs_of(st)
        pats = list(paths)
        pats += [f"tables/{t}.tsv" for t in sorted(tabs)]
        for f in sorted(figs):
            pats.append(f"figures/{f}_*")
        for pat in pats:
            for hit in sorted(glob.glob(os.path.join(out, pat)) or
                              ([os.path.join(out, pat.rstrip("/"))] if os.path.exists(os.path.join(out, pat.rstrip("/"))) else [])):
                for p in expand_excluding(hit, keeps):
                    rp = os.path.realpath(p)
                    if rp != out and not rp.startswith(out + os.sep):
                        raise SystemExit(f"[clean] {p} resolves outside outdir ({rp}); refusing")
                    b, n = size_of(p)
                    plan.append((st, p, b, n))
    if a.logs:
        for p in sorted(glob.glob(os.path.join(out, "logs", "*"))):
            b, n = size_of(p)
            plan.append((-1, p, b, n))

    # The FIMO cache is shared by steps 5 and 17: list it once.
    seen, uniq = set(), []
    for row in plan:
        if row[1] in seen:
            continue
        seen.add(row[1])
        uniq.append(row)
    plan = uniq

    print(f"[clean] outdir: {out}")
    print(f"[clean] steps: {', '.join(str(s) for s in steps)}")
    cur = None
    for st, p, b, n in plan:
        if st != cur:
            cur = st
            print(f"\n  step {st} ({STEPS[st][0] if st >= 0 else 'step logs'}):" if st >= 0 else "\n  step logs:")
        print(f"    {os.path.relpath(p, out)}{'/' if os.path.isdir(p) else ''}   {n} file(s), {human(b)}")
    for st, pat, what in sorted(set(kept)):
        print(f"\n  kept (step {st}, --include-cache to delete it too): {pat}   {what}")
    tb = sum(r[2] for r in plan)
    tn = sum(r[3] for r in plan)
    print(f"\n[clean] {len(plan)} path(s), {tn} file(s), {human(tb)}")
    if not plan:
        return 0
    if not a.yes:
        print("[clean] dry run: nothing deleted. Add --yes to delete these paths.")
        return 0

    stamp = datetime.datetime.now().strftime("%Y%m%d-%H%M%S")
    os.makedirs(os.path.join(out, "logs"), exist_ok=True)
    logf = os.path.join(out, "logs", f"clean_outputs_{stamp}.log")
    k = 2
    while os.path.exists(logf):                      # two runs in the same second must not overwrite each other
        logf = os.path.join(out, "logs", f"clean_outputs_{stamp}_{k}.log")
        k += 1
    with open(logf, "w") as lg:
        lg.write(f"# {datetime.datetime.now().isoformat(timespec='seconds')} clean_outputs.py\n")
        lg.write(f"# config: {os.path.abspath(a.config)}\n# outdir: {out}\n")
        lg.write(f"# steps: {','.join(str(s) for s in steps)}  include_cache={a.include_cache} logs={a.logs}\n")
        for st, p, b, n in plan:
            rel = os.path.relpath(p, out)
            if os.path.isdir(p) and not os.path.islink(p):
                shutil.rmtree(p)
            else:
                os.remove(p)
            lg.write(f"{st}\t{rel}\t{n}\t{b}\n")
        lg.write(f"# removed {len(plan)} path(s), {tn} file(s), {tb} bytes\n")
    print(f"[clean] deleted {len(plan)} path(s); log: {logf}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
