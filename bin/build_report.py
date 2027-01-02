#!/usr/bin/env python3
"""
Assemble every figure into one self-contained HTML report (images embedded; no tables), with a short
description before each figure (meaning, axes, abbreviations) and, at the end, a data dictionary for
every column of every table the bundle wrote. Print to PDF from a browser for a paginated document.

Usage: build_report.py config.yaml        ->  <outdir>/report/crossrun_report.html
"""
import base64
import csv
import datetime
import glob
import html
import os
import re
import sys

import yaml

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
esc = html.escape


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def header(path):
    with open(path) as fh:
        return fh.readline().rstrip("\n\r").split("\t")


def run_record_html(path):
    """Which code made this output: the commit of the latest run_all.sh invocation (logs/run_info.tsv, one row per
    invocation), plus every other commit that earlier invocations into this output folder used, with their steps."""
    if not os.path.exists(path):
        return ("<p class='meta'>Pipeline commit: not recorded (logs/run_info.tsv is missing; it is written by "
                "run_all.sh from December 2026 on).</p>")
    rows = read_tsv(path)
    if not rows:
        return "<p class='meta'>Pipeline commit: not recorded (logs/run_info.tsv is empty).</p>"

    def desc(r):
        d = r["uncommitted_changes"]
        dirty = "" if d == "0" else (" + uncommitted changes" if d == "NA" else f" + {d} modified files not committed")
        return f"{r['commit'][:12]} ({r['branch']}){dirty}"

    last = rows[-1]
    html = f"<p class='meta'>Pipeline commit {esc(desc(last))}, run started {esc(last['started'])}."
    others = []
    for r in rows[:-1]:
        if desc(r) != desc(last):
            others.append(f"{desc(r)} for steps {r['first_step']}-{r['last_step']} on {r['started'][:10]}")
    if others:
        seen = list(dict.fromkeys(others))
        html += (" Earlier runs into this output folder used other code: " + esc("; ".join(seen[-5:]))
                 + (f" (and {len(seen) - 5} more, see logs/run_info.tsv)" if len(seen) > 5 else "")
                 + ". Cached results from those runs may still be in use.")
    return html + "</p>"


def fig_number(prefix):
    """Report number from a figure prefix: figNN<letter> -> 'N<letter>' (fig03d -> '3d')."""
    m = re.fullmatch(r"fig(\d{2})([a-z])", prefix)
    if not m:
        raise SystemExit(f"[report] figure id '{prefix}' in report/figures.yaml is not figNN<letter>")
    return f"{int(m.group(1))}{m.group(2)}"


def subcaption(prefix, stem, cfg):
    """Readable sub-figure caption from the file name."""
    rest = stem[len(prefix):].strip("_")
    if prefix in ("fig03a", "fig03d"):
        return "Centromeric/satellite (CenSat) classes" if "censat" in rest else "RepeatMasker classes"
    if prefix == "fig06c":
        return "Samples grouped by '%s'" % rest.replace("upset_", "", 1)
    if prefix == "fig06h":
        return "Samples grouped by '%s'" % rest.replace("consensus_upset_", "", 1)
    if prefix == "fig08c":
        return "Sample: %s" % rest.replace("insert_", "", 1)
    return ""


CSS = """
body { font-family: -apple-system, 'Segoe UI', Helvetica, Arial, sans-serif; color: #1f1f1d; max-width: 1150px;
       margin: 0 auto; padding: 24px 32px; line-height: 1.5; font-size: 14px; }
h1 { font-size: 26px; margin-bottom: 4px; } h2 { font-size: 20px; border-bottom: 2px solid #2a78d6; padding-bottom: 4px; margin-top: 40px; }
h3 { font-size: 16px; margin: 26px 0 6px; } h4 { font-size: 14px; margin: 18px 0 4px; color: #444; }
.meta { color: #555; } .note { background: #f3f7fc; border-left: 3px solid #2a78d6; padding: 6px 10px; margin: 8px 0; }
.empty { background: #fbf6ec; border-left: 3px solid #eda100; padding: 6px 10px; margin: 8px 0; }
figure { margin: 10px 0 20px; } figure img { max-width: 100%; height: auto; border: 1px solid #e3e2dc; }
figcaption { font-size: 13px; color: #555; margin-top: 4px; }
ul.axes { margin: 4px 0 8px 18px; padding: 0; } ul.axes li { margin: 2px 0; }
dl.abbr { display: grid; grid-template-columns: max-content 1fr; gap: 2px 14px; margin: 4px 0 8px; }
dl.abbr dt { font-weight: 600; } dl.abbr dd { margin: 0; }
table.dict { border-collapse: collapse; width: 100%; font-size: 12.5px; margin: 6px 0 18px; }
table.dict th, table.dict td { border: 1px solid #dddcd5; padding: 4px 8px; text-align: left; vertical-align: top; }
table.dict th { background: #f0efec; } table.dict td.col { font-family: Menlo, Consolas, monospace; white-space: nowrap; }
.toc a { text-decoration: none; color: #2a78d6; } .toc li { margin: 2px 0; }
.block { break-inside: avoid; }
@media print { body { max-width: none; padding: 0 10mm; font-size: 11px; }
  .figblock { break-before: page; } h2 { break-before: page; } figure img { max-height: 235mm; object-fit: contain; }
  .dictblock { break-inside: avoid; } }
"""


QC_ANALYSES = [
    ("discovery", "motif discovery (step 02), so also the Tomtom families of step 04"),
    ("family_cooccupancy", "the co-occupancy merge of step 04 (only with family_cooccupancy_mode: merge)"),
    ("module_clustering", "the evidence that groups motif families into modules (step 05)"),
    ("enrichment", "repeat and CenSat enrichment (step 06), so also its tables and figures in sections 3 and 7"),
    ("regions", "the consensus regions every sample is scored against (step 08), so also section 6"),
    ("dna_physics", "DNA physical properties (step 12), section 5"),
    ("qc_metrics", "the QC metrics themselves (step 15), section 8"),
    ("binding_models", "the binding models (step 18's design, so the Level 1-3 fits), section 9"),
    ("similarity_inference", "the PERMANOVA and ICC of the similarity analysis (the heatmap keeps every sample)"),
]
QC_KEPT = [
    "the motif scans and motif-site prevalence of step 05: a failed sample still reports where motif sites are",
    "the sample overview of section 1, where the failures are meant to be visible (marked 'QC fail')",
    "the known-motif enrichment of section 4 (marked 'QC fail'), which is a per-sample report",
    "the similarity heatmap of section 9, where an outlying sample is informative",
]


def qc_section_html(samples, cfg):
    """Sample QC: the criteria for this run, which samples failed, and what each analysis did with them."""
    if not samples or "qc_pass" not in samples[0]:
        return ""
    fail = [s["sample_id"] for s in samples if (s.get("qc_pass") or "").lower() == "fail"]
    crit = " ".join(str(cfg.get("qc_criteria") or "").split())
    qx = cfg.get("qc_exclude") or {}
    out = [f"<h2 id='sampleqc'>Sample QC</h2><p>{len(samples) - len(fail)} of {len(samples)} samples passed QC"
           + (f"; {len(fail)} failed: " + ", ".join(f"<code>{esc(i)}</code>" for i in sorted(fail)) if fail
              else " and none failed") + ".</p>"]
    if crit:
        out.append(f"<div class='note'><b>How pass and fail were decided.</b> {esc(crit)}</div>")
    if fail:
        ex = [d for a, d in QC_ANALYSES if qx.get(a, True)]
        inc = [d for a, d in QC_ANALYSES if not qx.get(a, True)]
        out.append("<p>The failed samples were left out of:</p><ul>"
                   + "".join(f"<li>{esc(d)}</li>" for d in ex) + "</ul>")
        if inc:
            out.append("<p>They were <b>kept</b> in these, which config <code>qc_exclude</code> switched off:</p><ul>"
                       + "".join(f"<li>{esc(d)}</li>" for d in inc) + "</ul>")
        out.append("<p>They were kept, by design, in:</p><ul>"
                   + "".join(f"<li>{esc(d)}</li>" for d in QC_KEPT) + "</ul>")
        out.append("<p>Every step that excluded them logged how many samples it used and which it left out; "
                   "<code>tables/table09a_design_samples.tsv</code> records the reason per sample for the binding "
                   "models, and <code>tables/table01a_peak_summary.tsv</code> carries the flag for every sample.</p>")
    return "".join(out)


def main():
    cfg_path = sys.argv[1]
    cfg = yaml.safe_load(open(cfg_path))
    out = os.path.abspath(cfg.get("outdir", "crossrun_out"))
    figdir, tabdir, work = os.path.join(out, "figures"), os.path.join(out, "tables"), os.path.join(out, "work")
    spec = yaml.safe_load(open(os.path.join(ROOT, "report", "figures.yaml")))
    dictionary = read_tsv(os.path.join(ROOT, "report", "data_dictionary.tsv"))
    notes = {}
    nf = os.path.join(figdir, "figure_notes.tsv")
    if os.path.exists(nf):
        for r in read_tsv(nf):
            notes[r["figure"]] = r["note"]
    samples = read_tsv(os.path.join(work, "samples.tsv"))
    sample_ids = {s["sample_id"] for s in samples}
    path_cols = {"results_dir", "pipeline_id", "peaks_file", "homer_file", "frip_file", "xstreme_dir", "bam_file",
                 "flagstat_file", "feature_annot_dir", "control_bam", "peak_format", "aligner_resolved",
                 "peak_type_resolved", "aligner", "peak_type"}
    meta_cols = [c for c in (samples[0].keys() if samples else []) if c not in path_cols and c != "sample_id"]

    parts = []
    now = datetime.datetime.now().strftime("%Y-%m-%d %H:%M")
    rep = cfg.get("repeats", {}) or {}
    dbs = ", ".join(os.path.basename(d) for d in (cfg.get("known_motif_dbs") or [])) or "none"
    parts.append(f"<h1>ChIP-seq cross-run summary</h1><p class='meta'>Generated {esc(now)} &middot; "
                 f"{len(sample_ids)} samples &middot; genome {esc(str(cfg.get('genome_build', '')))}</p>")
    parts.append(run_record_html(os.path.join(out, "logs", "run_info.tsv")))
    parts.append("<div class='note'><b>Settings.</b> "
                 f"Repeat enrichment null model: {esc(str(rep.get('null_model', 'uniform')))}, "
                 f"{esc(str(rep.get('n_shuffles', '')))} shuffles, overlap rule '{esc(str(rep.get('overlap_rule', 'midpoint')))}'. "
                 f"Known-motif databases: {esc(dbs)}. Binding-model bin size: "
                 f"{esc(str((cfg.get('bins') or {}).get('size') or (cfg.get('bins') or {}).get('tuning_record') or 'not set'))}. Figures and tables are numbered by report section (Figure 3d and table03d_* belong to section 3), matching the file names; optional figures that were not "
                 "produced in this run are skipped. Tables are not included here; see the <code>tables/</code> folder and the "
                 "data dictionary at the end.</div>")

    parts.append(qc_section_html(samples, cfg))

    # ---------------- figures ----------------
    toc, body, fig_no, n_figs = [], [], 0, 0
    for sec in spec["sections"]:
        sec_parts = []
        for prefix in sec["figures"]:
            f = spec["figures"][prefix]
            files = sorted(p for p in glob.glob(os.path.join(figdir, prefix + "_*.png")))
            summary = notes.get(prefix + "__summary") or next((v for k, v in notes.items() if k.startswith(prefix + "_") and k.endswith("__summary")), None)
            if not files and not summary:
                continue
            # numbering matches the file names: fig03d_* = Figure 3d (report section 3, fourth figure)
            fig_no = fig_number(prefix)
            n_figs += 1
            anchor = f"fig{fig_no}"
            toc.append(f"<li><a href='#{anchor}'>Figure {fig_no}. {esc(f['title'])}</a></li>")
            b = [f"<div class='figblock' id='{anchor}'><h3>Figure {fig_no}. {esc(f['title'])}</h3>",
                 f"<p>{esc(' '.join(f['meaning'].split()))}</p>",
                 "<h4>How to read it</h4><ul class='axes'>" + "".join(f"<li>{esc(a)}</li>" for a in f.get("axes", [])) + "</ul>"]
            if f.get("abbreviations"):
                b.append("<h4>Abbreviations</h4><dl class='abbr'>" +
                         "".join(f"<dt>{esc(str(k))}</dt><dd>{esc(str(v))}</dd>" for k, v in f["abbreviations"].items()) + "</dl>")
            if summary:
                b.append(f"<div class='empty'>{esc(summary)}</div>")
            for i, p in enumerate(files):
                stem = os.path.splitext(os.path.basename(p))[0]
                sub = subcaption(prefix, stem, cfg)
                label = f"Figure {fig_no}{('.' + str(i + 1)) if len(files) > 1 else ''}"
                note = notes.get(stem, "")
                with open(p, "rb") as fh:
                    data = base64.b64encode(fh.read()).decode()
                b.append("<figure class='block'>"
                         + (f"<h4>{label}. {esc(sub)}</h4>" if sub else "")
                         + (f"<div class='note'>{esc(note)}</div>" if note else "")
                         + f"<img alt='{esc(label)}' src='data:image/png;base64,{data}'>"
                         + f"<figcaption>{label}{(' - ' + esc(sub)) if sub else ''}. File: figures/{esc(stem)}.pdf</figcaption></figure>")
            b.append("</div>")
            sec_parts.append("".join(b))
        if sec_parts:
            body.append(f"<h2>{int(sec['figures'][0][3:5])}. {esc(sec['title'])}</h2>" + "".join(sec_parts))

    # ---------------- data dictionary ----------------
    exact, generic, regex, sample_desc, table_desc = {}, {}, [], {}, {}
    for r in dictionary:
        t, c, d = r["table"], r["column"], r["description"]
        if c == "_table_":
            table_desc[t] = d
        elif c == "@sample":
            sample_desc[t] = d
        elif c == "@meta":
            generic["@meta"] = d
        elif c.startswith("re:"):
            regex.append((t, re.compile(c[3:]), d))
        elif t == "*":
            generic[c] = d
        else:
            exact[(t, c)] = d

    def describe(t, c):
        if (t, c) in exact:
            return exact[(t, c)]
        for rt, rx, d in regex:
            if rt in (t, "*"):
                m = rx.match(c)
                if m:
                    return d.replace("{1}", m.group(1) if m.groups() else c)
        if c in sample_ids and t in sample_desc:
            return f"{sample_desc[t]} (sample {c})"
        if c in generic:
            return generic[c]
        if c in meta_cols:
            return generic["@meta"].replace("{col}", c)
        return None

    missing = []
    dict_parts = ["<h2 id='dictionary'>Data dictionary</h2><p>Every column of every table written to "
                  "<code>tables/</code>. Wide matrices with one column per sample are described once for all sample columns.</p>"]
    for path in sorted(glob.glob(os.path.join(tabdir, "*.tsv"))):
        t = os.path.splitext(os.path.basename(path))[0]
        cols = header(path)
        rows_html, sample_cols_done = [], False
        for c in cols:
            if c in sample_ids and t in sample_desc:
                if sample_cols_done:
                    continue
                sample_cols_done = True
                n = sum(1 for x in cols if x in sample_ids)
                rows_html.append(f"<tr><td class='col'>&lt;sample_id&gt; ({n} columns)</td><td>{esc(sample_desc[t])}</td></tr>")
                continue
            d = describe(t, c)
            if d is None:
                missing.append(f"{t}.{c}")
                d = "(not documented)"
            rows_html.append(f"<tr><td class='col'>{esc(c)}</td><td>{esc(d)}</td></tr>")
        dict_parts.append(f"<div class='dictblock'><h3>{esc(t)}.tsv</h3><p>{esc(table_desc.get(t, ''))}</p>"
                          "<table class='dict'><tr><th>Column</th><th>Description</th></tr>" + "".join(rows_html) + "</table></div>")
    toc.append("<li><a href='#dictionary'>Data dictionary</a></li>")

    parts.append("<h2 style='break-before: avoid'>Contents</h2><ol class='toc' style='list-style:none;padding-left:0'>" + "".join(toc) + "</ol>")
    parts += body + dict_parts
    os.makedirs(os.path.join(out, "report"), exist_ok=True)
    dest = os.path.join(out, "report", "crossrun_report.html")
    with open(dest, "w") as fh:
        fh.write("<!DOCTYPE html><html lang='en'><head><meta charset='utf-8'>"
                 "<meta name='viewport' content='width=device-width, initial-scale=1'>"
                 f"<title>ChIP-seq cross-run summary</title><style>{CSS}</style></head><body>"
                 + "".join(parts) + "</body></html>")
    if missing:
        print(f"[report] WARNING: {len(missing)} table columns lack a dictionary entry: {', '.join(missing[:10])}", file=sys.stderr)
    print(f"[report] {n_figs} figures, {len(glob.glob(os.path.join(tabdir, '*.tsv')))} tables documented -> {dest}", file=sys.stderr)


if __name__ == "__main__":
    main()
