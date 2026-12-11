#!/usr/bin/env python3
"""Static check of output names against report/data_dictionary.tsv and report/figures.yaml.

Scans R/, bin/ and steps/ for the tables and figures the pipeline writes and fails (exit 1) when:
  - a written table has no '_table_' row in the data dictionary,
  - a dictionary table is never written (stale entry),
  - a table or figure name does not follow the section numbering (tableNN<letter>_..., figNN<letter>_...),
    apart from the known-motif tables (table04_*) and the xstreme_* intermediates,
  - a figure id in figures.yaml has no writer in the code, or a written figure id is missing from figures.yaml,
  - a figure id in a report section does not carry that section's number.
Usage: python3 bin/check_names.py [bundle_dir]
"""
import csv
import glob
import os
import re
import sys

import yaml

ROOT = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(__file__), ".."))
TABLE_RX = re.compile(r"""["'](table\d\d[a-z]?_[A-Za-z0-9_]+)["']""")
XSTREME_RX = re.compile(r"\b(xstreme_(?:motifs|run_info|sea))\.tsv")   # intermediates written by step 2
FIG_RX = re.compile(r"""["'](fig\d\d[a-z]?)_""")
NEW_TABLE = re.compile(r"table\d\d[a-z]_[a-z0-9_]+|table04[b-f]?_[a-z0-9_]+|xstreme_[a-z_]+")
# names the code deletes on purpose (retired outputs) rather than writes
RETIRED = {"table06_metadata_effects", "table06b_confounding", "table06b_covariate_associations",
           "table06c_timecourse_trends", "table06d_timecourse_series_differences",
           "table07_motif_detection_vs_metadata", "table07b_permanova"}

code = []
for pat in ("R/*.R", "bin/*.py", "bin/*.sh", "steps/*.sh"):
    for f in sorted(glob.glob(os.path.join(ROOT, pat))):
        if os.path.basename(f) == "check_names.py":
            continue
        with open(f, encoding="utf-8") as fh:
            code.append(fh.read())
code = "\n".join(code)

written = (set(TABLE_RX.findall(code)) | set(XSTREME_RX.findall(code))) - RETIRED
figs = set(FIG_RX.findall(code))
with open(os.path.join(ROOT, "report", "data_dictionary.tsv"), encoding="utf-8") as fh:
    rows = list(csv.DictReader(fh, delimiter="\t"))
described = {r["table"] for r in rows if r["column"] == "_table_"}
in_dict = {r["table"] for r in rows if r["table"] != "*"}
with open(os.path.join(ROOT, "report", "figures.yaml"), encoding="utf-8") as fh:
    spec = yaml.safe_load(fh)

errors = []
errors += [f"table written but no _table_ row in the data dictionary: {t}" for t in sorted(written - described)]
errors += [f"dictionary table never written by the code: {t}" for t in sorted(in_dict - written)]
errors += [f"table name does not follow the section numbering: {t}" for t in sorted(written) if not NEW_TABLE.fullmatch(t)]
errors += [f"figure id not of the form figNN<letter>: {f}" for f in sorted(figs) if not re.fullmatch(r"fig\d\d[a-z]", f)
           and f not in ("fig14", "fig15")]        # fig14/fig15: retired, only deleted by R/50_metadata.R
yaml_ids = set(spec["figures"])
errors += [f"figure id written but not in figures.yaml: {f}" for f in sorted(figs - yaml_ids - {"fig14", "fig15"})]
errors += [f"figures.yaml id with no writer in the code: {f}" for f in sorted(yaml_ids - figs)]
for n, sec in enumerate(spec["sections"], 1):
    for f in sec["figures"]:
        if int(f[3:5]) != n:
            errors.append(f"figure {f} is listed in report section {n} ('{sec['title']}')")

for e in errors:
    print("[check_names] " + e, file=sys.stderr)
print(f"[check_names] {len(written)} tables, {len(figs)} figure ids checked; {len(errors)} problems", file=sys.stderr)
sys.exit(1 if errors else 0)
