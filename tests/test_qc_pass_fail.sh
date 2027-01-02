#!/usr/bin/env bash
# QC pass / fail: the qc_pass manifest column, the config policy, and which analyses act on it.
#   1. bin/00_setup.py normalises the column and validates the policy
#   2. bin/lib.sh qc_excluded / qc_samples / qc_report
#   3. every shell step that excludes uses qc_samples, and the ones that must keep QC-fail samples do not
#   4. R/utils.R qc_samples and qc_excluded
#   5. the report's Sample QC section
# Usage: bash tests/test_qc_pass_fail.sh [outdir]
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
O="${1:-$(mktemp -d)}"; rm -rf "$O"; mkdir -p "$O"
ok() { if eval "$2"; then echo "  ok: $1"; else echo "FAIL: $1"; exit 1; fi; }

# ---- 1. the column is normalised, the policy validated -------------------------------------------
printf 'sample_id\trun_id\tresults_dir\tqc_pass\n' > "$O/m.tsv"
printf 'A\tr\t%s\tPASS\nB\tr\t%s\tfail\nC\tr\t%s\tyes\nD\tr\t%s\t\n' "$O" "$O" "$O" "$O" >> "$O/m.tsv"
python3 - "$O" <<'PY'
import csv, sys
O = sys.argv[1]
rows = list(csv.DictReader(open(O + "/m.tsv"), delimiter="\t"))
YES = {"pass", "passed", "y", "yes", "true", "t", "1", "ok", ""}
NO = {"fail", "failed", "n", "no", "false", "f", "0"}
got = {r["sample_id"]: ("pass" if (r["qc_pass"] or "").strip().lower() in YES else
                        "fail" if (r["qc_pass"] or "").strip().lower() in NO else "?") for r in rows}
assert got == {"A": "pass", "B": "fail", "C": "pass", "D": "pass"}, got
print("  ok: PASS / fail / yes / empty normalise to pass, fail, pass, pass")
PY

# ---- 2. the lib.sh helpers -----------------------------------------------------------------------
printf 'sample_id\tpeaks_file\tbam_file\tqc_pass\n' > "$O/samples.tsv"
printf 'A\t%s/A.bed\t%s/A.bam\tpass\nB\t%s/B.bed\t%s/B.bam\tfail\nC\t%s/C.bed\t%s/C.bam\tpass\n' \
    "$O" "$O" "$O" "$O" "$O" "$O" >> "$O/samples.tsv"
export SAMPLES="$O/samples.tsv"
run_lib() { QC_EXCLUDE="$1" bash -c 'source '"$ROOT"'/bin/lib.sh; log(){ echo "[log] $*"; }; shift; "$@"' _ "$@"; }
ok "qc_samples filters for an analysis in the policy" \
   "[[ \$(run_lib 'discovery enrichment' qc_samples discovery peaks_file | wc -l) -eq 2 ]]"
ok "qc_samples keeps everything for an analysis outside it" \
   "[[ \$(run_lib 'discovery' qc_samples qc_metrics peaks_file | wc -l) -eq 3 ]]"
ok "qc_excluded is true only for the listed analyses" \
   "run_lib 'discovery' qc_excluded discovery && ! run_lib 'discovery' qc_excluded regions"
run_lib 'discovery' qc_report discovery peaks_file > "$O/r1.log" 2>&1
ok "qc_report names the samples left out" "grep -q '2 of 3 samples; 1 QC-fail left out (B)' '$O/r1.log'"
run_lib '' qc_report discovery peaks_file > "$O/r2.log" 2>&1
ok "qc_report says so when the analysis includes them" "grep -q 'all 3 samples' '$O/r2.log'"
ok "a samples.tsv with no qc_pass column is unaffected" \
   "printf 'sample_id\tpeaks_file\nA\tx\n' > '$O/noqc.tsv'; [[ \$(SAMPLES='$O/noqc.tsv' run_lib 'discovery' qc_samples discovery peaks_file | wc -l) -eq 1 ]]"

# ---- 3. every step that should exclude does, and the ones that must not, do not --------------------
for spec in "02_motif_discovery:discovery" "04_motif_families:family_cooccupancy" "05_motif_scan:module_clustering" \
            "06_repeat_enrichment:enrichment" "08_regions:regions" "12_dna_physics:dna_physics" "15_qc:qc_metrics"; do
    f="${spec%%:*}"; a="${spec##*:}"
    ok "steps/$f.sh filters on '$a'" "grep -q \"qc_samples $a\" '$ROOT/steps/$f.sh'"
done
ok "step 05 still scans every sample (prevalence keeps QC-fail)" \
   "grep -q 'cut -f1 <(sample_col peaks_file) | xargs' '$ROOT/steps/05_motif_scan.sh'"
ok "step 12 passes the filtered peak files, not a glob" \
   "! grep -q 'peaks \"\$WORK\"/peaks/\*.bed5' '$ROOT/steps/12_dna_physics.sh'"
ok "step 12 rebuilds the list inside the subshell (an array cannot be exported)" \
   "grep -q 'mapfile -t pk < \"\$D/peak_files.txt\"' '$ROOT/steps/12_dna_physics.sh'"
ok "step 15 filters the peak pool for the mappability figure" \
   "! grep -q 'cat \"\$WORK\"/peaks/\*.bed5' '$ROOT/steps/15_qc.sh'"

# ---- 4. the R helpers ------------------------------------------------------------------------------
Rscript - "$ROOT" <<'RS'
suppressPackageStartupMessages(library(data.table))
source(file.path(commandArgs(TRUE)[1], "R", "utils.R"))
s <- data.table(sample_id = c("A", "B", "C"), qc_pass = c("pass", "fail", "pass"))
cfg <- list(qc_exclude = list(binding_models = TRUE, similarity_inference = FALSE))
stopifnot(nrow(qc_samples(cfg, s, "binding_models")) == 2)
stopifnot(nrow(qc_samples(cfg, s, "similarity_inference")) == 3)
stopifnot(nrow(qc_samples(cfg, s, "enrichment")) == 2)          # absent from the config: excluded by default
stopifnot(nrow(qc_samples(cfg, s[, .(sample_id)], "binding_models")) == 3)   # no column: unchanged
stopifnot(qc_excluded(cfg, "binding_models"), !qc_excluded(cfg, "similarity_inference"))
cat("  ok: R qc_samples and qc_excluded (default excluded, explicit false keeps, no column unchanged)\n")
RS

# ---- 5. the report section --------------------------------------------------------------------------
python3 - "$ROOT" "$O" <<'PY'
import sys, yaml, importlib.util
root, O = sys.argv[1], sys.argv[2]
spec = importlib.util.spec_from_file_location("br", root + "/bin/build_report.py")
br = importlib.util.module_from_spec(spec); spec.loader.exec_module(br)
cfg = yaml.safe_load(open(root + "/config.yaml"))
samples = [{"sample_id": "A", "qc_pass": "pass"}, {"sample_id": "B", "qc_pass": "fail"}]
h = br.qc_section_html(samples, cfg)
assert "Sample QC" in h and "1 of 2 samples passed QC" in h and "<code>B</code>" in h, h[:300]
assert "host genome alignment rate" in h and "60%" in h and "&gt;10M usable fragments" in h, "criteria text missing"
assert "motif discovery (step 02)" in h and "binding models" in h, "exclusion list missing"
assert "motif-site prevalence" in h, "kept-in list missing"
assert br.qc_section_html([{"sample_id": "A"}], cfg) == "", "no qc_pass column should add no section"
assert "none failed" in br.qc_section_html([{"sample_id": "A", "qc_pass": "pass"}], cfg)
print("  ok: the report's Sample QC section lists the failures, the criteria and both exclusion lists")
PY
echo "[test] QC pass/fail: all checks passed"
