#!/usr/bin/env bash
# bin/clean_outputs.py: the step map, what is kept, and the safety guards.
# Usage: bash tests/test_clean_outputs.sh [outdir]
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
O="${1:-$(mktemp -d)}"; rm -rf "$O"; mkdir -p "$O"
C="$ROOT/bin/clean_outputs.py"
ok() { if eval "$2"; then echo "  ok: $1"; else echo "FAIL: $1"; exit 1; fi; }

# every table and figure the code writes is claimed by exactly one step
python3 "$C" --check > "$O/check.log" || { cat "$O/check.log"; exit 1; }
ok "--check passes" "grep -q 'no problems' '$O/check.log'"

# a fake output tree with one file per place a step writes
mk() { mkdir -p "$(dirname "$O/out/$1")"; echo "$1" > "$O/out/$1"; }
printf 'outdir: %s/out\n' "$O" > "$O/config.yaml"
mk work/annot/censat.class.bed; mk work/peaks/S1.bed5; mk work/scan/S1.site_labels.tsv
mk work/repeats/S1.censat.counts.tsv; mk work/qc/censat_mappability_hist.tsv
mk work/qc/mappability_k150.bedgraph.gz; mk work/bins/fimo/F1.tsv.gz; mk work/bins/w150/sites.tsv.gz
mk work/models/level1/S1__all.coef.tsv; mk work/models/term_coverage.tsv
mk tables/table03b_log2oe_censat.tsv; mk tables/table09f_models_motif_effects.tsv
mk figures/fig03a_log2oe_censat_heatmap.png; mk figures/fig09a_motif_effects.pdf
mk figures/figure_notes.tsv; mk report/crossrun_report.html; mk logs/step17.log
before=$(find "$O/out" -type f | wc -l)

# dry run changes nothing
python3 "$C" "$O/config.yaml" --all > "$O/dry.log"
ok "a dry run deletes nothing" "[[ \$(find '$O/out' -type f | wc -l) -eq $before ]]"
ok "a dry run says so" "grep -q 'dry run: nothing deleted' '$O/dry.log'"

# one step only
python3 "$C" "$O/config.yaml" --steps 20 --yes > /dev/null
ok "step 20 removes its own table" "[[ ! -e '$O/out/tables/table09f_models_motif_effects.tsv' ]]"
ok "step 20 removes its own figure" "[[ ! -e '$O/out/figures/fig09a_motif_effects.pdf' ]]"
ok "step 20 leaves step 18's table" "[[ -e '$O/out/work/models/term_coverage.tsv' ]]"
ok "step 20 leaves step 19's coefficients" "[[ -e '$O/out/work/models/level1/S1__all.coef.tsv' ]]"

# the caches survive even though they sit inside directories the step deletes
python3 "$C" "$O/config.yaml" --steps 15,17 --yes > /dev/null
ok "the FIMO cache survives a step 17 clean" "[[ -e '$O/out/work/bins/fimo/F1.tsv.gz' ]]"
ok "the rest of work/bins goes" "[[ ! -e '$O/out/work/bins/w150/sites.tsv.gz' ]]"
ok "the GenMap track survives a step 15 clean" "[[ -e '$O/out/work/qc/mappability_k150.bedgraph.gz' ]]"
ok "the rest of work/qc goes" "[[ ! -e '$O/out/work/qc/censat_mappability_hist.tsv' ]]"
ok "step logs are kept without --logs" "[[ -e '$O/out/logs/step17.log' ]]"
python3 "$C" "$O/config.yaml" --steps 17 --include-cache --yes > /dev/null
ok "--include-cache removes the FIMO cache" "[[ ! -e '$O/out/work/bins/fimo/F1.tsv.gz' ]]"

# the deletion is logged, with one line per path
ok "a deletion log is written" "[[ \$(ls '$O/out/logs/'clean_outputs_*.log | wc -l) -ge 1 ]]"
ok "the log records the steps" "grep -qE '^# steps: 17' \$(ls -t '$O/out/logs/'clean_outputs_*.log | head -1)"

# --downstream and --logs
python3 "$C" "$O/config.yaml" --steps 6 --downstream > "$O/down.log"
ok "--downstream expands to every later step" "grep -q 'steps: 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23' '$O/down.log'"
python3 "$C" "$O/config.yaml" --steps 23 --logs --yes > /dev/null
ok "--logs removes the step logs" "[[ ! -e '$O/out/logs/step17.log' ]]"
ok "the report goes with step 23" "[[ ! -e '$O/out/report/crossrun_report.html' ]]"
ok "figure_notes goes with step 23" "[[ ! -e '$O/out/figures/figure_notes.tsv' ]]"

# a relative outdir resolves against the current directory, as bin/00_setup.py and run_all.sh do, not against
# the config file (which would look for <project>/config/<outdir> when the config lives in config/)
mkdir -p "$O/proj/config" "$O/proj/rel_out/tables"
printf 'outdir: rel_out\n' > "$O/proj/config/run.yaml"
echo t > "$O/proj/rel_out/tables/table03b_log2oe_censat.tsv"
( cd "$O/proj" && python3 "$C" config/run.yaml --steps 10 > "$O/rel.log" )
ok "a relative outdir resolves against the current directory" "grep -q 'outdir: $O/proj/rel_out' '$O/rel.log'"
ok "and its tables are found" "grep -q 'tables/table03b_log2oe_censat.tsv' '$O/rel.log'"
( cd "$O" && ! python3 "$C" proj/config/run.yaml --steps 10 > "$O/rel2.log" 2>&1 )
ok "run from elsewhere it says which directory it resolved against" "grep -q 'resolves against the current directory' '$O/rel2.log'"

# the wrong file on the command line: the manifest is a TSV and the YAML parser's report on it is unreadable
printf 'sample_id\trun_id\tresults_dir\nA\tB\tC\n' > "$O/manifest.tsv"
ok "names the manifest instead of reporting a stray tab" "! python3 '$C' '$O/manifest.tsv' --all > '$O/m1.log' 2>&1 && grep -q 'looks like the manifest' '$O/m1.log'"
printf 'threads: 8\n' > "$O/no_outdir.yaml"
ok "a config without outdir is named as such" "! python3 '$C' '$O/no_outdir.yaml' --all > '$O/m2.log' 2>&1 && grep -q \"no 'outdir' setting\" '$O/m2.log'"
printf 'a: [1, 2\n' > "$O/broken.yaml"
ok "invalid YAML gives one line, not a traceback" "! python3 '$C' '$O/broken.yaml' --all > '$O/m3.log' 2>&1 && grep -q 'is not valid YAML' '$O/m3.log' && [[ \$(wc -l < '$O/m3.log') -le 2 ]]"
ok "a missing file is named" "! python3 '$C' '$O/nope.yaml' --all > '$O/m4.log' 2>&1 && grep -q 'no such file' '$O/m4.log'"

# guards
printf 'outdir: %s\n' "$ROOT" > "$O/repo.yaml"
ok "refuses an outdir that is a code checkout" "! python3 '$C' '$O/repo.yaml' --all > '$O/g1.log' 2>&1 && grep -q 'code checkout' '$O/g1.log'"
mkdir -p "$O/esc/work" "$O/precious"; echo keep > "$O/precious/file"
printf 'outdir: %s/esc\n' "$O" > "$O/esc.yaml"; ln -s "$O/precious" "$O/esc/work/annot"
ok "refuses a path that resolves outside outdir" "! python3 '$C' '$O/esc.yaml' --steps 1 --yes > '$O/g2.log' 2>&1 && grep -q 'resolves outside outdir' '$O/g2.log'"
ok "the file outside outdir is untouched" "[[ -e '$O/precious/file' ]]"
printf 'outdir: %s/missing\n' "$O" > "$O/miss.yaml"
ok "refuses a missing outdir" "! python3 '$C' '$O/miss.yaml' --all > '$O/g3.log' 2>&1 && grep -q 'does not exist' '$O/g3.log'"
ok "refuses an unknown step" "! python3 '$C' '$O/config.yaml' --steps 99 > '$O/g4.log' 2>&1 && grep -q 'no such step' '$O/g4.log'"

# --all leaves nothing but the caches
python3 "$C" "$O/config.yaml" --all --yes > /dev/null
# $O/out itself always exists; its subdirectories may already be gone, which find would report as an error
left=$(find "$O/out" -type f -path '*/out/work/*' -o -type f -path '*/out/tables/*' -o -type f -path '*/out/figures/*' \
       | grep -vcE '/bins/fimo/|/qc/mappability_k' || [[ $? -eq 1 ]])
ok "--all removes every output except the caches" "[[ $left -eq 0 ]]"
echo "[test] clean_outputs: all checks passed"
