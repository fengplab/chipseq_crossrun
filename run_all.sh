#!/usr/bin/env bash
# Run the cross-run summary end to end, or selected steps.
# Usage: ./run_all.sh config.yaml [first_step [last_step]]
#   steps: 0 setup | 1 inputs | 2 motif discovery (XSTREME with control-library sequences, or the pipeline's)
#          3 sequences | 4 motif families | 5 motif scans
#          6 repeat enrichment | 7 reads in repeats (optional) | 8 regions
#          9 R: sample overview + motifs (Q1) | 10 R: repeats (Q2) | 11 R: known motifs and TF terms (Q3)
#          12 DNA physical properties of the motif sites (dna_physics.enabled; off by default)
#          13 R: regions (Q4) | 14 R: metadata (Q5)
#          15 QC computations (mappability, insert sizes) | 16 R: QC
#          17 bin table (annotation, motif sites, signal per library, drift check) | 18 R: binding models (Stage 0 design,
#             term site coverage and the site gate)
#          19 binding models, Level 1: one fit per sample and read version (inline, or a Slurm array job: models/level1.sbatch)
#          20 R: binding models, Levels 2-3 (meta-regression, shrinkage) | 21 R: binding models, sample similarity
#          22 extra figures, not in the report: coverage along every contig, pie charts, insert sizes (<outdir>/extra/)
#          23 report (all figures + data dictionary); always the last step
#          Steps follow the report sections (tables and figures are numbered by section: table03d_*, Figure 3d).
#          Renumbered in December 2026 (old -> new): 12-20 -> 13-21, 23 (DNA physics) -> 12, 21 (report) -> 23;
#          the README ("Numbering") and report/renamed_outputs.tsv list the changes.
# Steps are idempotent: finished per-sample outputs are reused, delete them to force a rerun.
set -euo pipefail
CFG="$(cd "$(dirname "${1:?config.yaml}")" && pwd)/$(basename "$1")"
FIRST="${2:-0}"; LAST="${3:-23}"
ROOT="$(cd "$(dirname "$0")" && pwd)"
OUT=$(python3 -c "import yaml,os,sys; print(os.path.abspath(yaml.safe_load(open(sys.argv[1]))['outdir']))" "$CFG")
ENV="$OUT/work/config.env"

# --- run record: which code ran ----------------------------------------------------------------
# One row per run_all.sh invocation in <outdir>/logs/run_info.tsv, and the same line at the top of every step log,
# so a log or a report can be traced to a commit. Uncommitted changes = modified tracked files (untracked files such
# as configs are not counted); with any, the commit alone does not describe the code that ran.
if command -v git > /dev/null && git -C "$ROOT" rev-parse --git-dir > /dev/null 2>&1; then
    CROSSRUN_COMMIT="$(git -C "$ROOT" rev-parse HEAD)"
    CROSSRUN_BRANCH="$(git -C "$ROOT" rev-parse --abbrev-ref HEAD)"
    CROSSRUN_DIRTY="$(git -C "$ROOT" status --porcelain --untracked-files=no | wc -l | tr -d ' ')"
else
    CROSSRUN_COMMIT="unknown (not a git checkout)"; CROSSRUN_BRANCH="unknown"; CROSSRUN_DIRTY="NA"
fi
export CROSSRUN_COMMIT CROSSRUN_BRANCH CROSSRUN_DIRTY
RUN_STARTED="$(date '+%Y-%m-%dT%H:%M:%S%z')"
mkdir -p "$OUT/logs"
RUN_INFO="$OUT/logs/run_info.tsv"
[[ -s "$RUN_INFO" ]] || printf 'started\tcommit\tbranch\tuncommitted_changes\tfirst_step\tlast_step\tconfig\thost\tslurm_job_id\n' > "$RUN_INFO"
printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$RUN_STARTED" "$CROSSRUN_COMMIT" "$CROSSRUN_BRANCH" "$CROSSRUN_DIRTY" \
    "$FIRST" "$LAST" "$CFG" "$(hostname)" "${SLURM_JOB_ID:-NA}" >> "$RUN_INFO"
RUN_LINE="# chipseq_crossrun commit $CROSSRUN_COMMIT (branch $CROSSRUN_BRANCH, $CROSSRUN_DIRTY uncommitted changes); run started $RUN_STARTED; config $CFG"
echo "$RUN_LINE" >&2

# --- R isolation ---------------------------------------------------------------------------------
# When R comes from the active conda env, stop it from also searching the user's personal library
# (~/R/<platform>-library/<version>). Packages there are built for a different R installation and can
# fail or segfault when conda's R loads them. Set CROSSRUN_ALLOW_USER_RLIB=1 to disable this.
RSCRIPT="$(command -v Rscript || true)"
if [[ -n "${CONDA_PREFIX:-}" && "$RSCRIPT" == "$CONDA_PREFIX"/* && "${CROSSRUN_ALLOW_USER_RLIB:-0}" != "1" ]]; then
    export R_LIBS_USER="$CONDA_PREFIX/.crossrun_no_user_rlib"   # non-existent path -> ignored by R
    export R_LIBS=""
fi

# --- R preflight: load every package before any slow step runs ----------------------------------
if (( LAST >= 4 )); then
    [[ -n "$RSCRIPT" ]] || { echo "[preflight] Rscript not found on PATH" >&2; exit 1; }
    if ! "$RSCRIPT" -e '
        pk <- c("data.table", "ggplot2", "yaml", "pheatmap", "UpSetR", "patchwork", "vegan", "igraph")
        for (p in pk) suppressPackageStartupMessages(library(p, character.only = TRUE))
        # draw a small heatmap with a colour bar: ggplot2 4.0.5 with S7 0.2.2 loads fine but fails here (step 9)
        grDevices::pdf(NULL)
        g <- try(ggplotGrob(ggplot(data.frame(x = 1:2, y = 1, v = 1:2), aes(x, y, fill = v)) + geom_tile()), silent = TRUE)
        invisible(grDevices::dev.off())
        if (inherits(g, "try-error"))
            stop("ggplot2 ", packageVersion("ggplot2"), " cannot draw a colour-bar legend with S7 ",
                 tryCatch(as.character(packageVersion("S7")), error = function(e) "(missing)"),
                 ": update S7 (conda-forge r-s7 >= 1.0.1). Error: ", conditionMessage(attr(g, "condition")), call. = FALSE)
        cat("[preflight] R packages OK (ggplot2 ", as.character(packageVersion("ggplot2")), "); libraries: ",
            paste(.libPaths(), collapse = " "), "\n", sep = "")' >&2; then
        echo "[preflight] R failed to load its packages (see above)." >&2
        echo "[preflight] Check which copy is being loaded:  Rscript -e 'print(.libPaths())'" >&2
        exit 1
    fi
fi

step() {
    local n="$1"; shift
    (( n < FIRST || n > LAST )) && return 0
    echo "================ step $n: $1 ================" >&2
    shift
    if [[ "${CROSSRUN_PROFILE:-0}" == "1" ]]; then          # sample CPU/memory of the step's process tree
        set -- python3 "$ROOT/bin/profile_run.py" --interval "${CROSSRUN_PROFILE_INTERVAL:-5}" \
               --out "$OUT/logs/profile/step$(printf %02d "$n").tsv" -- "$@"
    fi
    { echo "$RUN_LINE"; "$@"; } 2>&1 | tee "$OUT/logs/step$(printf %02d "$n").log" >&2
    return "${PIPESTATUS[0]}"
}

step 0  "setup"                 python3 "$ROOT/bin/00_setup.py" "$CFG"
step 1  "prepare inputs"        bash "$ROOT/steps/01_prepare_inputs.sh" "$ENV"
step 2  "motif discovery"       bash "$ROOT/steps/02_motif_discovery.sh" "$ENV"
step 3  "scan sequences"        bash "$ROOT/steps/03_sequences.sh" "$ENV"
step 4  "motif families"        bash "$ROOT/steps/04_motif_families.sh" "$ENV"
step 5  "motif scans"           bash "$ROOT/steps/05_motif_scan.sh" "$ENV"
step 6  "repeat enrichment"     bash "$ROOT/steps/06_repeat_enrichment.sh" "$ENV"
step 7  "reads in repeats"      bash "$ROOT/steps/07_reads_in_repeats.sh" "$ENV"
step 8  "regions"               bash "$ROOT/steps/08_regions.sh" "$ENV"
step 9  "sample overview, Q1 motifs" bash -c 'bash "$1" "$2" && Rscript "$3" "$6" && Rscript "$4" "$6" && Rscript "$5" "$6"' _ \
        "$ROOT/steps/09_peak_info.sh" "$ENV" "$ROOT/R/05_peaks.R" "$ROOT/R/06_contigs.R" "$ROOT/R/10_motifs.R" "$CFG"
step 10 "Q2 repeats"            Rscript "$ROOT/R/20_repeats.R" "$CFG"
step 11 "Q3 known motifs"       bash -c 'Rscript "$1" "$3" && Rscript "$2" "$3"' _ \
        "$ROOT/R/30_known_motifs.R" "$ROOT/R/31_known_tf_terms.R" "$CFG"
step 12 "DNA physical properties" bash "$ROOT/steps/12_dna_physics.sh" "$ENV"
step 13 "Q4 regions"            Rscript "$ROOT/R/40_regions.R" "$CFG"
step 14 "Q5 metadata"           Rscript "$ROOT/R/50_metadata.R" "$CFG"
step 15 "QC computations"       bash "$ROOT/steps/15_qc.sh" "$ENV"
step 16 "QC analysis"           Rscript "$ROOT/R/60_qc.R" "$CFG"
step 17 "bin table"             bash "$ROOT/steps/17_bin_table.sh" "$ENV"
step 18 "binding models: design"      bash -c 'set -euo pipefail; Rscript "$1/R/65_design.R" "$2"; Rscript "$1/R/66_term_coverage.R" "$2"' _ "$ROOT" "$CFG"
step 19 "binding models: Level 1"     bash "$ROOT/steps/19_level1.sh" "$ENV"
step 20 "binding models: Levels 2-3"  Rscript "$ROOT/R/72_levels23.R" "$CFG"
step 21 "binding models: similarity"  Rscript "$ROOT/R/74_similarity.R" "$CFG"
step 22 "extra figures"         bash "$ROOT/steps/22_extra_plots.sh" "$ENV"
step 23 "report"                python3 "$ROOT/bin/build_report.py" "$CFG"
[[ "${CROSSRUN_PROFILE:-0}" == "1" ]] && python3 "$ROOT/bin/profile_summary.py" "$OUT" >&2 || true
echo "done: tables in $OUT/tables, figures in $OUT/figures, report in $OUT/report/crossrun_report.html, extra figures in $OUT/extra" >&2
