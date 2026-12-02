#!/usr/bin/env bash
# Motif-family tuning: choose the family settings once, on a run that has finished step 02 (motif discovery), then
# put them in the config; every later run uses them and runs straight through.
#
#   bash run_all.sh config.yaml 0 2                     # setup, inputs, discovery (also writes the peak windows)
#   sbatch tune/tune_families.sbatch config.yaml        # this script; or: bash tune/tune_families.sh config.yaml
#   ... copy the recommended values (family_tuning/recommended_config.yaml) into the config's motifs: block ...
#   bash run_all.sh config.yaml 3                       # the rest of the pipeline
#
# What it does (nothing in the run's work/ is changed; output in <outdir>/family_tuning/):
#   1. Tomtom all-vs-all of every discovered motif (work/motifs/all_discovered.meme) once per distance in --dists,
#      with the same flags as step 04.
#   2. FIMO of every discovered motif on every sample's peak windows (work/seqs/<sample>.fa) at motifs.fimo_thresh.
#   3. bin/cooccupancy.py motif-pairs: site co-occupancy between every two motifs (pooled over samples).
#   4. tune/tune_families.R: clusters the motifs with the pipeline's own code (R/family_clustering.R) for every
#      combination of --dists x --evalues x --overlaps x --min-cols, scores each, and recommends one.
# Options (comma-separated grids):
#   --dists pearson,ed,sandelin,kullback   Tomtom -dist values
#   --evalues 0.01,0.05,0.1,0.2            motifs.family_evalue (family_cut_height and linkage come from the config)
#   --overlaps 0.4,0.5,0.6,0.7             motifs.family_min_overlap_frac
#   --min-cols 0,6,8,10                    motifs.family_min_informative_cols
#   --split-max 0.5                        two families whose representatives' sites coincide at least this much
#                                          count as one motif split in two
#   --within-min 0.5                       every pair of members of a family should have site co-occupancy >= this
#   --min-sites 20                         motifs with fewer sites in all peak windows are not used for the scores
#   --out DIR                              default <outdir>/family_tuning
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
CFG="$(cd "$(dirname "${1:?usage: tune/tune_families.sh config.yaml [options]}")" && pwd)/$(basename "$1")"
shift
DISTS="pearson,ed,sandelin,kullback" EVALUES="0.01,0.05,0.1,0.2" OVERLAPS="0.4,0.5,0.6,0.7" MINCOLS="0,6,8,10"
SPLIT=0.5 WITHIN=0.5 MINSITES=20 TO=""
while [ $# -gt 0 ]; do
    case "$1" in
        --dists) DISTS="$2"; shift 2 ;;
        --evalues) EVALUES="$2"; shift 2 ;;
        --overlaps) OVERLAPS="$2"; shift 2 ;;
        --min-cols) MINCOLS="$2"; shift 2 ;;
        --split-max) SPLIT="$2"; shift 2 ;;
        --within-min) WITHIN="$2"; shift 2 ;;
        --min-sites) MINSITES="$2"; shift 2 ;;
        --out) TO="$2"; shift 2 ;;
        -h|--help) sed -n '2,/^set -euo/p' "$0" | sed '$d' | sed 's/^# \{0,1\}//'; exit 0 ;;
        *) echo "unknown option: $1" >&2; exit 1 ;;
    esac
done
OUT=$(python3 -c 'import os,sys,yaml; print(os.path.abspath(yaml.safe_load(open(sys.argv[1])).get("outdir", "crossrun_out")))' "$CFG")
ENV="$OUT/work/config.env"
[ -r "$ENV" ] || { echo "no $ENV: run 'bash run_all.sh $CFG 0 2' first" >&2; exit 1; }
# shellcheck disable=SC1090
source "$ENV"
# shellcheck source=../bin/lib.sh
source "$ROOT/bin/lib.sh"
M="$WORK/motifs"
[ -s "$M/all_discovered.meme" ] || { echo "no $M/all_discovered.meme: run step 02 first" >&2; exit 1; }
TO="${TO:-$OUT/family_tuning}"
mkdir -p "$TO/tomtom" "$TO/fimo" "$OUT/logs"
LOGF="$OUT/logs/tune_families_$(date +%Y%m%d-%H%M%S).log"
exec > >(tee -a "$LOGF") 2>&1
N_MOT=$(grep -c '^MOTIF' "$M/all_discovered.meme")
log "family tuning: $N_MOT discovered motifs; config $CFG; output $TO; log $LOGF"
log "grid: dists $DISTS; evalues $EVALUES; overlaps $OVERLAPS; min informative columns $MINCOLS"

# 1. Tomtom per distance (cached; same flags as step 04)
IFS=, read -r -a dist_list <<< "$DISTS"
for d in "${dist_list[@]}"; do
    case "$d" in allr|ed|kullback|pearson|sandelin|blic1|blic5|llr1|llr5) ;; *) echo "not a Tomtom -dist: $d" >&2; exit 1 ;; esac
    f="$TO/tomtom/tomtom_$d.tsv"
    if [[ ! -s "$f" || "$M/all_discovered.meme" -nt "$f" ]]; then
        log "Tomtom all-vs-all, -dist $d"
        $MEME_PREFIX tomtom -no-ssc -text -verbosity 1 -min-overlap 5 -dist "$d" -evalue -thresh 1 \
            "$M/all_discovered.meme" "$M/all_discovered.meme" > "$f.tmp"
        mv "$f.tmp" "$f"
    fi
done

# 2. FIMO of every discovered motif on every sample's peak windows (FIMO --text: 1-based closed; cooccupancy.py
#    converts to 0-based half-open)
fimo_one() {
    set -euo pipefail
    local s="$1" fa="$WORK/seqs/$1.fa" o="$TO/fimo/$1.fimo.tsv.gz"
    [[ -s "$fa" ]] || { log "ERROR: $fa missing (step 02 writes it)"; return 1; }
    if [[ -s "$o" && ! "$M/all_discovered.meme" -nt "$o" && ! "$fa" -nt "$o" && "$(cat "$o.stamp" 2>/dev/null)" == "$FIMO_THRESH" ]]; then return 0; fi
    # shellcheck disable=SC2046
    $MEME_PREFIX fimo --text --skip-matched-sequence $(pgc_flag fimo) --verbosity 1 --thresh "$FIMO_THRESH" \
        "$M/all_discovered.meme" "$fa" | gzip -c > "$o.tmp"
    mv "$o.tmp" "$o"; printf "%s\n" "$FIMO_THRESH" > "$o.stamp"
}
export -f fimo_one
export TO M
log "FIMO of all discovered motifs on the peak windows of each sample (p < $FIMO_THRESH)"
cut -f1 <(sample_col sample_id) | xargs -P "$THREADS" -I{} bash -c 'fimo_one "$@"' _ {}
fimo_files=()
while read -r s _; do fimo_files+=("$TO/fimo/$s.fimo.tsv.gz"); done < <(sample_col sample_id)

# 3. site co-occupancy between every two motifs (same similarity as the modules: overlap, containment rule, floor)
if [[ ! -s "$TO/motif_site_pairs.tsv" || -n "$(find "$TO/fimo" -name '*.fimo.tsv.gz' -newer "$TO/motif_site_pairs.tsv")"
      || "$(cat "$TO/motif_site_pairs.stamp" 2>/dev/null)" != "$FAMILY_COOCC_OVERLAP;$FAMILY_COOCC_CONTAINMENT;$FAMILY_COOCC_FLOOR;$MINSITES" ]]; then
    log "site co-occupancy between motifs (overlap >= $FAMILY_COOCC_OVERLAP of the shorter motif)"
    python3 "$ROOT/bin/cooccupancy.py" motif-pairs --fimo "${fimo_files[@]}" --overlap "$FAMILY_COOCC_OVERLAP" \
        --containment "$FAMILY_COOCC_CONTAINMENT" --floor "$FAMILY_COOCC_FLOOR" --min-sites "$MINSITES" \
        --out "$TO/motif_site_pairs.tsv" --sites-out "$TO/motif_sites.tsv"
    printf "%s\n" "$FAMILY_COOCC_OVERLAP;$FAMILY_COOCC_CONTAINMENT;$FAMILY_COOCC_FLOOR;$MINSITES" > "$TO/motif_site_pairs.stamp"
fi

# 4. grid
Rscript "$ROOT/tune/tune_families.R" "$CONFIG_YAML" --tune-dir "$TO" --dists "$DISTS" --evalues "$EVALUES" \
    --overlaps "$OVERLAPS" --min-cols "$MINCOLS" --split-max "$SPLIT" --within-min "$WITHIN"
log "tomtom: $($MEME_PREFIX tomtom --version 2>&1 | head -1); fimo: $($MEME_PREFIX fimo --version 2>&1 | head -1)"
log "done: see $TO/family_tuning_grid.tsv, family_tuning.png and recommended_config.yaml"
