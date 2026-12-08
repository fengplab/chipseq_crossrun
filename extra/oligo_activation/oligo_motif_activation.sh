#!/bin/bash
#SBATCH --job-name=oligo_motif
#SBATCH --partition=defq
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --output=logs/%x_%j.log
# Correlate cGAS activation by transfected oligos with the crossrun's motif families (after the crossrun has run
# at least step 05, which writes work/motifs/family_reps.meme).
#
# Submit from the chipseq_crossrun bundle directory on BeeGFS, with the crossrun conda environment active
# (fimo comes from it, or from the crossrun's meme_prefix) and a logs/ directory present:
#   sbatch extra/oligo_activation/oligo_motif_activation.sh --crossrun <outdir> \
#       --qpcr <PREFIX>.summary.tsv[,<PREFIX2>.summary.tsv...] --oligos <oligos.fa> [--out DIR]
#       [--replicate-names rep1,rep2...] [options of oligo_motif_activation.R]
# It is small (FIMO over a few dozen short sequences, then permutations in R): it can also run directly with bash.
#   --crossrun   the crossrun output folder (motif families, FIMO threshold and MEME Suite prefix are read from it)
#   --qpcr       PREFIX.summary.tsv written by extra/oligo_activation/tidy_qpcr.py; for biological replicates, one
#                summary per replicate (a separate tidy_qpcr.py run each), comma-separated: the R script averages
#                log2 fold per oligo and readout over them
#   --replicate-names  comma-separated names for those files, same order (default rep1,rep2,...)
#   Oligos with missing data (no fold in some readout or replicate, or in only one of the FASTA and the qPCR
#   tables) are skipped with a loud WARNING and listed in oligo_skipped.tsv; the run goes on with the rest.
#   --oligos     FASTA of the exact transfected sequences (ids = the layout's oligo_id)
#   --out        output folder (default <outdir>/extra/oligo_activation)
# Other options (--min-group, --permutations, --seed, --fdr, --dup-jaccard, --dup-k, --min-carriers, --exact-max,
# --pseudo) go to the R script; its --help lists them and describes the three views (Spearman per family, presence
# patterns with ashr shrinkage, affinity).
set -euo pipefail
B="${CROSSRUN_BUNDLE:-${SLURM_SUBMIT_DIR:-$(cd "$(dirname "$0")/../.." && pwd)}}"
[ -r "$B/extra/oligo_activation/oligo_motif_activation.R" ] || {
    echo "cannot find extra/oligo_activation/ under $B: submit from the bundle directory or set CROSSRUN_BUNDLE" >&2
    exit 1; }
OUTDIR="" QPCR="" OLIGOS="" DEST="" PASS=()
while [ $# -gt 0 ]; do
    case "$1" in
        --crossrun) OUTDIR="$2"; shift 2 ;;
        --qpcr) QPCR="$2"; shift 2 ;;
        --oligos) OLIGOS="$2"; shift 2 ;;
        --out) DEST="$2"; shift 2 ;;
        --min-group|--permutations|--seed|--fdr|--dup-jaccard|--dup-k|--min-carriers|--exact-max|--pseudo|--replicate-names)
            PASS+=("$1" "$2"); shift 2 ;;
        -h|--help) sed -n '2,/^set -euo/p' "$0" | sed '$d' | sed 's/^# \{0,1\}//'; exit 0 ;;
        *) echo "unknown option: $1" >&2; exit 1 ;;
    esac
done
[ -n "$OUTDIR" ] && [ -n "$QPCR" ] && [ -n "$OLIGOS" ] || { echo "--crossrun, --qpcr and --oligos are required" >&2; exit 1; }
ENVF="$OUTDIR/work/config.env"
[ -r "$ENVF" ] || { echo "no $ENVF: is $OUTDIR a crossrun output folder?" >&2; exit 1; }
# shellcheck disable=SC1090
source "$ENVF"
# shellcheck source=../../bin/lib.sh
source "$B/bin/lib.sh"
REPS="$WORK/motifs/family_reps.meme"
FEAT="$WORK/motifs/family_rep_features.tsv"
for f in "$REPS" "$FEAT"; do
    [ -s "$f" ] || { echo "missing or empty: $f (the crossrun must have run through step 05)" >&2; exit 1; }
done
[ -s "$OLIGOS" ] || { echo "missing or empty: $OLIGOS" >&2; exit 1; }
# --qpcr may list several summaries (one per replicate), comma-separated
IFS=',' read -r -a QPCR_FILES <<< "$QPCR"
[ "${#QPCR_FILES[@]}" -gt 0 ] || { echo "--qpcr is empty" >&2; exit 1; }
for f in "${QPCR_FILES[@]}"; do
    [ -s "$f" ] || { echo "missing or empty qPCR summary: $f" >&2; exit 1; }
done
DEST="${DEST:-$OUTDIR/extra/oligo_activation}"
mkdir -p "$DEST"
log "oligo motif activation: $(grep -c '^>' "$OLIGOS") oligos, ${#QPCR_FILES[@]} qPCR replicate(s), families from $REPS, FIMO site threshold $FIMO_THRESH"

# FASTA with bare ids, so FIMO never reads coordinates from the headers; the R script checks ids and bases
awk '/^>/ { sub(/^>[ \t]*/, ">"); split($0, f, /[ \t]/); print f[1]; next } { gsub(/[ \t\r]/, ""); print toupper($0) }' \
    "$OLIGOS" > "$DEST/oligos.ids.fa.tmp"
# every position of every family on both strands (--thresh 1): site counts use FIMO_THRESH, best scores use all
# shellcheck disable=SC2046,SC2086
$MEME_PREFIX fimo --text --skip-matched-sequence $(pgc_flag fimo) --verbosity 1 --thresh 1 "$REPS" "$DEST/oligos.ids.fa.tmp" \
    > "$DEST/oligo_fimo_all.tsv.tmp"
[ -s "$DEST/oligo_fimo_all.tsv.tmp" ] || { echo "FIMO wrote nothing" >&2; exit 1; }
mv "$DEST/oligo_fimo_all.tsv.tmp" "$DEST/oligo_fimo_all.tsv"
rm -f "$DEST/oligos.ids.fa.tmp"
Rscript "$B/extra/oligo_activation/oligo_motif_activation.R" --fimo "$DEST/oligo_fimo_all.tsv" \
    --fimo-thresh "$FIMO_THRESH" --features "$FEAT" --reps "$REPS" --qpcr "$QPCR" --oligos "$OLIGOS" --out "$DEST" ${PASS[@]+"${PASS[@]}"}
log "fimo: $($MEME_PREFIX fimo --version 2>&1 | head -1)"
