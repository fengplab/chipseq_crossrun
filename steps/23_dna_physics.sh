#!/usr/bin/env bash
# Step 23: DNA physical properties of the motif families' sites (dna_physics; off unless dna_physics.enabled).
# Runs before the report in a full run (run_all.sh lists it ahead of step 21); on its own: run_all.sh CFG 23 23, then 21.
#   (a) background: each family's genome-wide sites vs GC-matched random genome positions
#   (b) bound:      each family's in-peak sites vs its out-of-peak sites matched on CenSat class x GC
# per family (THREADS at a time; cached by a stamp of inputs and settings):
#   bin/dna_physics_sites.py  -> work/dna_physics/<family>.{sites.tsv,core.fa,window.fa,context.fa,run_info.tsv}
#   R/dna_physics_features.R  -> work/dna_physics/<family>.features.tsv (DNAshapeR, NuPoP, A/T periodicity, GC, CpG)
# then, for all families and co-occupancy modules:
#   bin/dna_physics_test.py   -> work/dna_physics/tests.tsv (block bootstrap, p floor 1 / (resamples + 1))
#   R/80_dna_physics.R        -> tables/table08_dna_physics_background, table08b_dna_physics_bound, table08c_dna_physics_sets;
#                                figures/fig21_dna_physics_background, fig22_dna_physics_bound
# Needs the genome-wide FIMO scans (bin/genome_fimo.sh, run here if missing), work/peaks/*.bed5 and
# work/annot/censat.class.bed (step 01).
source "$1"; source "$(dirname "$0")/../bin/lib.sh"
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
set -euo pipefail
if [[ "${DP_ENABLED:-false}" != "true" ]]; then
    log "dna_physics.enabled is false: nothing to do"
    exit 0
fi
D="$WORK/dna_physics"
mkdir -p "$D"
bash "$ROOT/bin/genome_fimo.sh" "$1"
[[ -s "$WORK/annot/censat.class.bed" ]] || { log "ERROR: $WORK/annot/censat.class.bed missing (step 01)"; exit 1; }
[[ -s "$GENOME_FASTA.fai" ]] || { log "ERROR: $GENOME_FASTA.fai missing (samtools faidx)"; exit 1; }
peak_files=()
for f in "$WORK"/peaks/*.bed5; do [[ -s "$f" ]] && peak_files+=("$f"); done
(( ${#peak_files[@]} )) || { log "ERROR: no peak files in $WORK/peaks (step 01)"; exit 1; }
settings="$DP_MAX_SITES;$DP_CANDIDATE_FACTOR;$DP_GC_BIN;$DP_WINDOW;$DP_CONTEXT;$DP_BLOCK;$DP_SEED;$DP_NUCLEOSOME;$DP_NUC_MAX;$HOST_EXCLUDE"
common="$(cat "${peak_files[@]}" "$WORK/annot/censat.class.bed" "$WORK/annot/genome.sizes" "$ROOT/bin/dna_physics_sites.py" \
          "$ROOT/R/dna_physics_features.R" "$ROOT/R/dna_physics_lib.R" | md5sum | cut -c1-12)"
export D ROOT WORK GENOME_FASTA HOST_EXCLUDE settings common DP_MAX_SITES DP_CANDIDATE_FACTOR DP_GC_BIN DP_WINDOW \
       DP_CONTEXT DP_BLOCK DP_SEED DP_NUCLEOSOME DP_NUC_MAX
dp_one() {
    set -euo pipefail
    local fam="$1" key="$2" pre="$D/$1" st
    st="$key;$settings;$common"
    if [[ -s "$pre.features.tsv" && -f "$pre.stamp" && "$(cat "$pre.stamp")" == "$st" ]]; then
        log "dna_physics: $fam reused"; return 0
    fi
    rm -f "$pre.stamp" "$pre.features.tsv"
    # shellcheck disable=SC2086
    python3 "$ROOT/bin/dna_physics_sites.py" --family "$fam" --fimo "$WORK/bins/fimo/$fam.$key.tsv.gz" \
        --fasta "$GENOME_FASTA" --sizes "$WORK/annot/genome.sizes" --alias "$WORK/annot/chrom_alias.tsv" \
        --exclude $HOST_EXCLUDE --peaks "$WORK"/peaks/*.bed5 --censat "$WORK/annot/censat.class.bed" \
        --max-sites "$DP_MAX_SITES" --candidate-factor "$DP_CANDIDATE_FACTOR" --gc-bin "$DP_GC_BIN" \
        --window "$DP_WINDOW" --context "$DP_CONTEXT" --block "$DP_BLOCK" --seed "$DP_SEED" --out "$pre"
    Rscript "$ROOT/R/dna_physics_features.R" "$pre" "$DP_NUCLEOSOME" "$DP_NUC_MAX" "$DP_SEED"
    printf "%s\n" "$st" > "$pre.stamp"
}
export -f dp_one log
n_fam=$(($(wc -l < "$WORK/bins/fimo/families.tsv") - 1))
log "dna_physics: $n_fam families, $THREADS at a time (max $DP_MAX_SITES sites per set; NuPoP $DP_NUCLEOSOME on up to $DP_NUC_MAX per set)"
tail -n +2 "$WORK/bins/fimo/families.tsv" | cut -f1,2 | xargs -P "$THREADS" -n 2 bash -c 'dp_one "$@"' _
fams=()
while IFS=$'\t' read -r f _; do
    [[ -s "$D/$f.features.tsv" ]] || { log "ERROR: $D/$f.features.tsv missing"; exit 1; }
    fams+=("$f")
done < <(tail -n +2 "$WORK/bins/fimo/families.tsv")
python3 "$ROOT/bin/dna_physics_test.py" --dir "$D" --families "${fams[@]}" --modules "$WORK/motifs/family_modules.tsv" \
    --resamples "$DP_RESAMPLES" --min-sites "$DP_MIN_SITES" --seed "$DP_SEED" --out "$D/tests.tsv"
Rscript "$ROOT/R/80_dna_physics.R" "$CONFIG_YAML"
