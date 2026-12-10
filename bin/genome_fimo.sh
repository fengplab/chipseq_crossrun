#!/usr/bin/env bash
# Genome-wide FIMO sites of every motif family representative, cached per motif + genome + threshold.
# Shared by step 05 (genome-wide site tables, motifs.genome_sites) and step 17 (bin table), so the genome is scanned
# once per family whichever step runs first.
# Usage: bash bin/genome_fimo.sh <work>/config.env
# Writes:
#   work/bins/fimo/families.tsv            family, key, meme (one row per family representative)
#   work/bins/fimo/<family>.<key>.tsv.gz   FIMO --text output over GENOME_FASTA (1-based closed start/stop)
#   work/bins/fimo/timings.tsv             family, key, seconds, sites (one row per scan actually run)
# A file whose key matches is reused: the key is an md5 of the motif matrix, the FASTA path and size, and
# motifs.fimo_thresh, so a changed motif, genome or threshold gets a new scan.
source "$1"; source "$(dirname "$0")/lib.sh"
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
set -euo pipefail
B="$WORK/bins"
REPS="$WORK/motifs/family_reps.meme"
[[ -s "$REPS" ]] || { log "ERROR: $REPS missing; run steps 02-04 first"; exit 1; }
[[ -s "$GENOME_FASTA" ]] || { log "ERROR: genome FASTA not found: $GENOME_FASTA"; exit 1; }
mkdir -p "$B/fimo/motifs"
export ROOT B FIMO_THRESH MEME_PREFIX GENOME_FASTA WORK
python3 - <<'PY'
import os, sys, hashlib
sys.path.insert(0, os.path.join(os.environ["ROOT"], "bin"))
from memelib import read_meme, write_meme
B = os.environ["B"]
bg, ms = read_meme(os.path.join(os.path.dirname(B), "motifs", "family_reps.meme"))
if not ms:
    sys.exit("[genome_fimo] ERROR: no motifs in family_reps.meme")
fa = os.environ["GENOME_FASTA"]; th = os.environ.get("FIMO_THRESH", "1e-4")
with open(os.path.join(B, "fimo", "families.tsv.tmp"), "w") as out:
    out.write("family\tkey\tmeme\n")
    for m in ms:
        key = hashlib.md5((repr(m.rows) + fa + str(os.path.getsize(fa)) + th).encode()).hexdigest()[:12]
        f = os.path.join(B, "fimo", "motifs", f"{m.id}.meme")
        write_meme(f, [m], bg)
        out.write(f"{m.id}\t{key}\t{f}\n")
os.replace(os.path.join(B, "fimo", "families.tsv.tmp"), os.path.join(B, "fimo", "families.tsv"))
PY
PGC=$(pgc_flag fimo); export PGC
[[ -s "$B/fimo/timings.tsv" ]] || printf "family\tkey\tseconds\tsites\n" > "$B/fimo/timings.tsv"
fimo_one() {
    set -euo pipefail
    local fam="$1" key="$2" meme="$3" out="$B/fimo/$1.$2.tsv.gz" t0 t1 n
    [[ -s "$out" ]] && return 0
    t0=$(date +%s)
    # FIMO text mode streams every site (no stored-score cap); --skip-matched-sequence keeps the output small
    $MEME_PREFIX fimo --text --skip-matched-sequence $PGC --verbosity 1 --thresh "$FIMO_THRESH" "$meme" "$GENOME_FASTA" \
        | gzip -c > "$out.tmp"
    mv "$out.tmp" "$out"
    t1=$(date +%s)
    n=$(( $(gzip -dc "$out" | wc -l) - 1 ))
    printf "%s\t%s\t%s\t%s\n" "$fam" "$key" "$((t1 - t0))" "$n" >> "$B/fimo/timings.tsv"
    log "genome-wide FIMO: $fam done in $((t1 - t0)) s, $n sites"
}
export -f fimo_one log
n_fam=$(($(wc -l < "$B/fimo/families.tsv") - 1))
n_todo=$(tail -n +2 "$B/fimo/families.tsv" | while IFS=$'\t' read -r f k _; do [[ -s "$B/fimo/$f.$k.tsv.gz" ]] || echo x; done | wc -l)
log "genome-wide FIMO: $n_fam families, $((n_fam - n_todo)) cached in $B/fimo, $n_todo to scan with $THREADS in parallel"
tail -n +2 "$B/fimo/families.tsv" | xargs -P "$THREADS" -n 3 bash -c 'fimo_one "$@"' _
for f in $(tail -n +2 "$B/fimo/families.tsv" | awk -v d="$B/fimo" '{print d "/" $1 "." $2 ".tsv.gz"}'); do
    [[ -s "$f" ]] || { log "ERROR: genome-wide FIMO output missing: $f"; exit 1; }
done
