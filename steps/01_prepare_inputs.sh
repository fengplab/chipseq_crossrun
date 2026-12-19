#!/usr/bin/env bash
# Step 01: build the chromosome alias table, then normalise annotations and peak files.
# Every output uses canonical UCSC-style chromosome names (chr1..chr22, chrX, chrY, chrM).
#   work/annot/chrom_alias.tsv, fasta_names.tsv, genome.sizes, chrom_naming_report.tsv
#   work/annot/{repeatmasker,censat}.class.bed   chrom start end label (sorted)
#   work/annot/censat_secondary.class.bed        chrom start end secondary_class: one row per record and
#                                                secondary class, so records with several of them overlap
#   work/annot/censat.secondary_sets.tsv         chrom start end primary_class set_id n_secondary members
#   work/annot/censat_classification/            the CenSat classification summary and its long table
#   work/annot/genes.bed, include.bed, exclude.bed (if configured)
#   work/annot/rename_log.tsv                    per input: records, renamed, unrecognised names
#   work/annot/chrom_overlap.tsv                 chromosomes shared between peaks and each annotation
#   work/peaks/<sample>.bed5                     chrom start end sample|peak summit
#   work/peaks/peak_stats.tsv                    sample, n_peaks, median_width, bp_covered
#   work/peaks/<sample>.info.tsv                 per peak: width, signal value (MACS fold enrichment), -log10 p, -log10 q
source "$1"; source "$(dirname "$0")/../bin/lib.sh"
BIN="$(cd "$(dirname "$0")/../bin" && pwd)"
mkdir -p "$WORK/annot" "$WORK/peaks"
printf "input\trecords\trenamed\tunrecognised\texamples\n" > "$WORK/annot/rename_log.tsv"
G=$(genome_file)
A="$WORK/annot/chrom_alias.tsv"

to_bed() {  # bigBed -> BED on the fly, anything else passed through
    local f="$1"
    if [[ "$f" == *.bb || "$f" == *.bigBed || "$f" == *.bigbed ]]; then
        command -v bigBedToBed >/dev/null || { echo "bigBedToBed needed for $f" >&2; exit 1; }
        bigBedToBed "$f" /dev/stdout
    else
        zcat -f "$f"
    fi
}

out="$WORK/annot/repeatmasker.class.bed"
if [[ -z "$REPEATMASKER" ]]; then
    log "no repeatmasker annotation configured; skipping"; rm -f "$out"
elif [[ ! -s "$out" ]]; then
    log "preparing repeatmasker labels"
    to_bed "$REPEATMASKER" | python3 "$BIN/features_to_classbed.py" --kind repeatmasker --genome "$G" --alias "$A" - \
        | sort -k1,1 -k2,2n > "$out"
fi

# CenSat: primary classes (censat.class.bed, the file every other step reads), one row per record and secondary
# class (censat_secondary.class.bed, overlapping on purpose), and the per-record secondary-class set
# (censat.secondary_sets.tsv, never overlapping; for anything resolving a point to one record).
# Rebuilt whenever the source, the class map, the rules or the parser change: the derived labels must never
# outlive the annotation they came from (an annotation swap is silent otherwise).
CEN_P="$WORK/annot/censat.class.bed"
CEN_S="$WORK/annot/censat_secondary.class.bed"
CEN_T="$WORK/annot/censat.secondary_sets.tsv"
if [[ -z "$CENSAT" ]]; then
    log "no censat annotation configured; skipping"
    rm -f "$CEN_P" "$CEN_S" "$CEN_T" "$WORK/annot/censat.stamp"
else
    cen_stamp="src=$CENSAT;$(md5sum < "$CENSAT" | cut -c1-12);map=$(cat ${CENSAT_CLASS_MAP:+"$CENSAT_CLASS_MAP"} /dev/null | md5sum | cut -c1-12);rules=$(cat ${CENSAT_SECONDARY_RULES:+"$CENSAT_SECONDARY_RULES"} /dev/null | md5sum | cut -c1-12);sec=$CENSAT_SECONDARY;$(md5sum < "$BIN/censat_classes.py" | cut -c1-12)"
    if [[ ! -s "$CEN_P" || ! -s "$CEN_T" || "$(cat "$WORK/annot/censat.stamp" 2>/dev/null)" != "$cen_stamp" ]]; then
        log "preparing censat primary and secondary classes"
        rm -f "$WORK/annot/censat.stamp"
        mkdir -p "$WORK/annot/censat_classification"
        t=$(mktemp -d)
        to_bed "$CENSAT" | python3 "$BIN/censat_classes.py" - --genome "$G" --alias "$A" \
            --class-map "${CENSAT_CLASS_MAP:-}" --secondary-rules "${CENSAT_SECONDARY_RULES:-}" \
            --out-primary "$t/primary.bed" --out-secondary "$t/secondary.bed" --out-sets "$t/sets.tsv" \
            --report-prefix "$WORK/annot/censat_classification/censat" \
            $([[ "$CENSAT_SECONDARY" == "1" ]] || echo --allow-no-secondary)
        sort -k1,1 -k2,2n "$t/primary.bed" > "$CEN_P"
        sort -k1,1 -k2,2n "$t/secondary.bed" > "$CEN_S.tmp"
        { head -1 "$t/sets.tsv"; tail -n +2 "$t/sets.tsv" | sort -k1,1 -k2,2n; } > "$CEN_T"
        rm -rf "$t"
        if [[ "$CENSAT_SECONDARY" == "1" ]]; then
            [[ -s "$CEN_S.tmp" ]] || { log "ERROR: no CenSat secondary-class records were written"; exit 1; }
            mv "$CEN_S.tmp" "$CEN_S"
        else
            rm -f "$CEN_S.tmp" "$CEN_S"
        fi
        printf "%s\n" "$cen_stamp" > "$WORK/annot/censat.stamp"
    fi
fi

if [[ -n "$GENES_BED" ]]; then
    zcat -f "$GENES_BED" | rename_chroms genes \
        | awk 'BEGIN{FS=OFS="\t"} NR==FNR{ok[$1]=1;next} ($1 in ok) && $2 ~ /^[0-9]+$/ {print $1,$2,$3,($4==""?"gene":$4)}' "$G" - \
        | sort -k1,1 -k2,2n > "$WORK/annot/genes.bed"
fi
for which in include exclude; do
    src=$([[ $which == include ]] && echo "$INCLUDE_BED" || echo "$EXCLUDE_BED")
    [[ -n "$src" ]] || continue
    zcat -f "$src" | rename_chroms "${which}_bed" \
        | awk 'BEGIN{FS=OFS="\t"} NR==FNR{ok[$1]=1;next} ($1 in ok) && $2 ~ /^[0-9]+$/ {print $1,$2,$3}' "$G" - \
        | sort -k1,1 -k2,2n | bedtools merge > "$WORK/annot/$which.bed"
    [[ -s "$WORK/annot/$which.bed" ]] || { log "ERROR: ${which}_bed has no regions on genome chromosomes after renaming"; exit 1; }
done

printf "sample_id\tn_peaks\tmedian_width\tbp_covered\n" > "$WORK/peaks/peak_stats.tsv"
while IFS=$'\t' read -r s f; do
    peaks_to_bed5 "$s" "$f" > "$WORK/peaks/$s.bed5"
    # peaks on viral genomes or host_exclude contigs (e.g. chrM) are dropped like any other contig outside genome.sizes;
    # the main pipeline should not call any there, so say so if it did
    nx=$(rename_chroms "contig_check:$s" < "$f" | awk 'BEGIN{FS="\t"} FILENAME==ARGV[1] { if ($3 != "nuclear") x[$1]=1; next }
         ($1 in x) { n[$1]++ } END { for (c in n) printf "%s%s (%d)", (k++ ? ", " : ""), c, n[c] }' "$WORK/annot/contigs.tsv" -)
    [[ -z "$nx" ]] || log "WARNING: $s has peaks on excluded or viral contigs, left out of all analyses: $nx"
    { printf "chrom\tstart\tend\twidth\tsignal_value\tneglog10_p\tneglog10_q\n"; peaks_info "$s" "$f"; } > "$WORK/peaks/$s.info.tsv"
    b="$WORK/peaks/$s.bed5"
    [[ -s "$b" ]] || log "WARNING: $s has no peaks on genome chromosomes after renaming (see rename_log.tsv)"
    med=$(awk '{print $3-$2}' "$b" | sort -n | awk '{a[NR]=$1} END{ if (NR==0) print 0; else if (NR%2) print a[(NR+1)/2]; else print (a[NR/2]+a[NR/2+1])/2 }')
    printf "%s\t%s\t%s\t%s\n" "$s" "$(wc -l < "$b" | tr -d ' ')" "$med" "$(awk '{t+=$3-$2} END{print t+0}' "$b")" \
        >> "$WORK/peaks/peak_stats.tsv"
done < <(sample_col peaks_file)

# Consistency check: peaks and each annotation must share chromosomes, otherwise every overlap is 0
cut -f1 "$WORK"/peaks/*.bed5 2>/dev/null | sort -u > "$WORK/annot/peak_chroms.txt"
printf "annotation\tchroms_in_annotation\tchroms_with_peaks\tshared\n" > "$WORK/annot/chrom_overlap.tsv"
for f in "$WORK"/annot/{repeatmasker,censat}.class.bed "$WORK/annot/genes.bed"; do
    [[ -s "$f" ]] || continue
    cut -f1 "$f" | sort -u > "$f.chroms"
    sh=$(comm -12 "$f.chroms" "$WORK/annot/peak_chroms.txt" | wc -l | tr -d ' ')
    printf "%s\t%s\t%s\t%s\n" "$(basename "$f")" "$(wc -l < "$f.chroms" | tr -d ' ')" \
        "$(wc -l < "$WORK/annot/peak_chroms.txt" | tr -d ' ')" "$sh" >> "$WORK/annot/chrom_overlap.tsv"
    [[ "$sh" -gt 0 ]] || log "ERROR: $(basename "$f") shares no chromosome names with the peaks; add a chrom_alias file"
    rm -f "$f.chroms"
done
awk -F'\t' 'NR>1 && $4>0 { log_ = log_ sprintf("  %s: %d records, %d renamed, %d unrecognised %s\n", $1, $2, $3, $4, ($5 != "" ? "(e.g. " $5 ")" : "")) }
            END { if (log_ != "") printf "[step01] inputs with unrecognised chromosome names:\n%s", log_ > "/dev/stderr" }' "$WORK/annot/rename_log.tsv"
log "prepared $(($(wc -l < "$WORK/peaks/peak_stats.tsv") - 1)) peak sets; chromosome names: $(head -3 "$G" | cut -f1 | paste -sd, -), ..."
