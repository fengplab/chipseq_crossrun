#!/usr/bin/env bash
# Step 05: scan every sample with every motif family, and compare with known motifs.
#   work/scan/<s>.peaks.summary.tsv / .background.summary.tsv   prevalence in peaks vs genomic background
#   work/scan/<s>.peaks.spacing.tsv                              inter-site spacing histogram (standard windows)
#   work/scan/<s>.wide.spacing.tsv, <s>.wide.bed                 spacing in wider windows (motifs.spacing_flank only)
#   work/scan/<s>.peaks.sites.bed.gz                             genomic motif sites
#   work/scan/<s>.site_labels.tsv                                motif sites falling in repeat/censat labels
#   work/scan/<s>.family_sea.tsv                                 SEA of every family vs shuffled peak sequences
#   work/known/tomtom_reps_vs_known.tsv, tomtom_discovered_vs_known.tsv
#   work/known/sea/<s>.sea.tsv                                   SEA of every known motif per sample
#   work/known/known_motif_index.tsv
#   work/motifs/reps_vs_repeat_consensus.tsv                     (if repeat_consensus_fasta given)
#   work/scan/genome_sites.{by_censat,by_chrom,run_info}.tsv     genome-wide sites per family by CenSat class and
#                                                                chromosome, in and outside peaks (motifs.genome_sites)
#   work/bins/fimo/                                              the genome-wide FIMO scans (shared with step 17)
source "$1"; source "$(dirname "$0")/../bin/lib.sh"
FEATURE_SETS=""
for fs in repeatmasker censat censat_secondary; do
    if [[ "$fs" == "censat_secondary" && "${CENSAT_SECONDARY:-0}" != "1" ]]; then continue; fi
    if [[ -s "$WORK/annot/$fs.class.bed" ]]; then
        FEATURE_SETS="${FEATURE_SETS:+$FEATURE_SETS }$fs"
    else
        log "no $fs annotation (work/annot/$fs.class.bed is absent or empty): that feature set is skipped"
    fi
done
if [[ -z "$FEATURE_SETS" ]]; then
    log "ERROR: no annotation class file in $WORK/annot; run step 01 first"
    exit 1
fi
export FEATURE_SETS
log "feature sets: $FEATURE_SETS"
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
mkdir -p "$WORK/scan" "$WORK/known/sea"
REPS="$WORK/motifs/family_reps.meme"
FEAT="$WORK/motifs/family_rep_features.tsv"
[[ -s "$REPS" ]] || { log "run step 04 first"; exit 1; }

# best p-value FIMO can give each family (perfect match); families above fimo_thresh can never get a site
python3 "$ROOT/bin/motif_best_p.py" "$REPS" > "$WORK/motifs/family_best_p.tsv"
n_unscan=$(awk -F'\t' -v t="$FIMO_THRESH" 'NR > 1 && $3 + 0 > t + 0' "$WORK/motifs/family_best_p.tsv" | wc -l)
if (( n_unscan > 0 )); then
    log "NOTE: $n_unscan of $(($(wc -l < "$WORK/motifs/family_best_p.tsv") - 1)) motif families are too short or degenerate for FIMO to report any site at fimo_thresh = $FIMO_THRESH (best possible p-value is higher); they will have no sites (see work/motifs/family_best_p.tsv)"
fi

scan_sample() {
    set -euo pipefail
    local s="$1" q="$WORK/seqs/$1" o="$WORK/scan/$1"
    # rescan when the families or the sequences changed, or the results predate the current scan format
    if [[ ! -s "$o.background.summary.tsv" || "$REPS" -nt "$o.background.summary.tsv" || "$q.fa" -nt "$o.background.summary.tsv"
          || "$(cat "$o.scan_version" 2>/dev/null)" != "$SCAN_VERSION" ]]; then
        local pgc; pgc=$(pgc_flag fimo)
        for set in peaks background; do
            local fa="$q.fa" bed="$q.scan.bed"
            [[ $set == background ]] && { fa="$q.bg.fa"; bed="$q.bg.bed"; }
            # shellcheck disable=SC2086
            $MEME_PREFIX fimo --text --skip-matched-sequence $pgc --verbosity 1 --thresh "$FIMO_THRESH" "$REPS" "$fa" \
                | python3 "$ROOT/bin/summarize_fimo.py" --sample "$s" --set "$set" --scan-bed "$bed" \
                    --families "$FEAT" --spacing-max "$SPACING_MAX" --out "$o.$set"
        done
        printf "%s\n" "$SCAN_VERSION" > "$o.scan_version"
    fi
    # Wide-window spacing scan (motifs.spacing_flank set): a separate FIMO scan of wider windows, used ONLY for site
    # spacing (Figure 2c, *_wide columns of table02e). Prevalence, sites, SEA and the models keep the standard windows.
    if [[ -n "$SPACING_FLANK" ]]; then
        local w="$o.wide" b5="$WORK/peaks/$1.bed5"
        local wstamp="v=$SCAN_VERSION;flank=$SPACING_FLANK;spacing_max=$SPACING_MAX"
        if [[ ! -s "$w.spacing.tsv" || "$REPS" -nt "$w.spacing.tsv" || "$b5" -nt "$w.spacing.tsv"
              || "$(cat "$w.stamp" 2>/dev/null)" != "$wstamp" ]]; then
            rm -f "$w.stamp"
            # Window = the peak, extended to at least summit +/- spacing_flank (bed5 column 5 = summit as an absolute
            # 0-based position, or the peak midpoint when the peak file has no summit). Everything here is BED
            # (0-based, half-open) on both sides, so no coordinate conversion is applied; _clip trims to contig ends.
            # Overlapping or touching windows of one sample are merged, so a site pair is never counted twice.
            awk -v f="$SPACING_FLANK" 'BEGIN{FS=OFS="\t"} {
                    st = $5 - f; if (st > $2) st = $2; if (st < 0) st = 0
                    en = $5 + f; if (en < $3) en = $3
                    print $1, st, en }' "$b5" \
                | _clip | sort -k1,1 -k2,2n | bedtools merge -i stdin \
                | awk -v s="$1" 'BEGIN{FS=OFS="\t"} { print $1, $2, $3, s "|wide_" NR }' > "$w.bed.tmp"
            local n_pk n_w
            n_pk=$(wc -l < "$b5"); n_w=$(wc -l < "$w.bed.tmp")
            if (( n_pk > 0 && n_w == 0 )); then
                log "ERROR: $1: $n_pk peaks gave no wide spacing windows"; return 1
            fi
            getfasta_canonical "$w.bed.tmp" "$w.fa.tmp"
            local pgcw; pgcw=$(pgc_flag fimo)
            # shellcheck disable=SC2086
            $MEME_PREFIX fimo --text --skip-matched-sequence $pgcw --verbosity 1 --thresh "$FIMO_THRESH" "$REPS" "$w.fa.tmp" \
                | python3 "$ROOT/bin/summarize_fimo.py" --sample "$1" --set peaks --spacing-only --scan-bed "$w.bed.tmp" \
                    --families "$FEAT" --spacing-max "$SPACING_MAX" --out "$w"
            mv "$w.bed.tmp" "$w.bed"
            rm -f "$w.fa.tmp"
            printf "%s\n" "$wstamp" > "$w.stamp"
            log "wide spacing windows: $1: $n_pk peaks -> $n_w merged windows (summit +/- $SPACING_FLANK bp)"
        fi
    fi
    # Family representatives vs shuffled copies of the same peaks (SEA's default control, the same kind of
    # control XSTREME used to discover the motifs). --thresh 1e6 reports every family, significant or not.
    if [[ ! -s "$o.family_sea.tsv" || "$REPS" -nt "$o.family_sea.tsv" || "$q.fa" -nt "$o.family_sea.tsv" ]]; then
        # shellcheck disable=SC2046
        if ! $MEME_PREFIX sea --text $(pgc_flag sea) --p "$q.fa" --m "$REPS" --thresh 1e6 --verbosity 1 > "$o.family_sea.tsv.tmp" 2> "$o.family_sea.log"; then
            log "ERROR: SEA (motif families) failed for $s; see $o.family_sea.log"; tail -5 "$o.family_sea.log" >&2; return 1
        fi
        grep -q "^RANK" "$o.family_sea.tsv.tmp" || { log "ERROR: SEA (motif families) output for $s has no header"; return 1; }
        mv "$o.family_sea.tsv.tmp" "$o.family_sea.tsv"
    fi
    # motif sites (midpoint) in repeat / censat labels. A site midpoint lies in exactly one CenSat record, so
    # under censat_secondary it is counted once per secondary class of that record (not mutually exclusive);
    # that feature set's ANY row counts sites in a record that has at least one secondary class.
    printf "sample_id\tfamily_id\tfeature_set\tlabel\tn_sites\n" > "$o.site_labels.tsv"
    for fs in $FEATURE_SETS; do
        local cb="$WORK/annot/$fs.class.bed"
        [[ -s "$cb" ]] || continue
        zcat "$o.peaks.sites.bed.gz" \
            | awk 'BEGIN{FS=OFS="\t"} { m=int(($2+$3)/2); print $1, m, m+1, $4 }' | sort -k1,1 -k2,2n \
            | isect_sorted -b "$cb" -wa -wb -sorted -g "$(genome_file)" \
            | awk -v s="$s" -v fs="$fs" 'BEGIN{FS=OFS="\t"}
                { k=$1 SUBSEP $2 SUBSEP $4 SUBSEP $8; if (!(k in seen)) { seen[k]=1; n[$4 SUBSEP $8]++ }
                  a=$1 SUBSEP $2 SUBSEP $4; if (!(a in any)) { any[a]=1; na[$4]++ } }
                END { for (k in n) { split(k,p,SUBSEP); print s, p[1], fs, p[2], n[k] }
                      for (f in na) print s, f, fs, "ANY", na[f] }' >> "$o.site_labels.tsv"
    done
    # SEA with every known motif (same databases for every sample).
    # --text writes sea.tsv to stdout and skips the HTML report, so a broken/missing MEME HTML template
    # ("FATAL: Template does not contain data section") cannot prevent the results from being written.
    if [[ -n "$KNOWN_DBS" && ( ! -s "$WORK/known/sea/$s.sea.tsv" || "$q.fa" -nt "$WORK/known/sea/$s.sea.tsv" ) ]]; then
        local m_args="" ctrl=""
        for d in $KNOWN_DBS; do m_args="$m_args --m $d"; done
        [[ "$SEA_CONTROL" == "genomic" ]] && ctrl="--n $q.bg.fa"
        # shellcheck disable=SC2046
        if ! $MEME_PREFIX sea --text $(pgc_flag sea) --p "$q.fa" $ctrl $m_args --verbosity 1 > "$WORK/known/sea/$s.sea.tsv.tmp" 2> "$WORK/known/sea/$s.sea.log"; then
            log "ERROR: SEA failed for $s; see $WORK/known/sea/$s.sea.log"
            tail -5 "$WORK/known/sea/$s.sea.log" >&2
            return 1
        fi
        if ! grep -q "^RANK" "$WORK/known/sea/$s.sea.tsv.tmp"; then
            log "ERROR: SEA output for $s has no results header; see $WORK/known/sea/$s.sea.log"
            return 1
        fi
        mv "$WORK/known/sea/$s.sea.tsv.tmp" "$WORK/known/sea/$s.sea.tsv"
    fi
    log "scanned $s"
}
export -f scan_sample
export ROOT REPS FEAT
genome_file >/dev/null
if [[ -n "$SPACING_FLANK" ]]; then
    # the wide windows must hold two sites spacing_max apart: window >= 2 x flank, site pair needs spacing + motif width
    max_w=$(awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) if ($i == "width") c = i; next } $c + 0 > m { m = $c + 0 } END { print m + 0 }' "$FEAT")
    if (( 2 * SPACING_FLANK < SPACING_MAX + max_w )); then
        log "NOTE: spacing windows are at least $((2 * SPACING_FLANK)) bp, but spacing_max ($SPACING_MAX) plus the longest family motif ($max_w bp) is $((SPACING_MAX + max_w)) bp: spacings near spacing_max can only come from wider peaks"
    fi
else
    # off: remove wide-window results of an earlier run so they cannot be mistaken for current ones
    rm -f "$WORK"/scan/*.wide.spacing.tsv "$WORK"/scan/*.wide.bed "$WORK"/scan/*.wide.stamp
fi
# Known-motif results are cached; invalidate them when the databases change (path or content)
DB_SIG=""
if [[ -n "$KNOWN_DBS" ]]; then
    DB_SIG=$(for d in $KNOWN_DBS; do printf "%s %s\n" "$(md5sum < "$d" | cut -d' ' -f1)" "$d"; done)
    if [[ -f "$WORK/known/sea/dbs.sig" && "$(cat "$WORK/known/sea/dbs.sig")" != "$DB_SIG" ]]; then
        log "known-motif databases changed: recomputing SEA known-motif results for every sample"
        rm -f "$WORK"/known/sea/*.sea.tsv
    fi
    printf "%s\n" "$DB_SIG" > "$WORK/known/sea/dbs.sig"
fi
# Step 01's per-sample files have to be there before any scan: without them the first failure is an awk error
# deep in one parallel task, which is hard to read and leaves the other samples half scanned.
missing=()
while read -r s _; do
    [[ -s "$WORK/seqs/$s.fa" ]] || missing+=("work/seqs/$s.fa (step 03)")
    if [[ -n "$SPACING_FLANK" ]]; then
        [[ -s "$WORK/peaks/$s.bed5" ]] || missing+=("work/peaks/$s.bed5 (step 01)")
    fi
done < <(sample_col sample_id)
if (( ${#missing[@]} )); then
    log "ERROR: ${#missing[@]} input file(s) of earlier steps are missing; rerun those steps before step 05:"
    printf '  %s\n' "${missing[@]}" >&2
    exit 1
fi

cut -f1 <(sample_col peaks_file) | xargs -P "$THREADS" -I{} bash -c 'scan_sample "$@"' _ {}

if [[ -n "$KNOWN_DBS" ]]; then
    # every sample must have SEA results, otherwise the known-motif tables would be silently incomplete
    missing_sea=$(cut -f1 <(sample_col peaks_file) | while read -r s; do [[ -s "$WORK/known/sea/$s.sea.tsv" ]] || echo "$s"; done)
    if [[ -n "$missing_sea" ]]; then
        log "ERROR: SEA results missing for: $(echo $missing_sea | tr ' ' ',')"
        exit 1
    fi
    python3 "$ROOT/bin/meme_index.py" $KNOWN_DBS > "$WORK/known/known_motif_index.tsv"
    # Tomtom vs known databases is slow; reuse earlier results when the databases have not changed
    stamp="$WORK/known/tomtom_dbs.sig"
    tt1="$WORK/known/tomtom_reps_vs_known.tsv"; tt2="$WORK/known/tomtom_discovered_vs_known.tsv"
    if [[ -s "$tt1" && -s "$tt2" && ! -f "$stamp" && -f "$WORK/known/tomtom_dbs.txt" \
          && "$(cat "$WORK/known/tomtom_dbs.txt")" == "$KNOWN_DBS" ]]; then
        printf "%s\n" "$DB_SIG" > "$stamp"   # results from an earlier version of the bundle with the same files: adopt them
    fi
    if [[ -s "$tt1" && -s "$tt2" && -f "$stamp" && "$(cat "$stamp")" == "$DB_SIG" \
          && ! "$WORK/motifs/family_reps.meme" -nt "$tt1" && ! "$WORK/motifs/all_discovered.meme" -nt "$tt2" ]]; then
        log "Tomtom vs known databases: reusing existing results (delete $WORK/known/tomtom_*.tsv to force a rerun)"
    else
        log "Tomtom: family representatives and all discovered motifs vs known databases"
        $MEME_PREFIX tomtom -no-ssc -text -verbosity 1 -min-overlap 5 -dist pearson -evalue -thresh 1 \
            "$REPS" $KNOWN_DBS > "$tt1.tmp" && mv "$tt1.tmp" "$tt1"
        $MEME_PREFIX tomtom -no-ssc -text -verbosity 1 -min-overlap 5 -dist pearson -evalue -thresh 1 \
            "$WORK/motifs/all_discovered.meme" $KNOWN_DBS > "$tt2.tmp" && mv "$tt2.tmp" "$tt2"
        printf "%s\n" "$DB_SIG" > "$stamp"
    fi
else
    log "no known_motif_dbs configured: known-motif comparisons skipped"
fi

if [[ -n "$REPEAT_CONSENSUS_FASTA" ]]; then
    log "scanning repeat consensus sequences with family representatives"
    # shellcheck disable=SC2046
    $MEME_PREFIX fimo --text --skip-matched-sequence $(pgc_flag fimo) --verbosity 1 --thresh "$FIMO_THRESH" "$REPS" "$REPEAT_CONSENSUS_FASTA" \
        > "$WORK/motifs/reps_vs_repeat_consensus.tsv"
fi

# Inverted repeats (inverted_repeats.enabled): EMBOSS einverted on the peak windows, a dinucleotide-preserving
# shuffle of each window (paired with it) and the genomic background windows. Independent of the motif families.
ir_sample() {
    set -euo pipefail
    local s="$1" q="$WORK/seqs/$1" o="$WORK/scan/$1"
    local stamp="match=$IR_MATCH;mismatch=$IR_MISMATCH;gap=$IR_GAP;threshold=$IR_THRESHOLD;span=$IR_MAXREPEAT;trimers=$IR_MIN_TRIMERS;seed=$IR_SEED;cmd=$IR_COMMAND"
    if [[ -s "$o.ir_summary.tsv" && ! "$q.fa" -nt "$o.ir_summary.tsv" && ! "$q.bg.fa" -nt "$o.ir_summary.tsv"
          && "$(cat "$o.ir.stamp" 2>/dev/null)" == "$stamp" ]]; then return 0; fi
    rm -f "$o.ir.stamp"
    local t="$WORK/scan/ir_tmp_$s"; rm -rf "$t"; mkdir -p "$t"
    # same composition (dinucleotides) as each window; fasta-shuffle-letters appends "_shuf" to every name
    $MEME_PREFIX fasta-shuffle-letters -kmer 2 -dna -seed "$IR_SEED" -copies 1 -tag _shuf "$q.fa" > "$t/shuffled.fa"
    python3 "$ROOT/bin/inverted_repeats.py" --sample "$s" --set peaks "$q.fa" "$q.scan.bed" \
        --set shuffled "$t/shuffled.fa" "$q.scan.bed" --set background "$q.bg.fa" "$q.bg.bed" --strip-suffix _shuf \
        --einverted "$IR_COMMAND" --match "$IR_MATCH" --mismatch "$IR_MISMATCH" --gap "$IR_GAP" \
        --threshold "$IR_THRESHOLD" --maxrepeat "$IR_MAXREPEAT" --min-trimers "$IR_MIN_TRIMERS" \
        --censat "$WORK/annot/censat.class.bed" --tmp "$t" --out "$o"
    rm -rf "$t"
    printf "%s\n" "$stamp" > "$o.ir.stamp"
}
export -f ir_sample
if [[ -n "$IR_ENABLED" ]]; then
    [[ -s "$WORK/annot/censat.class.bed" ]] || { log "ERROR: $WORK/annot/censat.class.bed missing (step 01)"; exit 1; }
    log "inverted repeats ($IR_COMMAND: match $IR_MATCH, mismatch $IR_MISMATCH, gap $IR_GAP, score >= $IR_THRESHOLD, span <= $IR_MAXREPEAT bp) in peak windows, their dinucleotide shuffles and genomic background windows"
    while read -r s _; do printf "%s\n" "$s"; done < <(sample_col sample_id) | xargs -P "$THREADS" -I{} bash -c 'ir_sample "$@"' _ {}
else
    rm -f "$WORK"/scan/*.ir_summary.tsv "$WORK"/scan/*.ir_windows.tsv "$WORK"/scan/*.ir_list.tsv.gz "$WORK"/scan/*.ir.stamp
fi

# Genome-wide motif sites (motifs.genome_sites): every family representative is scanned over the whole genome with
# FIMO (bin/genome_fimo.sh; cached per motif, genome and fimo_thresh, and reused by step 17), then counted by CenSat
# class and by chromosome, in and outside the peaks of any sample (bin/genome_sites.py; site midpoints, BED rules).
GS="$WORK/scan/genome_sites"
if [[ -n "${GENOME_SITES:-}" ]]; then
    [[ -s "$WORK/annot/censat.class.bed" ]] || { log "ERROR: $WORK/annot/censat.class.bed missing (step 01)"; exit 1; }
    bash "$ROOT/bin/genome_fimo.sh" "$1"
    peak_files=()
    while read -r s _; do
        [[ -s "$WORK/peaks/$s.bed5" ]] || { log "ERROR: $WORK/peaks/$s.bed5 missing (step 01)"; exit 1; }
        peak_files+=("$WORK/peaks/$s.bed5")
    done < <(sample_col sample_id)
    gs_sec=()
    if [[ "${CENSAT_SECONDARY:-0}" == "1" ]]; then
        [[ -s "$WORK/annot/censat.secondary_sets.tsv" ]] || { log "ERROR: $WORK/annot/censat.secondary_sets.tsv missing (step 01)"; exit 1; }
        gs_sec=(--censat-secondary-sets "$WORK/annot/censat.secondary_sets.tsv")
    fi
    stamp="$(md5sum < "$WORK/bins/fimo/families.tsv" | cut -c1-12);$(md5sum < "$WORK/annot/censat.class.bed" | cut -c1-12);sec=$CENSAT_SECONDARY:$(cat ${gs_sec[@]+"$WORK/annot/censat.secondary_sets.tsv"} /dev/null | md5sum | cut -c1-12);$(cat "${peak_files[@]}" | md5sum | cut -c1-12);$HOST_EXCLUDE;$(md5sum < "$ROOT/bin/genome_sites.py" | cut -c1-12)"
    if [[ ! -s "$GS.by_censat.tsv" || ! -f "$GS.stamp" || "$(cat "$GS.stamp")" != "$stamp" ]]; then
        log "genome-wide sites by CenSat class and chromosome ($(($(wc -l < "$WORK/bins/fimo/families.tsv") - 1)) families, ${#peak_files[@]} peak files)"
        # shellcheck disable=SC2086
        python3 "$ROOT/bin/genome_sites.py" --families "$WORK/bins/fimo/families.tsv" --sizes "$WORK/annot/genome.sizes" \
            --alias "$WORK/annot/chrom_alias.tsv" --censat "$WORK/annot/censat.class.bed" \
            ${gs_sec[@]+"${gs_sec[@]}"} \
            --peaks "${peak_files[@]}" \
            --exclude $HOST_EXCLUDE --out "$GS"
        printf "%s\n" "$stamp" > "$GS.stamp"
    else
        log "genome-wide sites: reusing $GS.*"
    fi
else
    rm -f "$GS".by_censat.tsv "$GS".by_censat_secondary.tsv "$GS".by_chrom.tsv "$GS".run_info.tsv "$GS".stamp   # off: no stale tables
fi

# Co-occupancy modules of the final families (motifs.family_cooccupancy_mode: modules): families are grouped, never
# merged. motifs.family_modules.method:
#   leiden   (default) combined evidence per pair (bin/module_evidence.py: shared 1-kb bins and shared CenSat records,
#            each corrected for chance sharing, fixed offset between sites, wide-window spacing periodicity, Tomtom
#            similarity), Leiden at the most stable resolution
#            over genome-block resamples, secondary memberships (R/module_cluster.R)
#   linkage  the earlier rule: site co-occupancy in the peak windows, average linkage cut at family_cooccupancy_min
MODS="$WORK/motifs/family_modules.tsv"
MOD_EXTRA=("$WORK/motifs/family_module_sweep.tsv" "$WORK/motifs/family_module_layout.tsv" "$WORK/motifs/family_module_overlap.tsv")
## The modules group the families, so a QC-fail sample must not help decide the grouping (config
## qc_exclude.module_clustering). Its own scans and its motif-site prevalence are kept: only the evidence that
## clusters families is filtered here.
qc_report module_clustering sample_id
site_files=()
while read -r s _; do
    if [[ -s "$WORK/scan/$s.peaks.sites.bed.gz" ]]; then site_files+=("$WORK/scan/$s.peaks.sites.bed.gz"); fi
done < <(qc_samples module_clustering sample_id)
if [[ "$FAMILY_COOCC_MODE" == "modules" && "${FAMILY_MODULES_METHOD:-leiden}" == "leiden" ]]; then
    bash "$ROOT/bin/genome_fimo.sh" "$1"                               # cached; shared with the genome-site tables
    spc=()
    if [[ -z "${SPACING_FLANK:-}" ]]; then
        log "WARNING: motifs.spacing_flank is not set: module periodicity uses the standard peak-window spacing"
    fi
    while read -r s _; do                      # per sample, not a glob: the same QC filter as the site files
        f="$WORK/scan/$s.$([[ -n "${SPACING_FLANK:-}" ]] && echo wide || echo peaks).spacing.tsv"
        if [[ -s "$f" ]]; then spc+=("$f"); fi
    done < <(qc_samples module_clustering sample_id)
    EV="$WORK/motifs/module_evidence"
    cen_args=()
    if [[ ",$FM_WEIGHTS," == *",censat=0,"* || ",$FM_WEIGHTS," == *",censat=0.0,"* ]]; then
        log "module evidence: CenSat weight 0: no CenSat-record evidence"
    else
        [[ -s "$WORK/annot/censat.class.bed" ]] || { log "ERROR: $WORK/annot/censat.class.bed missing (step 01), needed for the CenSat module evidence (motifs.family_modules.weights.censat > 0)"; exit 1; }
        cen_args=(--censat "$WORK/annot/censat.class.bed" --min-censat-intervals "$FM_MIN_CENSAT_RECORDS")
    fi
    stamp="$(md5sum < "$WORK/bins/fimo/families.tsv" | cut -c1-12);$(cat ${spc[@]+"${spc[@]}"} /dev/null | md5sum | cut -c1-12);$(md5sum < "$WORK/motifs/tomtom_all_vs_all.tsv" | cut -c1-12);$(md5sum < "$FEAT" | cut -c1-12);$FM_WEIGHTS;$FM_BIN;$FM_MIN_CENSAT_RECORDS;$(cat ${cen_args[@]+"$WORK/annot/censat.class.bed"} /dev/null | md5sum | cut -c1-12);$FM_OFFSET_WINDOW;$FM_OFFSET_MAX_SITES;$FM_MIN_OFFSET_PAIRS;$FM_MIN_SPACINGS;$FM_BLOCK;$FM_RESAMPLES;$FM_SEED;$FAMILY_COOCC_OVERLAP;$FAMILY_COOCC_CONTAINMENT;$FAMILY_COOCC_FLOOR;$FAMILY_EVALUE;$HOST_EXCLUDE;$(cat "$ROOT/bin/module_evidence.py" "$ROOT/bin/cooccupancy.py" | md5sum | cut -c1-12)"
    if [[ ! -s "$EV.pairs.tsv" || ! -f "$EV.stamp" || "$(cat "$EV.stamp")" != "$stamp" ]]; then
        log "module evidence: shared $FM_BIN-bp bins${cen_args[@]+ and CenSat records}, fixed offset (window $FM_OFFSET_WINDOW bp), periodicity (${#spc[@]} spacing files), Tomtom; $FM_RESAMPLES resamples of $FM_BLOCK bp blocks; weights $FM_WEIGHTS"
        # shellcheck disable=SC2086
        python3 "$ROOT/bin/module_evidence.py" --families "$WORK/bins/fimo/families.tsv" --sizes "$WORK/annot/genome.sizes" \
            --alias "$WORK/annot/chrom_alias.tsv" --exclude $HOST_EXCLUDE --features "$FEAT" \
            --tomtom "$WORK/motifs/tomtom_all_vs_all.tsv" --family-evalue "$FAMILY_EVALUE" --spacing ${spc[@]+"${spc[@]}"} \
            --peak-sites ${site_files[@]+"${site_files[@]}"} --overlap "$FAMILY_COOCC_OVERLAP" --containment "$FAMILY_COOCC_CONTAINMENT" \
            --floor "$FAMILY_COOCC_FLOOR" --offset-window "$FM_OFFSET_WINDOW" --offset-max-sites "$FM_OFFSET_MAX_SITES" \
            --min-offset-pairs "$FM_MIN_OFFSET_PAIRS" --min-spacings "$FM_MIN_SPACINGS" --block "$FM_BLOCK" \
            --resamples "$FM_RESAMPLES" --weights "$FM_WEIGHTS" --seed "$FM_SEED" --bin "$FM_BIN" \
            ${cen_args[@]+"${cen_args[@]}"} --out "$EV"
        printf "%s\n" "$stamp" > "$EV.stamp"
    else
        log "module evidence: reusing $EV.*"
    fi
    Rscript "$ROOT/R/module_cluster.R" "$CONFIG_YAML" "$EV" "$WORK/motifs"
elif [[ "$FAMILY_COOCC_MODE" == "modules" && -n "${FAMILY_COOCC_MIN:-}" ]]; then
    [[ ${#site_files[@]} -gt 0 ]] || { log "ERROR: no site files for the co-occupancy modules"; exit 1; }
    rm -f "${MOD_EXTRA[@]}"
    log "co-occupancy modules of the families (linkage; similarity >= $FAMILY_COOCC_MIN; containment rule ${FAMILY_COOCC_CONTAINMENT}, 0 = off; floor ${FAMILY_COOCC_FLOOR})"
    python3 "$ROOT/bin/cooccupancy.py" modules --families "$WORK/motifs/families.tsv" --sites "${site_files[@]}" \
        --threshold "$FAMILY_COOCC_MIN" --overlap "$FAMILY_COOCC_OVERLAP" \
        --containment "$FAMILY_COOCC_CONTAINMENT" --floor "$FAMILY_COOCC_FLOOR" \
        --pairs-out "$WORK/motifs/family_module_pairs.tsv" --out "$MODS"
else
    rm -f "$MODS" "$WORK/motifs/family_module_pairs.tsv" "${MOD_EXTRA[@]}"   # off: no stale modules from an earlier run
fi

