#!/usr/bin/env bash
# bin/consensus_peaks.py: the anchor rule, the two support definitions, and the input assertions.
# Usage: bash tests/test_consensus_peaks.sh [outdir]
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
O="${1:-$(mktemp -d)}"; rm -rf "$O"; mkdir -p "$O/peaks"
C="$ROOT/bin/consensus_peaks.py"
ok() { if eval "$2"; then echo "  ok: $1"; else echo "FAIL: $1"; exit 1; fi; }

printf 'chr1\t1000000\nchr2\t1000000\n' > "$O/sizes"
printf 'sample_id\tvirus\n' > "$O/meta.tsv"
for s in A B C D; do printf '%s\tIAV\n' "$s" >> "$O/meta.tsv"; done
printf 'E\tHSV1\n' >> "$O/meta.tsv"
printf '%s\n' A B C D E > "$O/samples.txt"

# peak() sample chrom start end summit signal -> appends to that sample's bed5 and info
peak() {
    printf '%s\t%s\t%s\t%s|p%s\t%s\n' "$2" "$3" "$4" "$1" "$RANDOM" "$5" >> "$O/peaks/$1.bed5"
    printf '%s\t%s\t%s\t%s\t%s\tNA\t5.0\n' "$2" "$3" "$4" "$(($4 - $3))" "$6" >> "$O/peaks/$1.info.tsv"
}
hdr() { printf 'chrom\tstart\tend\twidth\tsignal_value\tneglog10_p\tneglog10_q\n' > "$O/peaks/$1.info.tsv"; }
for s in A B C D; do hdr "$s"; done            # E has no peak file at all

# 1. one locus, three samples: summits 40 bp apart
peak A chr1 10000 10300 10100 9.0; peak B chr1 10050 10350 10140 7.0; peak C chr1 9900 10400 10060 5.0
# 2. a tiled satellite array: one summit per sample, each 140 bp from the previous one
peak A chr1 50000 50200 50100 3.0; peak B chr1 50140 50340 50240 3.0
peak C chr1 50280 50480 50380 3.0; peak D chr1 50420 50620 50520 3.0
# 3. sample A twice inside one window
peak A chr1 60000 60200 60100 4.0; peak A chr1 60100 60300 60160 4.0
# 4. B's peak covers A's summit but B's own summit is 3 kb away
peak A chr2 20000 20200 20100 8.0; peak B chr2 19000 23000 22000 2.0

run() { python3 "$C" --peaks-dir "$O/peaks" --samples "$O/samples.txt" --metadata "$O/meta.tsv" \
    --sizes "$O/sizes" --condition-vars virus --radius "${2:-150}" --out-prefix "$1" 2> "$1.log"; }
run "$O/r150"
S="$O/support.tsv"; gzip -dc "$O/r150.peak_support.tsv.gz" > "$S"
f() { awk -v s="$1" -v p="$2" -v c="$3" 'BEGIN{FS=OFS="\t"} NR==1{for(i=1;i<=NF;i++)h[$i]=i;next} $h["sample_id"]==s && $h["summit"]==p {print $h[c]}' "$S"; }

ok "the shared locus gives every member 2 supporting samples" \
   "[[ \$(f A 10100 n_support) -eq 2 && \$(f B 10140 n_support) -eq 2 && \$(f C 10060 n_support) -eq 2 ]]"
ok "the supporting samples are named" "[[ \$(f A 10100 supporting_samples) == 'B,C' ]]"
ok "the nearest supporting summit is the closer of the two" "[[ \$(f A 10100 nearest_support_bp) -eq 40 ]]"
ok "support spanning one condition counts one condition" "[[ \$(f A 10100 n_conditions) -eq 1 ]]"
ok "support_fraction is over the other eligible samples, E included" \
   "[[ \$(f A 10100 support_fraction) == 0.5 ]]"

# the tiled array must not chain: A+B and C+D, never one cluster of four
ok "a tiled array does not chain into one consensus peak" "[[ \$(f A 50100 n_samples) -eq 2 ]]"
ok "the array's later summits open their own cluster" "[[ \$(f D 50520 n_samples) -eq 2 ]]"
ok "the two halves of the array are different consensus peaks" \
   "[[ \$(f A 50100 consensus_peak_id) != \$(f C 50380 consensus_peak_id) ]]"

ok "a second peak from the same sample opens a new consensus peak" \
   "[[ \$(f A 60100 consensus_peak_id) != \$(f A 60160 consensus_peak_id) ]]"
ok "a sample never supports itself" "[[ \$(f A 60100 n_support) -eq 0 ]]"

ok "a far-off summit is not support" "[[ \$(f A 20100 n_support) -eq 0 ]]"
ok "but a peak covering the summit is covering support" "[[ \$(f A 20100 n_support_covering) -eq 1 ]]"
ok "covering support excludes the peak's own sample" "[[ \$(f B 22000 n_support_covering) -eq 0 ]]"

ok "a sample with no peak file is reported" "grep -q 'have no peak file' '$O/r150.log'"
ok "rank_in_sample follows signal" "[[ \$(f A 10100 rank_in_sample) -eq 1 ]]"
ok "the summit is recorded as a real summit" "[[ \$(f A 10100 summit_is_midpoint) == no ]]"

ok "the consensus table names the strongest member" \
   "awk -F'\t' 'NR>1 && \$3==10100 {exit !(\$5==\"A\" && \$8==3)}' '$O/r150.peaks.tsv'"
ok "it summarises signal across the members" \
   "awk -F'\t' 'NR>1 && \$3==10100 {exit !(\$11==7 && \$12==5 && \$13==9)}' '$O/r150.peaks.tsv'"
ok "one summit BED line per consensus peak" \
   "[[ \$(wc -l < '$O/r150.summits.bed') -eq \$(( \$(wc -l < '$O/r150.peaks.tsv') - 1 )) ]]"
ok "the sensitivity table covers the requested radii" \
   "[[ \$(awk 'NR>1' '$O/r150.sensitivity.tsv' | wc -l) -eq 5 ]]"
ok "a wider radius never finds less support" \
   "awk -F'\t' 'NR>1{v[\$1]=\$3} END{exit !(v[500]>=v[50])}' '$O/r150.sensitivity.tsv'"

# a tighter radius splits the shared locus
run "$O/r30" 30
gzip -dc "$O/r30.peak_support.tsv.gz" > "$S"
ok "at 30 bp the 40 bp summit is no longer support" "[[ \$(f A 10100 n_support) -eq 0 ]]"
gzip -dc "$O/r150.peak_support.tsv.gz" > "$S"

# ---- the input assertions ----------------------------------------------------------------------
# the command must fail: its status is consumed here so that pipefail does not fail the assertion itself
errmsg() { local out; if out=$("$@" 2>&1); then echo "UNEXPECTED SUCCESS"; else printf '%s' "$out" | tail -1; fi; }
bad() { errmsg python3 "$C" --peaks-dir "$O/bad" --samples "$O/s1.txt" --metadata "$O/meta.tsv" \
    --sizes "$O/sizes" --out-prefix "$O/bad/out"; }
mkdir -p "$O/bad"; printf 'A\n' > "$O/s1.txt"
hdr_b() { printf 'chrom\tstart\tend\twidth\tsignal_value\tneglog10_p\tneglog10_q\n' > "$O/bad/A.info.tsv"; }

printf 'chr1\t100\t200\tA|p1\t900\n' > "$O/bad/A.bed5"; hdr_b
ok "a summit outside its peak is an error" "bad | grep -q 'is outside'"

printf 'chr9\t100\t200\tA|p1\t150\n' > "$O/bad/A.bed5"; hdr_b
ok "a peak on an unknown contig is an error" "bad | grep -q 'not in'"

printf 'chr1\t100\t200\tA|p1\t150\n' > "$O/bad/A.bed5"; hdr_b
printf 'chr1\t100\t200\t100\t5\tNA\t5\nchr1\t100\t200\t100\t7\tNA\t5\n' >> "$O/bad/A.info.tsv"
ok "a repeated interval in the info table is an error" "bad | grep -q 'appears twice'"

rm -f "$O/bad/A.bed5" "$O/bad/A.info.tsv"
ok "no peaks at all is an error" "bad | grep -q 'no peaks in any eligible sample'"

: > "$O/empty.txt"
ok "an empty sample list is an error" \
   "errmsg python3 '$C' --peaks-dir '$O/peaks' --samples '$O/empty.txt' --metadata '$O/meta.tsv' \
      --sizes '$O/sizes' --out-prefix '$O/e' | grep -q 'no samples'"

printf 'Z\n' > "$O/s2.txt"
ok "a sample missing from the metadata is an error" \
   "errmsg python3 '$C' --peaks-dir '$O/peaks' --samples '$O/s2.txt' --metadata '$O/meta.tsv' \
      --sizes '$O/sizes' --out-prefix '$O/e' | grep -q 'has no row for Z'"

# ---- the report layer: R/40_regions.R joins the annotation onto the tool's own output -----------
if command -v Rscript > /dev/null; then
    mkdir -p "$O/out/work/regions"
    cp "$O"/r150.peak_support.tsv.gz "$O/out/work/regions/consensus.peak_support.tsv.gz"
    for f in peaks sensitivity; do cp "$O/r150.$f.tsv" "$O/out/work/regions/consensus.$f.tsv"; done
    cp "$O/meta.tsv" "$O/out/work/samples.tsv"
    printf 'consensus_peak_id\tfeature_set\tlabel\n' > "$O/out/work/regions/consensus_labels.tsv"
    cp1=$(awk -F'\t' 'NR==2{print $1}' "$O/r150.peaks.tsv")
    printf '%s\tcensat\thor\n%s\tcensat_secondary\thor_active\n' "$cp1" "$cp1" \
        >> "$O/out/work/regions/consensus_labels.tsv"
    printf 'consensus_peak_id\tn_input_peak_sets\n%s\t1\n' "$cp1" > "$O/out/work/regions/consensus_input_overlap.tsv"
    printf 'chrom\tstart\tend\tregion_id\tn_samples\tsamples\nchr1\t10000\t10400\tR1\t3\tA,B,C\n' \
        > "$O/out/work/regions/merged_regions.tsv"
    printf 'outdir: %s/out\ncondition_vars: [virus]\nupset_group_var: virus\nregions:\n  top_n: 5\n  bin_size: 100000\n  consensus_radius: 150\n' "$O" > "$O/r.yaml"
    Rscript "$ROOT/R/40_regions.R" "$O/r.yaml" > "$O/r.log" 2>&1 || { cat "$O/r.log"; exit 1; }
    T="$O/out/tables"
    ok "the consensus-peak table has one row per consensus peak" \
       "[[ \$(wc -l < '$T/table06e_consensus_peaks.tsv') -eq \$(wc -l < '$O/r150.peaks.tsv') ]]"
    ok "the per-peak table keeps every peak" \
       "[[ \$(wc -l < '$T/table06f_peak_support.tsv') -eq \$(gzip -dc '$O/r150.peak_support.tsv.gz' | wc -l) ]]"
    ok "the annotation of its consensus peak is joined onto each peak" \
       "awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[\$i]=i} NR>1 && \$h[\"consensus_peak_id\"]==\"$cp1\" {exit !(\$h[\"censat\"]==\"hor\" && \$h[\"censat_secondary\"]==\"hor_active\" && \$h[\"likely_artifact\"]==\"TRUE\")}' '$T/table06f_peak_support.tsv'"
    ok "a consensus peak with no control peak is not flagged" \
       "awk -F'\t' 'NR>1 && \$1!=\"$cp1\" {exit !(\$NF==\"FALSE\")}' '$T/table06e_consensus_peaks.tsv'"
    ok "the per-sample summary covers every sample that has peaks" \
       "[[ \$(awk 'NR>1' '$T/table06g_support_by_sample.tsv' | wc -l) -eq 4 ]]"
    ok "pct_supported matches the per-peak table" \
       "awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[\$i]=i;next} {n[\$h[\"sample_id\"]]++; if(\$h[\"n_support\"]>0) k[\$h[\"sample_id\"]]++}
         END{while((getline line < \"$T/table06g_support_by_sample.tsv\")>0){split(line,f,\"\t\"); if(f[1]==\"sample_id\")continue;
             want=100*k[f[1]]/n[f[1]]; if(want-f[4]>0.05 || f[4]-want>0.05) exit 1}}' <(gzip -dc '$O/r150.peak_support.tsv.gz')"
    ok "the radius sensitivity reaches the report" "[[ -s '$T/table06h_support_sensitivity.tsv' ]]"
    ok "the support figures are written" \
       "[[ -s '$O/out/figures/fig06e_peak_support_by_sample.png' && -s '$O/out/figures/fig06f_support_vs_signal.png' \
           && -s '$O/out/figures/fig06g_support_sensitivity.png' ]]"
else
    echo "  skipped: Rscript not available, the report layer is not checked"
fi

echo "all consensus-peak checks passed"
