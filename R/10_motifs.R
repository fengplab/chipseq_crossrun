#!/usr/bin/env Rscript
## Q1: How often does each motif occur per sample, and does it look like a repeat?
## Tables:  table01_master_motifs, table01b_motif_family_members, table02_motif_prevalence (long),
##          table02_motif_prevalence_matrix, table02_repeat_likeness, table02c_dfam_matches
## Figures: fig01_motif_prevalence_heatmap, fig02_repeat_likeness_scatter, fig03_motif_spacing, fig17_family_modules
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "utils.R"))
suppressPackageStartupMessages(library(pheatmap))
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "motif_stats.R"))
cfg <- args_config()
mc <- cfg$motifs
S <- samples_dt(cfg)

fam <- rd(file.path(cfg$work, "motifs", "families.tsv"))
feat <- rd(file.path(cfg$work, "motifs", "family_rep_features.tsv"))
xm <- rd(file.path(cfg$tables, "xstreme_motifs.tsv"))
info <- rd(file.path(cfg$tables, "xstreme_run_info.tsv"))
if (is.null(fam) || is.null(feat)) stop("run steps 02-04 first")

## ---------------- master motif table (Table 1) -----------------------------------------------------
kidx <- rd(file.path(cfg$work, "known", "known_motif_index.tsv"))
ttk <- read_tomtom(file.path(cfg$work, "known", "tomtom_discovered_vs_known.tsv"))
best_known <- NULL
if (!is.null(ttk) && nrow(ttk)) {
  best_known <- ttk[e_value <= (mc$known_evalue %||% 0.05)][order(e_value)][, .SD[1], by = query]
  if (!is.null(kidx)) best_known <- merge(best_known, kidx[, .(target = motif_id, target_name = alt_id)], by = "target", all.x = TRUE)
  else best_known[, target_name := target]
  best_known <- best_known[, .(motif_uid = query, best_known_match = paste0(target_name, " (", target, ")"),
                               best_known_evalue = e_value)]
}
master <- merge(fam[, .(motif_uid, family_id, is_representative, family_n_samples)],
                xm[is_denovo == TRUE], by = "motif_uid", all.x = TRUE)
master[, sample_id := sub("__.*$", "", motif_uid)]
if (!is.null(best_known)) master <- merge(master, best_known, by = "motif_uid", all.x = TRUE)
master <- merge(master, S[, .SD, .SDcols = intersect(names(S), c("sample_id", cfg$batch_var, unlist(cfg$categorical_covariates), unlist(cfg$numeric_covariates)))],
                by = "sample_id", all.x = TRUE)
setcolorder(master, c("family_id", "sample_id", "motif_uid"))
setorder(master, family_id, sample_id)
wt(master, cfg, "table01_master_motifs")
## motifs dropped before clustering by motifs.family_min_informative_cols (step 04)
dropped_f <- file.path(cfg$work, "motifs", "dropped_low_information.tsv")
dropped <- if (file.exists(dropped_f)) fread(dropped_f) else data.table()
if (nrow(dropped)) {
  wt(dropped, cfg, "table01c_dropped_motifs")
  msg(nrow(dropped), " de novo motif(s) dropped before family clustering (fewer than ",
      mc$family_min_informative_cols %||% 8, " informative columns): tables/table01c_dropped_motifs.tsv")
} else unlink(file.path(cfg$tables, "table01c_dropped_motifs.tsv"))
if (!is.null(info) && any(info$known_db_used == FALSE & info$status == "ok"))
  msg("NOTE: ", sum(info$known_db_used == FALSE & info$status == "ok"),
      " XSTREME runs had no known-motif DB; their sim_motif columns are empty (Tomtom here fills the gap)")

## ---------------- prevalence from the uniform FIMO rescans ------------------------------------------
sm <- rbindlist(lapply(list.files(file.path(cfg$work, "scan"), "\\.(peaks|background)\\.summary\\.tsv$", full.names = TRUE), rd))
if (!nrow(sm)) stop("no scan summaries; run step 05")
pk <- sm[set == "peaks", .(sample_id, family_id, n_seqs, n_hit = n_seqs_hit, n_sites, max_sites = max_sites_per_seq)]
bg <- sm[set == "background", .(sample_id, family_id, bg_n = n_seqs, bg_hit = n_seqs_hit)]
prev <- merge(pk, bg, by = c("sample_id", "family_id"), all.x = TRUE)
prev[, pct_peaks := 100 * n_hit / pmax(n_seqs, 1)]
prev[, pct_background := 100 * bg_hit / pmax(bg_n, 1)]
## fold with a half-count correction, so a handful of hits against 0 background hits cannot give
## absurd ratios (the previous tiny pseudocount turned e.g. 2 vs 0 hits into ~170-fold)
prev[, enrichment := ((n_hit + 0.5) / (n_seqs + 1)) / ((bg_hit + 0.5) / (bg_n + 1))]
prev[, mean_sites_per_hit_peak := fifelse(n_hit > 0, n_sites / n_hit, NA_real_)]
prev[, p_fisher := mapply(function(a, n, b, m) {
  if (n == 0 || m == 0) return(NA_real_)
  fisher.test(matrix(c(a, n - a, b, m - b), 2), alternative = "greater")$p.value
}, n_hit, n_seqs, bg_hit, bg_n)]
prev[, q_fisher := bh(p_fisher)]
dq <- mc$detect_qvalue %||% 0.05; de <- mc$detect_min_enrichment %||% 1.5
prev[, detected_vs_genomic := !is.na(q_fisher) & q_fisher < dq & enrichment >= de]

## SEA of each family vs shuffled copies of the sample's own peaks (same kind of control XSTREME used)
fsea <- rbindlist(lapply(list.files(file.path(cfg$work, "scan"), "\\.family_sea\\.tsv$", full.names = TRUE), function(f) {
  l <- readLines(f); l <- l[!grepl("^#", l) & nzchar(l)]
  if (length(l) < 2) return(NULL)
  d <- fread(text = paste(l, collapse = "\n"))
  setnames(d, tolower(gsub("%", "_pct", gsub("[^A-Za-z0-9%]+", "_", names(d)))))
  d[, .(sample_id = sub("\\.family_sea\\.tsv$", "", basename(f)), family_id = id,
        sea_enr_ratio = as.numeric(enr_ratio), sea_qvalue = as.numeric(qvalue))]
}), fill = TRUE)
if (nrow(fsea)) prev <- merge(prev, fsea, by = c("sample_id", "family_id"), all.x = TRUE) else
  prev[, `:=`(sea_enr_ratio = NA_real_, sea_qvalue = NA_real_)]
prev[, detected_vs_shuffled := !is.na(sea_qvalue) & sea_qvalue < dq & sea_enr_ratio >= de]
against <- mc$detect_against %||% "genomic"
prev[, detected := switch(against, genomic = detected_vs_genomic, shuffled = detected_vs_shuffled,
                          both = detected_vs_genomic & detected_vs_shuffled, either = detected_vs_genomic | detected_vs_shuffled,
                          stop("motifs.detect_against must be genomic, shuffled, both or either"))]

## diagnosis printed to the log: why are families (not) detected?
q50 <- function(x) sprintf("%.3g", median(x, na.rm = TRUE))
msg(sprintf("detection diagnosis over %d family x sample tests: median %% peaks with motif %s, median %% background %s, median fold %s; ",
            nrow(prev), q50(prev$pct_peaks), q50(prev$pct_background), q50(prev$enrichment)),
    sprintf("vs genomic: %d with q < %s, %d with fold >= %s, %d both; vs shuffled (SEA): %d detected; using '%s'.",
            sum(prev$q_fisher < dq, na.rm = TRUE), dq, sum(prev$enrichment >= de, na.rm = TRUE), de,
            sum(prev$detected_vs_genomic), sum(prev$detected_vs_shuffled), against))
if (median(prev$pct_background, na.rm = TRUE) > 50)
  msg("NOTE: most background windows contain a site, so prevalence saturates; use seq_mode: summit and/or a smaller fimo_thresh.")
denovo <- unique(fam[, .(sample_id, family_id, discovered_denovo = TRUE)])
prev <- merge(prev, denovo, by = c("sample_id", "family_id"), all.x = TRUE)
prev[is.na(discovered_denovo), discovered_denovo := FALSE]
prev <- merge(prev, feat[, .(family_id, pwm_consensus)], by = "family_id", all.x = TRUE)
setcolorder(prev, c("family_id", "pwm_consensus", "sample_id"))
wt(prev, cfg, "table02_motif_prevalence")
wt(dcast(prev, family_id + pwm_consensus ~ sample_id, value.var = "pct_peaks"), cfg, "table02_motif_prevalence_matrix")

## ---------------- repeat-likeness (Table 2) ----------------------------------------------------------
## Site spacing: distance between adjacent same-strand sites of one family inside one scanned window; summarised by
## spacing_summary() in R/motif_stats.R (periodic_frac is compared with its chance level there: periodic_excess).
read_spacing <- function(pattern) {
  sp <- rbindlist(lapply(list.files(file.path(cfg$work, "scan"), pattern, full.names = TRUE), rd))
  if (nrow(sp)) sp[spacing >= 2, .(n = sum(n)), by = .(family_id, spacing)]
  else data.table(family_id = character(), spacing = integer(), n = numeric())
}
per <- read_spacing("\\.peaks\\.spacing\\.tsv$")
spacing_stats <- spacing_summary(per)

## Wider windows (motifs.spacing_flank): step 05 scans them separately, for spacing only. Their statistics go in
## *_wide columns and drive Figure 3; the repeat-likeness classification below keeps the standard windows, whose
## thresholds it was set on.
spacing_flank <- mc$spacing_flank
per_wide <- NULL
if (!is.null(spacing_flank)) {
  wfiles <- file.path(cfg$work, "scan", paste0(S$sample_id, ".wide.spacing.tsv"))
  scanned <- file.exists(file.path(cfg$work, "scan", paste0(S$sample_id, ".peaks.summary.tsv")))
  miss <- S$sample_id[scanned & !file.exists(wfiles)]
  if (length(miss)) stop("motifs.spacing_flank is set but wide-window spacing is missing for: ",
                         paste(miss, collapse = ", "), " (rerun step 05)")
  per_wide <- read_spacing("\\.wide\\.spacing\\.tsv$")
  sw <- spacing_summary(per_wide)
  setnames(sw, setdiff(names(sw), "family_id"), paste0(setdiff(names(sw), "family_id"), "_wide"))
  spacing_stats <- merge(spacing_stats, sw, by = "family_id", all = TRUE)
  msg("site spacing: wide windows (summit +/- ", spacing_flank, " bp) for Figure 3 and the *_wide columns; ",
      sum(per_wide$n), " site pairs vs ", sum(per$n), " in the standard windows")
}

sl <- rbindlist(lapply(list.files(file.path(cfg$work, "scan"), "\\.site_labels\\.tsv$", full.names = TRUE), rd))
tot_sites <- pk[, .(total_sites = sum(n_sites)), by = family_id]
rep_stats <- data.table(family_id = feat$family_id)
if (nrow(sl)) {
  anyl <- sl[label == "ANY", .(n = sum(n_sites)), by = .(family_id, feature_set)]
  anyl <- dcast(anyl, family_id ~ feature_set, value.var = "n", fill = 0)
  top <- sl[label != "ANY", .(n = sum(n_sites)), by = .(family_id, feature_set, label)][order(-n)][, .SD[1], by = family_id]
  rep_stats <- merge(rep_stats, anyl, by = "family_id", all.x = TRUE)
  rep_stats <- merge(rep_stats, top[, .(family_id, top_repeat_label = paste0(feature_set, ":", label), top_label_sites = n)], by = "family_id", all.x = TRUE)
}
rep_stats <- merge(rep_stats, tot_sites, by = "family_id", all.x = TRUE)
for (v in c("repeatmasker", "censat", "top_label_sites")) if (!v %in% names(rep_stats)) rep_stats[, (v) := NA_real_]
if (!"top_repeat_label" %in% names(rep_stats)) rep_stats[, top_repeat_label := NA_character_]
rep_stats[, `:=`(pct_sites_in_repeatmasker = 100 * repeatmasker / pmax(total_sites, 1),
                 pct_sites_in_censat = 100 * censat / pmax(total_sites, 1),
                 pct_sites_top_label = 100 * top_label_sites / pmax(total_sites, 1))]

rc <- NULL
rcf <- file.path(cfg$work, "motifs", "reps_vs_repeat_consensus.tsv")
if (file.exists(rcf) && file.info(rcf)$size > 0) {
  rcraw <- fread(rcf)
  setnames(rcraw, tolower(gsub("[^A-Za-z0-9]+", "_", names(rcraw))))

  ## ---- table02c: every Dfam consensus match, with a Benjamini-Hochberg correction ----------------
  ## step 05 runs `fimo --text`, and MEME's documentation states that text mode "will also disable the
  ## calculation and printing of q-values", so FIMO gives no q-value here. The correction below is
  ## applied afterwards, to the matches FIMO actually reported.
  ##
  ## IMPORTANT, and stated again in the table's own columns: FIMO only reports matches passing
  ## motifs.fimo_thresh, so this corrects over the SURVIVORS of that threshold, not over every position
  ## tested. It is therefore anti-conservative relative to a FIMO q-value from a non-text run. Treat it
  ## as a ranking aid among the reported hits, not as a calibrated FDR.
  ##
  ## Two units of correction are given because positional matches within one consensus sequence are not
  ## independent -- a satellite consensus contains the motif many times by construction:
  ##   q_bh_pair  BH over the best match of each family x consensus-sequence pair  (the default; the
  ##              unit of inference is "does this family match this consensus at all")
  ##   q_bh_match BH over every reported positional match
  dm <- copy(rcraw)
  setnames(dm, "motif_id", "family_id")
  if (!"q_value" %in% names(dm)) dm[, q_value := NA_real_]   # absent in --text output
  dm[, q_bh_match := p.adjust(p_value, method = "BH")]
  ## best match per family x sequence, then BH over those pairs
  setorder(dm, family_id, sequence_name, p_value)
  cnt <- dm[, .(n_matches_in_sequence = .N), by = .(family_id, sequence_name)]
  pairs <- merge(dm[, .SD[1], by = .(family_id, sequence_name)], cnt,
                 by = c("family_id", "sequence_name"))       # join, not row-order alignment
  pairs[, q_bh_pair := p.adjust(p_value, method = "BH")]
  dfam <- pairs[, .(family_id, dfam_sequence = sequence_name, best_p = p_value,
                    q_bh_pair, q_bh_match, fimo_q = q_value, n_matches_in_sequence,
                    start, stop, strand, score,
                    n_pairs_corrected = nrow(pairs), n_matches_corrected = nrow(dm),
                    fimo_thresh = mc$fimo_thresh %||% 1e-4,
                    correction = "BH over FIMO-reported matches only; anti-conservative (fimo --text gives no q-value)")]
  setorder(dfam, family_id, best_p)
  dfam[, rank_in_family := seq_len(.N), by = family_id]
  msg("Dfam matches: ", nrow(dm), " reported matches over ", nrow(pairs),
      " family x consensus pairs; BH applied to both units")

  ## ---- identity: the best match must stand clear of every OTHER repeat --------------------------------
  ## The BH values above pass almost every reported match (FIMO already filtered at fimo_thresh), so they do not
  ## say which repeat a family comes from. What does is the gap between the best match and the best match to a
  ## different repeat: a family taken from ALR matches ALR far better than anything else, while a short or generic
  ## motif matches many long consensus sequences about equally well. Consensus variants that differ only by one
  ## trailing lowercase letter (ALR/ALRa/ALRb, BSR/BSRa, Tigger16a/Tigger16b) count as one repeat.
  ## repeat_consensus_gap_log10 = log10(p of the best other repeat) - log10(p of the best match); identity is named
  ## when the gap is >= motifs.repeat_consensus_min_gap (default 2 = 100-fold), otherwise "ambiguous". With a single
  ## repeat matched there is no competitor: the gap is NA and the identity is named.
  min_gap <- mc$repeat_consensus_min_gap %||% 2
  dfam[, repeat_type := repeat_type(dfam_sequence)]
  rc <- repeat_consensus_identity(dfam, min_gap)
  wt(dfam, cfg, "table02c_dfam_matches")
  msg("Dfam identity (best match >= ", min_gap, " log10 units better than any other repeat): ",
      sum(rc$repeat_consensus_identity != "ambiguous"), " of ", nrow(rc), " families named")
}

pooled <- prev[, .(samples_discovered_denovo = sum(discovered_denovo), samples_detected = sum(detected),
                   n_samples = .N, median_pct_peaks = median(pct_peaks),
                   mean_sites_per_hit_peak = sum(n_sites) / pmax(sum(n_hit), 1),
                   max_sites_in_one_peak = max(max_sites)), by = family_id]
t2 <- Reduce(function(a, b) merge(a, b, by = "family_id", all.x = TRUE),
             list(feat, pooled, spacing_stats, rep_stats[, .(family_id, total_sites, pct_sites_in_repeatmasker,
                  pct_sites_in_censat, top_repeat_label, pct_sites_top_label)]))
if (!is.null(rc)) t2 <- merge(t2, rc, by = "family_id", all.x = TRUE)
## palindromes (step 04, bin/memelib.py palindrome): BH over the families, flag at motifs.palindrome_max_q
if ("palindrome_p" %in% names(t2)) {
  t2[, palindrome_q := p.adjust(palindrome_p, "BH")]
  t2[, palindromic := !is.na(palindrome_q) & palindrome_q < (mc$palindrome_max_q %||% 0.05)]
  msg(t2[palindromic == TRUE, .N], " of ", nrow(t2), " families palindromic (q < ", mc$palindrome_max_q %||% 0.05,
      ": ", paste(t2[palindromic == TRUE, family_id], collapse = ", "), ")")
}
t2[, pct_sites_in_repeats := pmax(pct_sites_in_repeatmasker, pct_sites_in_censat, na.rm = TRUE)]
thr_sites <- mc$repeat_min_sites_per_peak %||% 3
thr_per <- mc$repeat_min_periodic_excess %||% 0.3   # periodicity above chance (see spacing_summary)
thr_rep <- mc$repeat_min_pct_sites_in_repeats %||% 50
## periodicity only counts with enough site pairs to estimate it
t2[, tandem_evidence := (mean_sites_per_hit_peak >= thr_sites) |
       (!is.na(periodic_excess) & periodic_excess >= thr_per & n_spacings >= 30 & mean_sites_per_hit_peak >= 1.5) |
       (self_period_corr >= 0.8 & width >= 8)]
t2[, flag := fifelse(!is.na(pct_sites_in_repeats) & pct_sites_in_repeats >= thr_rep & tandem_evidence, "repeat (tandem)",
             fifelse(!is.na(pct_sites_in_repeats) & pct_sites_in_repeats >= thr_rep, "repeat-embedded",
             fifelse(tandem_evidence | trimer_diversity < 0.5, "low-complexity / periodic", "TF-like")))]
setorder(t2, -samples_detected, -samples_discovered_denovo, -median_pct_peaks)
## co-occupancy modules (step 05, motifs.family_cooccupancy_mode: modules): families grouped, not merged
mods_f <- file.path(cfg$work, "motifs", "family_modules.tsv")
mods <- if (file.exists(mods_f)) fread(mods_f, na.strings = "NA") else NULL
if (!is.null(mods)) {
  t2 <- merge(t2, mods[, .(family_id, module_id, module_size, module_families)], by = "family_id", all.x = TRUE)
  mp <- fread(file.path(cfg$work, "motifs", "family_module_pairs.tsv"))
  wt(mp, cfg, "table02d_family_modules")
} else unlink(file.path(cfg$tables, "table02d_family_modules.tsv"))
wt(t2, cfg, "table02_repeat_likeness")

## ---------------- figures ---------------------------------------------------------------------------
## Fig 1: prevalence heatmap (no row-annotation key; sample metadata only, no run ID).
## Rows: the 5 families most enriched over the genomic background in each sample (fold enrichment, then % of peaks),
## combined over samples, so common repeat motifs do not take every slot.
top_n1 <- 5
top_f <- unique(prev[n_hit > 0][order(-enrichment, -pct_peaks), head(family_id, top_n1), by = sample_id]$V1)
mat <- dcast(prev[family_id %in% top_f], family_id ~ sample_id, value.var = "pct_peaks")
m <- as.matrix(mat[, -1]); rownames(m) <- paste(mat$family_id, feat$pwm_consensus[match(mat$family_id, feat$family_id)])
if (nrow(m) >= 1 && ncol(m) >= 1) {
  ann_c <- sample_annotation(cfg, S, colnames(m))
  save_pheatmap(function() pheatmap(m, cluster_rows = nrow(m) > 2, cluster_cols = ncol(m) > 2,
                                    annotation_col = ann_c, fontsize = 8,
                                    color = colorRampPalette(c("white", "#2a78d6", "#0c447c"))(50),
                                    main = "Motif family prevalence (% of peaks with >= 1 site)"),
                cfg, "fig01_motif_prevalence_heatmap", width = max(8, 3 + 0.3 * ncol(m)), height = max(5, 3 + 0.22 * nrow(m)))
  fig_note(cfg, "fig01_motif_prevalence_heatmap",
           sprintf("Showing %d of %d motif families: the %d most enriched over the genomic background (fold enrichment, then %% of peaks) in each of %d samples, combined.",
                   nrow(m), nrow(t2), top_n1, ncol(m)))
}

## Fig 2: repeat-likeness; label only outliers (beyond 1.5 x IQR on either axis, log scale for y)
iqr_out <- function(x) { q <- quantile(x, c(.25, .75), na.rm = TRUE); !is.na(x) & (x > q[2] + 1.5 * diff(q) | x < q[1] - 1.5 * diff(q)) }
t2p <- copy(t2[!is.na(mean_sites_per_hit_peak) & mean_sites_per_hit_peak > 0])   # 0 sites cannot go on a log axis
t2p[, is_outlier := iqr_out(median_pct_peaks) | iqr_out(log10(mean_sites_per_hit_peak))]
p2 <- ggplot(t2p, aes(median_pct_peaks, mean_sites_per_hit_peak, colour = pct_sites_in_repeats, shape = flag)) +
  geom_point(size = 3, alpha = 0.85) +
  geom_text(data = t2p[is_outlier == TRUE], aes(label = family_id), size = 3, vjust = -1, show.legend = FALSE, colour = "grey20") +
  scale_colour_gradient(low = "#2a78d6", high = "#eb6834", limits = c(0, 100), na.value = "grey70",
                        name = "% sites in repeats") +
  scale_y_log10() +
  labs(x = "Median % of peaks with the motif", y = "Mean sites per occupied peak (log scale)",
       title = "Repeat-likeness of motif families", shape = NULL) + theme_x()
save_plot(p2, cfg, "fig02_repeat_likeness_scatter", 8, 6)
fig_note(cfg, "fig02_repeat_likeness_scatter",
         sprintf("%d motif families plotted (%d with no sites in any peak omitted); %d outliers labelled.",
                 nrow(t2p), nrow(t2) - nrow(t2p), sum(t2p$is_outlier)))

## Fig 3: spacing histograms for the 20 families with the strongest periodicity
## (wide windows when motifs.spacing_flank is set: ranked and drawn from the wide-window spacing)
wide3 <- !is.null(per_wide)
per3 <- if (wide3) per_wide else per
r3 <- if (wide3) t2[, .(family_id, smf = spacing_mode_frac_wide, ns = n_spacings_wide)] else
      t2[, .(family_id, smf = spacing_mode_frac, ns = n_spacings)]
if (nrow(per3)) {
  rk <- r3[!is.na(smf) & ns >= 30][order(-smf, -ns)]
  if (!nrow(rk)) rk <- r3[!is.na(ns)][order(-ns)]
  showf <- head(rk$family_id, 20)
  ps <- per3[family_id %in% showf]
  ps[, family := factor(paste(family_id, feat$pwm_consensus[match(family_id, feat$family_id)]),
                        levels = paste(showf, feat$pwm_consensus[match(showf, feat$family_id)]))]
  p3 <- ggplot(ps, aes(spacing, n)) + geom_col(width = 1, fill = "#2a78d6") +
    facet_wrap(~family, scales = "free_y", ncol = 4) +
    labs(x = "Distance between adjacent same-strand sites (bp)", y = "Site pairs",
         title = "Motif site spacing (fixed periods indicate tandem repeats)") + theme_x(9)
  save_plot(p3, cfg, "fig03_motif_spacing", 13, 1.5 + 2.2 * ceiling(length(showf) / 4))
  fig_note(cfg, "fig03_motif_spacing",
           paste(sprintf("Top %d of %d families ranked by periodicity strength (share of site pairs at the most common spacing; families with >= 30 site pairs).",
                         length(showf), nrow(t2)),
                 if (wide3) sprintf("Spacing measured in wider windows than the motif scan: each peak extended to at least summit +/- %s bp, overlapping windows merged (motifs.spacing_flank), spacings up to %s bp. Sites far from the summit can lie in unbound flanking DNA, so these spacings describe the sequence around peaks (e.g. a repeat's period), not bound sites.",
                                    spacing_flank, mc$spacing_max %||% 400)
                 else sprintf("Spacing measured inside the scanned windows; spacings longer than the windows cannot occur (set motifs.spacing_flank to measure them in wider windows).")))
}

## ---------------- Figure 17: co-occupancy modules of the families --------------------------------------
if (!is.null(mods) && exists("mp") && nrow(mp)) {
  cmp <- mods[compared == TRUE]
  ord <- cmp[order(module_size * -1, module_id, family_id), family_id]
  m <- rbind(mp[, .(a = family_a, b = family_b, similarity)], mp[, .(a = family_b, b = family_a, similarity)],
             data.table(a = ord, b = ord, similarity = NA_real_))
  m <- m[a %in% ord & b %in% ord]
  lab <- setNames(paste(cmp$family_id, ifelse(is.na(cmp$module_id), "", paste0("[", cmp$module_id, "]"))), cmp$family_id)
  m[, `:=`(a = factor(lab[a], levels = lab[ord]), b = factor(lab[b], levels = rev(lab[ord])))]
  p17 <- ggplot(m, aes(a, b, fill = similarity)) + geom_tile() +
    scale_fill_gradient(low = "white", high = "#B2182B", limits = c(0, 1), na.value = "grey85",
                        name = "site\nco-occupancy") +
    labs(x = NULL, y = NULL) + theme_minimal(base_size = 8) +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5), panel.grid = element_blank())
  sz <- max(5, 2 + 0.16 * length(ord))
  save_plot(p17, cfg, "fig17_family_modules", sz + 1.2, sz)
  thr17 <- mc$family_cooccupancy_min
  fig_note(cfg, "fig17_family_modules",
           sprintf("%d families with enough sites to compare, in %d modules (%d with more than one family); module = average site co-occupancy >= %s. Families are not merged; families outside every comparison (too few sites) are not shown.",
                   length(ord), uniqueN(cmp$module_id), cmp[, uniqueN(family_id), by = module_id][V1 > 1, .N], thr17))
}

## ---------------- Inverted repeats (step 05, inverted_repeats.enabled): table02e, table02f, Figure 18 ---------
## A window "has" an inverted repeat when einverted found one with a non-low-complexity stem.
## Peaks vs their dinucleotide shuffles: paired by window, exact McNemar test (binomial on the discordant windows).
## Peaks vs genomic background windows: independent sets, Fisher's exact test. BH across samples (or classes).
ir_files <- file.path(cfg$work, "scan", paste0(S$sample_id, ".ir_windows.tsv"))
if (isTRUE(cfg$inverted_repeats$enabled %||% TRUE) && any(file.exists(ir_files))) {
  miss <- S$sample_id[!file.exists(ir_files) & file.exists(file.path(cfg$work, "seqs", paste0(S$sample_id, ".fa")))]
  if (length(miss)) stop("inverted-repeat results missing for: ", paste(miss, collapse = ", "), " (rerun step 05)")
  irw <- rbindlist(lapply(S$sample_id[file.exists(ir_files)], function(s)
    cbind(sample_id = s, fread(file.path(cfg$work, "scan", paste0(s, ".ir_windows.tsv")), na.strings = "NA"))))
  irs <- rbindlist(lapply(S$sample_id[file.exists(ir_files)], function(s)
    fread(file.path(cfg$work, "scan", paste0(s, ".ir_summary.tsv")))))
  irw[, has := n_ir > 0]
  irw[, lowcx_only := n_ir == 0 & n_ir_lowcx > 0]
  mcnemar <- function(a, b) {            # a, b: logical, paired; exact two-sided McNemar
    d1 <- sum(a & !b); d2 <- sum(!a & b)
    if (d1 + d2 == 0) 1 else binom.test(d1, d1 + d2, 0.5)$p.value
  }
  paired <- function(d) {                 # peaks and shuffled rows of the same windows
    pk <- d[set == "peaks", .(window, has_p = has)]; sh <- d[set == "shuffled", .(window, has_s = has)]
    m <- merge(pk, sh, by = "window")
    if (nrow(m) != nrow(pk)) stop("inverted repeats: shuffled copies do not pair with every peak window")
    m
  }
  t2e <- irw[, {
    m <- paired(.SD)
    bg <- .SD[set == "background"]
    fp <- mean(m$has_p); fs <- mean(m$has_s); fb <- if (nrow(bg)) mean(bg$has) else NA_real_
    fisher_p <- if (nrow(bg)) fisher.test(matrix(c(sum(m$has_p), sum(!m$has_p), sum(bg$has), sum(!bg$has)), 2))$p.value else NA_real_
    .(n_windows = nrow(m), pct_peaks = 100 * fp, pct_shuffled = 100 * fs, pct_background = 100 * fb,
      fold_vs_shuffled = fp / fs, fold_vs_background = fp / fb,
      p_vs_shuffled = mcnemar(m$has_p, m$has_s), p_vs_background = fisher_p,
      pct_lowcx_only_peaks = 100 * mean(.SD[set == "peaks", lowcx_only]),
      pct_lowcx_only_shuffled = 100 * mean(.SD[set == "shuffled", lowcx_only]),
      pct_lowcx_only_background = if (nrow(bg)) 100 * mean(bg$lowcx_only) else NA_real_)
  }, by = sample_id]
  t2e[, q_vs_shuffled := p.adjust(p_vs_shuffled, "BH")]
  t2e[, q_vs_background := p.adjust(p_vs_background, "BH")]
  kb <- dcast(irs, sample_id ~ set, value.var = c("ir_per_kb", "median_arm", "median_loop"))
  t2e <- merge(t2e, kb, by = "sample_id", all.x = TRUE)
  t2e <- merge(S[, .(sample_id)], t2e, by = "sample_id")
  wt(t2e, cfg, "table02e_inverted_repeats")

  ## by CenSat class, all samples pooled (a window = one sample's peak window); background where >= 20 windows
  t2f <- irw[, {
    pk <- .SD[set == "peaks"]; sh <- .SD[set == "shuffled"]
    m <- merge(pk[, .(sample_id, window, has_p = has)], sh[, .(sample_id, window, has_s = has)], by = c("sample_id", "window"))
    bg <- .SD[set == "background"]
    .(n_windows = nrow(m), n_samples = uniqueN(m$sample_id), pct_peaks = 100 * mean(m$has_p),
      pct_shuffled = 100 * mean(m$has_s), fold_vs_shuffled = mean(m$has_p) / mean(m$has_s),
      p_vs_shuffled = if (nrow(m)) mcnemar(m$has_p, m$has_s) else NA_real_,
      n_background = nrow(bg), pct_background = if (nrow(bg) >= 20) 100 * mean(bg$has) else NA_real_)
  }, by = censat_class]
  t2f <- t2f[n_windows > 0]
  t2f[, q_vs_shuffled := p.adjust(p_vs_shuffled, "BH")]
  t2f[, censat_label := pretty_censat(censat_class)]
  setcolorder(t2f, c("censat_class", "censat_label"))
  setorder(t2f, -n_windows)
  wt(t2f, cfg, "table02f_inverted_repeats_by_censat")
  msg("inverted repeats: ", t2e[q_vs_shuffled < 0.05 & fold_vs_shuffled > 1, .N], " of ", nrow(t2e),
      " samples with more peak windows holding one than their dinucleotide shuffles (q < 0.05); ",
      t2e[q_vs_background < 0.05 & fold_vs_background > 1, .N], " more than genomic background")

  ## Figure 18: per sample, and per CenSat class (pooled)
  a18 <- melt(t2e[, .(sample_id, peaks = pct_peaks, `dinucleotide shuffle` = pct_shuffled, `genomic background` = pct_background)],
              id.vars = "sample_id", variable.name = "set", value.name = "pct")
  a18[, `:=`(panel = "by sample", x = sample_id)]
  b18 <- melt(t2f[, .(censat_label, n_windows, peaks = pct_peaks, `dinucleotide shuffle` = pct_shuffled, `genomic background` = pct_background)],
              id.vars = c("censat_label", "n_windows"), variable.name = "set", value.name = "pct")
  b18[, `:=`(panel = "by CenSat class (samples pooled)", x = sprintf("%s (n=%d)", censat_label, n_windows))]
  d18 <- rbind(a18[, .(panel, x, set, pct)], b18[, .(panel, x, set, pct)])
  d18 <- d18[!is.na(pct)]
  lv <- c(unique(a18$x), unique(b18$x[order(-b18$n_windows)]))
  d18[, x := factor(x, levels = unique(lv))]
  sig <- rbind(t2e[q_vs_shuffled < 0.05, .(panel = "by sample", x = sample_id)],
               t2f[q_vs_shuffled < 0.05, .(panel = "by CenSat class (samples pooled)",
                                          x = sprintf("%s (n=%d)", censat_label, n_windows))])
  ymax <- d18[, .(y = max(pct)), by = .(panel, x)]
  sig <- merge(sig[, x := factor(x, levels = levels(d18$x))], ymax, by = c("panel", "x"))
  pl <- c("by sample", "by CenSat class (samples pooled)")
  d18[, panel := factor(panel, levels = pl)]; sig[, panel := factor(panel, levels = pl)]
  p18 <- ggplot(d18, aes(x, pct, colour = set, shape = set)) +
    geom_point(size = 2.2, position = position_dodge(width = 0.5)) +
    geom_text(data = sig, aes(x, y, label = "*"), inherit.aes = FALSE, vjust = -0.4, size = 4) +
    facet_wrap(~panel, ncol = 1, scales = "free_x") +
    scale_colour_manual(values = c(peaks = "#B2182B", `dinucleotide shuffle` = "#4393C3", `genomic background` = "grey45"),
                        name = NULL) +
    scale_shape_manual(values = c(peaks = 16, `dinucleotide shuffle` = 17, `genomic background` = 15), name = NULL) +
    scale_y_continuous(expand = expansion(mult = c(0.03, 0.18))) +
    scale_x_discrete(labels = function(x) vapply(x, function(z) paste(strwrap(z, 26), collapse = "\n"), "")) +
    labs(x = NULL, y = "% of windows with an inverted repeat") + theme_minimal(base_size = 9) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "top",
          plot.margin = margin(5, 5, 5, 25))
  save_plot(p18, cfg, "fig18_inverted_repeats", max(7, 0.4 * max(nrow(t2e), nrow(t2f)) + 3), 8)
  ir <- cfg$inverted_repeats %||% list()
  fig_note(cfg, "fig18_inverted_repeats",
           sprintf("einverted: match %s, mismatch %s, gap %s, score >= %s, span <= %s bp; stems with fewer than %s distinct trinucleotides in the left arm excluded (counted in table02e). * q < 0.05, peaks vs their dinucleotide shuffles (exact McNemar, BH). %d windows in %d samples.",
                   ir$match %||% 3, ir$mismatch %||% -4, ir$gap %||% 12, ir$threshold %||% 50, ir$max_span %||% 200,
                   ir$min_trimer_types %||% 4, sum(t2e$n_windows), nrow(t2e)))
} else {
  unlink(file.path(cfg$tables, c("table02e_inverted_repeats.tsv", "table02f_inverted_repeats_by_censat.tsv")))
}
