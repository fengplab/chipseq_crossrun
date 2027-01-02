#!/usr/bin/env Rscript
## Q4: Which regions recur across samples, and where do samples overlap most?
## Tables:  table06b_recurrent_regions (top N), table06a_all_regions, table06c_jaccard_matrix, table06d_hotspot_bins,
##          table06e_consensus_peaks, table06f_peak_support, table06g_support_by_sample, table06h_support_sensitivity
## Figures: fig06a_region_recurrence_hist, fig06b_jaccard_heatmap, fig06c_upset_<group>, fig06d_hotspot_genome,
##          fig06e_peak_support_by_sample, fig06f_support_vs_signal, fig06g_support_sensitivity,
##          fig06h_consensus_upset_<group>
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "utils.R"))
suppressPackageStartupMessages(library(pheatmap))
cfg <- args_config()
S <- samples_dt(cfg)
D <- file.path(cfg$work, "regions")
mr <- rd(file.path(D, "merged_regions.tsv"))
if (is.null(mr)) stop("run step 08 first")
top_n <- cfg$regions$top_n %||% 50

## per-region metadata breadth
long <- mr[, .(sample_id = strsplit(samples, ",", fixed = TRUE)[[1]]), by = region_id]
cv <- intersect(unlist(cfg$condition_vars), names(S))
long <- merge(long, S[, c("sample_id", cv), with = FALSE], by = "sample_id", all.x = TRUE)
if (length(cv)) long[, condition := do.call(paste, c(.SD, sep = "|")), .SDcols = cv] else long[, condition := sample_id]
br <- long[, c(list(n_conditions = uniqueN(condition)), lapply(.SD, uniqueN)), by = region_id, .SDcols = cv]
setnames(br, cv, paste0("n_", cv))
reg <- merge(mr, br, by = "region_id")
reg[, width := end - start]

rl <- rd(file.path(D, "region_labels.tsv"))
if (!is.null(rl) && nrow(rl)) {
  lab <- rl[, .(labels = paste(unique(label), collapse = ",")), by = .(region_id, feature_set)]
  reg <- merge(reg, dcast(lab, region_id ~ feature_set, value.var = "labels"), by = "region_id", all.x = TRUE)
}
ng <- rd(file.path(D, "region_nearest_gene.tsv"))
if (!is.null(ng)) reg <- merge(reg, ng[, .(region_id, nearest_gene = gene, distance_to_gene = distance)], by = "region_id", all.x = TRUE)
io <- rd(file.path(D, "region_input_overlap.tsv"))
reg <- merge(reg, if (!is.null(io) && nrow(io)) io else data.table(region_id = character(), n_input_peak_sets = integer()),
             by = "region_id", all.x = TRUE)
reg[is.na(n_input_peak_sets), n_input_peak_sets := 0L]
reg[, likely_artifact := n_input_peak_sets > 0]
setorder(reg, -n_samples, -n_conditions, chrom, start)
wt(reg, cfg, "table06a_all_regions")
wt(head(reg[, !"samples"], top_n), cfg, "table06b_recurrent_regions")

n_s <- uniqueN(long$sample_id)
h <- reg[, .N, by = n_samples]
p10 <- ggplot(h, aes(n_samples, N)) + geom_col(fill = "#2a78d6", width = 0.8) + scale_y_log10() +
  scale_x_continuous(breaks = seq_len(n_s)) +
  labs(x = "Number of samples sharing the region", y = "Merged regions (log scale)", title = "Region recurrence") + theme_x()
save_plot(p10, cfg, "fig06a_region_recurrence_hist", max(7, 3 + 0.2 * n_s), 4.5)
fig_note(cfg, "fig06a_region_recurrence_hist", sprintf("%d merged regions across %d samples.", nrow(reg), n_s))

## Jaccard heatmap
jc <- rd(file.path(D, "jaccard.tsv"))
if (!is.null(jc) && nrow(jc)) {
  jj <- rbind(jc, jc[sample_a != sample_b, .(sample_a = sample_b, sample_b = sample_a, jaccard)])
  w <- dcast(jj, sample_a ~ sample_b, value.var = "jaccard")
  wt(w, cfg, "table06c_jaccard_matrix")
  m <- as.matrix(w[, -1]); rownames(m) <- w$sample_a
  if (nrow(m) > 1) {
    diag(m) <- NA
    save_pheatmap(function() pheatmap(m, annotation_col = sample_annotation(cfg, S, colnames(m)),
                                      clustering_distance_rows = as.dist(1 - replace(m, is.na(m), 1)),
                                      clustering_distance_cols = as.dist(1 - replace(m, is.na(m), 1)),
                                      color = colorRampPalette(c("white", "#2a78d6", "#0c447c"))(50), fontsize = 8,
                                      na_col = "grey90", main = "Pairwise peak Jaccard similarity"),
                  cfg, "fig06b_jaccard_heatmap", width = max(9, 5 + 0.3 * ncol(m)), height = max(7, 4 + 0.3 * nrow(m)))
    fig_note(cfg, "fig06b_jaccard_heatmap", sprintf("%d samples; diagonal (self-comparison) left blank.", nrow(m)))
  }
}

## UpSet by group
gv <- cfg$upset_group_var
if (!is.null(gv) && gv %in% names(long) && requireNamespace("UpSetR", quietly = TRUE)) {
  gl <- unique(long[!is.na(get(gv)), .(region_id, grp = as.character(get(gv)))])
  sets <- split(gl$region_id, gl$grp)
  if (length(sets) >= 2) {
    f <- function() print(UpSetR::upset(UpSetR::fromList(sets), nsets = length(sets), nintersects = 30,
                                        order.by = "freq", mainbar.y.label = "Shared regions",
                                        sets.x.label = paste("Regions per", gv), main.bar.color = "#2a78d6"))
    save_pheatmap(f, cfg, paste0("fig06c_upset_", gv), width = 11, height = 6.5)
    fig_note(cfg, paste0("fig06c_upset_", gv), sprintf("Samples grouped by '%s' (%d groups); up to 30 largest intersections shown.", gv, length(sets)))
  }
}

## Hotspot bins
bn <- rd(file.path(D, "bins.tsv"))
if (!is.null(bn) && nrow(bn)) {
  hb <- bn[, .(n_samples = uniqueN(sample_id), total_peaks = sum(n_peaks)), by = .(chrom, start, end)]
  setorder(hb, -n_samples, -total_peaks)
  wt(head(hb, 200), cfg, "table06d_hotspot_bins")
  ch <- unique(hb$chrom)
  ch <- ch[order(suppressWarnings(as.numeric(sub("^chr", "", ch))), ch)]
  ch <- ch[!grepl("_|^chrUn|random|alt|EBV|^chrM$", ch)]
  hb <- hb[chrom %in% ch]
  hb[, chrom := factor(chrom, levels = ch)]
  thr <- max(2, ceiling(0.5 * n_s))
  p13 <- ggplot(hb, aes(start / 1e6, n_samples)) +
    geom_point(aes(colour = n_samples >= thr), size = 0.7, alpha = 0.7) +
    facet_wrap(~chrom, scales = "free_x", ncol = 6) +
    scale_colour_manual(values = c(`FALSE` = "grey60", `TRUE` = "#e34948"), guide = "none") +
    labs(x = "Position (Mb)", y = "Samples with a peak in bin",
         title = sprintf("Recurrent %s-kb bins (red: >= %d samples)", cfg$regions$bin_size / 1000, thr)) +
    theme_x(9) + theme(panel.spacing = unit(0.4, "lines"))
  save_plot(p13, cfg, "fig06d_hotspot_genome", 14, 1.5 + 2 * ceiling(length(ch) / 6))
  fig_note(cfg, "fig06d_hotspot_genome", sprintf("Bins with at least one peak; red = bins with peaks in >= %d of %d samples.", thr, n_s))
}

## ---- Consensus peaks: support counted at each peak's own summit -------------------------------
## The merged regions above say how many samples have a peak somewhere in a range; these say how many
## have a peak at the same position, which is what a sequence picked for testing needs.
cp <- rd(file.path(D, "consensus.peaks.tsv"))
ps <- rd(file.path(D, "consensus.peak_support.tsv.gz"))
if (!is.null(cp) && !is.null(ps) && nrow(cp) && nrow(ps)) {
  cl <- rd(file.path(D, "consensus_labels.tsv"))
  if (!is.null(cl) && nrow(cl)) {
    lab <- cl[, .(labels = paste(unique(label), collapse = ",")), by = .(consensus_peak_id, feature_set)]
    cp <- merge(cp, dcast(lab, consensus_peak_id ~ feature_set, value.var = "labels"),
                by = "consensus_peak_id", all.x = TRUE)
  }
  cg <- rd(file.path(D, "consensus_nearest_gene.tsv"))
  if (!is.null(cg) && nrow(cg)) {
    cp <- merge(cp, cg[, .(consensus_peak_id, nearest_gene = gene, distance_to_gene = distance)],
                by = "consensus_peak_id", all.x = TRUE)
  }
  ci <- rd(file.path(D, "consensus_input_overlap.tsv"))
  cp <- merge(cp, if (!is.null(ci) && nrow(ci)) ci else
              data.table(consensus_peak_id = character(), n_input_peak_sets = integer()),
              by = "consensus_peak_id", all.x = TRUE)
  cp[is.na(n_input_peak_sets), n_input_peak_sets := 0L]
  cp[, likely_artifact := n_input_peak_sets > 0]
  setorder(cp, -n_samples, -n_conditions, chrom, rep_summit)
  wt(cp, cfg, "table06e_consensus_peaks")

  ## every peak of every sample, carrying its consensus peak's annotation: the table to query when
  ## choosing sequences to test
  ann <- intersect(c("repeatmasker", "censat", "censat_secondary", "nearest_gene", "distance_to_gene",
                     "n_input_peak_sets", "likely_artifact"), names(cp))
  ps <- merge(ps, cp[, c("consensus_peak_id", ann), with = FALSE], by = "consensus_peak_id", all.x = TRUE)
  setorder(ps, -n_support, -n_conditions, -signal_value, sample_id)
  wt(ps, cfg, "table06f_peak_support")

  ## Replicates stay separate here: how reproducible one sample's peaks are is a per-sample property.
  sm <- ps[, .(n_peaks = .N,
               median_support = as.numeric(median(n_support)),
               pct_supported = round(100 * mean(n_support > 0), 1),
               pct_2_or_more = round(100 * mean(n_support > 1), 1),
               pct_supported_covering = round(100 * mean(n_support_covering > 0), 1),
               median_nearest_support_bp = as.numeric(median(nearest_support_bp, na.rm = TRUE))),
           by = sample_id]
  setorder(sm, -pct_supported)
  wt(sm, cfg, "table06g_support_by_sample")

  n_el <- uniqueN(ps$sample_id)
  brk <- function(x) cut(x, breaks = c(-1, 0, 1, 2, 4, Inf),
                         labels = c("none", "1", "2", "3-4", "5 or more"))
  sb <- ps[, .(n = .N), by = .(sample_id, bucket = brk(n_support))][, pct := 100 * n / sum(n), by = sample_id]
  p14 <- ggplot(sb, aes(sample_id, pct, fill = bucket)) + geom_col(width = 0.8) +
    scale_fill_brewer(palette = "YlGnBu", direction = -1, name = "Supporting\nsamples") +
    coord_flip() + labs(x = NULL, y = "Peaks (%)", title = "How well each sample's peaks are supported elsewhere",
                        subtitle = sprintf("Another sample with a summit within %d bp; %d samples eligible",
                                           cfg$regions$consensus_radius %||% 150, n_el)) + theme_x()
  save_plot(p14, cfg, "fig06e_peak_support_by_sample", 10, max(4, 1.5 + 0.35 * n_el))
  fig_note(cfg, "fig06e_peak_support_by_sample",
           sprintf("%d peaks over %d samples; %.1f%% have at least one supporting sample.",
                   nrow(ps), n_el, 100 * mean(ps$n_support > 0)))

  sig <- ps[!is.na(signal_value) & signal_value > 0]
  if (nrow(sig)) {
    p15 <- ggplot(sig, aes(factor(n_support), signal_value)) +
      geom_boxplot(outlier.size = 0.3, fill = "#2a78d6", alpha = 0.6) + scale_y_log10() +
      labs(x = "Supporting samples", y = "Peak signal (MACS fold enrichment, log scale)",
           title = "Is a peak's strength related to how well it is supported?") + theme_x()
    save_plot(p15, cfg, "fig06f_support_vs_signal", max(7, 2 + 0.6 * uniqueN(sig$n_support)), 4.5)
    fig_note(cfg, "fig06f_support_vs_signal",
             sprintf("%d peaks with a signal value; boxes are the interquartile range.", nrow(sig)))
  }

  sens <- rd(file.path(D, "consensus.sensitivity.tsv"))
  if (!is.null(sens) && nrow(sens)) {
    wt(sens, cfg, "table06h_support_sensitivity")
    sl <- melt(sens, id.vars = "radius_bp",
               measure.vars = c("pct_peaks_with_support", "pct_peaks_2_or_more"),
               variable.name = "k", value.name = "pct")
    sl[, k := factor(k, levels = c("pct_peaks_with_support", "pct_peaks_2_or_more"),
                     labels = c("1 or more", "2 or more"))]
    p16 <- ggplot(sl, aes(radius_bp, pct, colour = k)) + geom_line() + geom_point() +
      scale_colour_manual(values = c("1 or more" = "#2a78d6", "2 or more" = "#d64a2a"),
                          name = "Supporting\nsamples") +
      labs(x = "Summit-to-summit radius counted as the same locus (bp)", y = "Peaks with support (%)",
           title = "Does the support hold up as the radius tightens?") + theme_x()
    save_plot(p16, cfg, "fig06g_support_sensitivity", 7, 4.5)
    fig_note(cfg, "fig06g_support_sensitivity",
             sprintf("Radii %s bp; the configured radius is %d bp.",
                     paste(sens$radius_bp, collapse = ", "), cfg$regions$consensus_radius %||% 150))
  }

  ## UpSet on consensus peaks: the locus-specific counterpart of fig06c
  if (!is.null(gv) && gv %in% names(S) && requireNamespace("UpSetR", quietly = TRUE)) {
    gl <- unique(merge(ps[, .(consensus_peak_id, sample_id)], S[, c("sample_id", gv), with = FALSE],
                       by = "sample_id")[!is.na(get(gv)), .(consensus_peak_id, grp = as.character(get(gv)))])
    csets <- split(gl$consensus_peak_id, gl$grp)
    if (length(csets) >= 2) {
      fu <- function() print(UpSetR::upset(UpSetR::fromList(csets), nsets = length(csets), nintersects = 30,
                                           order.by = "freq", mainbar.y.label = "Shared consensus peaks",
                                           sets.x.label = paste("Consensus peaks per", gv),
                                           main.bar.color = "#2a78d6"))
      save_pheatmap(fu, cfg, paste0("fig06h_consensus_upset_", gv), width = 11, height = 6.5)
      fig_note(cfg, paste0("fig06h_consensus_upset_", gv),
               sprintf("Samples grouped by '%s' (%d groups); a consensus peak belongs to a group if any sample in it has a peak at that summit.",
                       gv, length(csets)))
    }
  }
}
