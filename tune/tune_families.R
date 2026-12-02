#!/usr/bin/env Rscript
## Motif-family tuning grid (run by tune/tune_families.sh; see its --help).
## Usage: Rscript tune/tune_families.R config.yaml --tune-dir DIR --dists a,b --evalues x,y --overlaps x,y
##          --min-cols i,j [--split-max 0.5] [--within-min 0.5]
## For every combination it clusters the discovered motifs exactly as step 04 would (R/family_clustering.R, with
## the config's family_cut_height, family_linkage and family_informative_col_prob) and scores the families with
## where the motifs' sites fall in the peak windows (tune-dir/motif_site_pairs.tsv):
##   within   for each family with >= 2 scored members, the lowest site co-occupancy between two of its members.
##            Frame-shifted copies of one motif hit the same positions, so a low value means the family holds
##            motifs that do not sit together (e.g. unrelated motifs, or neighbouring pieces of a repeat).
##   between  site co-occupancy between the representatives of two different families. A high value means one
##            motif was split into two families.
##   samples  share of families holding motifs discovered in >= 2 samples (real motifs are rediscovered).
## Recommended setting: among settings with no split pair (between < --split-max for every pair of families) and
## every scored family coherent (within >= --within-min), the one with the most families, counting only families
## with at least one motif that passes the config's own information gate (family_min_informative_cols): otherwise
## keeping degenerate motifs, each as a family of its own, would always "win". Ties: more multi-sample families,
## then the setting closest to the current config. The information gate is therefore reported, not optimised:
## keep the config's value unless the grid shows a reason to change it. If no setting qualifies, the one with the
## fewest split pairs, then the fewest incoherent families, then the most families.
## Motifs with too few sites (tune_families.sh --min-sites) are clustered but not scored.
## Outputs in the tune dir: family_tuning_grid.tsv, family_tuning_families.tsv, family_tuning_members.tsv,
## family_tuning.png/.pdf, recommended_config.yaml, family_tuning_record.tsv
here <- dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "..", "R", "utils.R"))
source(file.path(here, "..", "R", "family_clustering.R"))
cfg <- args_config()
mc <- cfg$motifs
a <- commandArgs(TRUE)[-1]
opt <- function(n, d = NULL) { i <- match(n, a); if (is.na(i)) d else a[i + 1] }
nums <- function(n, d) as.numeric(strsplit(opt(n, d), ",")[[1]])
td <- opt("--tune-dir"); if (is.null(td)) stop("--tune-dir is required")
dists <- strsplit(opt("--dists", "pearson"), ",")[[1]]
evalues <- nums("--evalues", "0.05"); overlaps <- nums("--overlaps", "0.5"); mincols <- nums("--min-cols", "8")
split_max <- as.numeric(opt("--split-max", "0.5")); within_thr <- as.numeric(opt("--within-min", "0.5"))
if (anyNA(c(evalues, overlaps, mincols, split_max, within_thr))) stop("grid values must be numbers")
cut_h <- mc$family_cut_height %||% 0.5
linkage <- mc$family_linkage %||% "complete"
inf_p <- mc$family_informative_col_prob %||% 0.6
cur <- list(dist = mc$family_tomtom_dist %||% "pearson", evalue = mc$family_evalue %||% 0.05,
            overlap = mc$family_min_overlap_frac %||% 0.5, mincols = mc$family_min_informative_cols %||% 8)

pw <- read_meme_pwms(file.path(cfg$work, "motifs", "all_discovered.meme"))
ids <- names(pw$pwm)
info <- motif_info(pw, inf_p)
xm <- rd(file.path(cfg$tables, "xstreme_motifs.tsv"))
sp <- fread(file.path(td, "motif_site_pairs.tsv"))
ms <- fread(file.path(td, "motif_sites.tsv"))
scored <- ms[compared == TRUE, motif_uid]
## symmetric lookup of site similarity between scored motifs (pairs absent from the table: no shared sites = 0)
key <- function(x, y) paste(pmin(x, y), pmax(x, y), sep = "\t")
simv <- setNames(sp$similarity, key(sp$family_a, sp$family_b))
sim_of <- function(x, y) { v <- simv[key(x, y)]; v[is.na(v)] <- 0; unname(v) }
msg(sprintf("%d motifs, %d with enough sites to score; grid %d dist x %d evalue x %d overlap x %d min-cols; %s linkage, cut %g",
            length(ids), length(scored), length(dists), length(evalues), length(overlaps), length(mincols), linkage, cut_h))

tts <- setNames(lapply(dists, function(d) {
  f <- file.path(td, "tomtom", paste0("tomtom_", d, ".tsv"))
  if (!file.exists(f)) stop("missing ", f, " (tune_families.sh runs Tomtom first)")
  read_tomtom(f)
}), dists)

grid <- CJ(dist = dists, evalue = evalues, overlap = overlaps, mincols = mincols, sorted = FALSE)
grid[, setting := sprintf("S%03d", .I)]
rows <- list(); fams_all <- list(); members_all <- list()
for (k in seq_len(nrow(grid))) {
  g <- grid[k]
  res <- cluster_motifs(ids, tts[[g$dist]], info, g$evalue, cut_h, linkage, g$overlap, g$mincols)
  if (!length(res$cluster)) {
    rows[[k]] <- data.table(setting = g$setting, n_dropped = nrow(res$dropped), n_families = 0L); next
  }
  fam <- name_families(res$cluster, xm)
  ## within-family coherence
  wf <- fam[, {
    m <- intersect(motif_uid, scored)
    if (length(m) < 2) .(n_scored = length(m), within_min = NA_real_, within_median = NA_real_) else {
      cp <- combn(m, 2)
      s <- sim_of(cp[1, ], cp[2, ])
      .(n_scored = length(m), within_min = min(s), within_median = median(s))
    }
  }, by = family_id]
  ## between families: representatives (the best-ranked scored member when the representative has too few sites)
  rep <- fam[motif_uid %in% scored][order(family_id, -is_representative)][, .SD[1], by = family_id]
  bt <- if (nrow(rep) > 1) {
    cp <- combn(rep$motif_uid, 2)
    data.table(fa = rep$family_id[match(cp[1, ], rep$motif_uid)], fb = rep$family_id[match(cp[2, ], rep$motif_uid)],
               s = sim_of(cp[1, ], cp[2, ]))
  } else data.table(fa = character(), fb = character(), s = numeric())
  fam <- merge(fam, info[, .(motif_uid, informative_cols)], by = "motif_uid")
  fs <- fam[, .(n_members = .N, n_samples = family_n_samples[1], representative = motif_uid[is_representative][1],
                rep_consensus = consensus[is_representative][1],
                core = any(informative_cols >= cur$mincols)), by = family_id]
  fs <- merge(fs, wf, by = "family_id")
  fs[, max_to_other_family := vapply(family_id, function(f) { v <- bt[fa == f | fb == f, s]; if (length(v)) max(v) else NA_real_ }, 0)]
  fams_all[[k]] <- cbind(setting = g$setting, fs)
  members_all[[k]] <- fam[, .(setting = g$setting, family_id, motif_uid, sample_id, consensus, is_representative,
                              informative_cols)]
  multi <- wf[!is.na(within_min)]
  rows[[k]] <- data.table(
    setting = g$setting, n_dropped = nrow(res$dropped), n_families = uniqueN(fam$family_id),
    n_families_core = fs[core == TRUE, .N],
    n_singletons = fs[n_members == 1, .N], n_families_scored = nrow(multi),
    within_min = if (nrow(multi)) min(multi$within_min) else NA_real_,
    within_median = if (nrow(multi)) median(multi$within_median) else NA_real_,
    n_incoherent = multi[within_min < within_thr, .N],
    between_max = if (nrow(bt)) max(bt$s) else NA_real_, n_split_pairs = bt[s >= split_max, .N],
    frac_multi_sample = mean(fs$n_samples >= 2))
}
res <- merge(grid, rbindlist(rows, fill = TRUE), by = "setting")
res[, eligible := n_families > 0 & n_split_pairs == 0 & n_incoherent == 0]
res[, is_current := dist == cur$dist & abs(evalue - cur$evalue) < 1e-12 & abs(overlap - cur$overlap) < 1e-12 &
                    mincols == cur$mincols]
res[, dist_from_current := (dist != cur$dist) + abs(log10(evalue / cur$evalue)) + abs(overlap - cur$overlap) * 10 +
                           abs(mincols - cur$mincols) / 4]
pick <- if (res[eligible == TRUE, .N]) {
  res[eligible == TRUE][order(-n_families_core, -frac_multi_sample, dist_from_current)][1]
} else res[n_families > 0][order(n_split_pairs, n_incoherent, -n_families, dist_from_current)][1]
res[, recommended := setting == pick$setting]
res[, dist_from_current := NULL]
setorder(res, -recommended, -eligible, -n_families_core)
fwrite(res, file.path(td, "family_tuning_grid.tsv"), sep = "\t", na = "NA", quote = FALSE)
fwrite(rbindlist(fams_all), file.path(td, "family_tuning_families.tsv"), sep = "\t", na = "NA", quote = FALSE)
fwrite(rbindlist(members_all), file.path(td, "family_tuning_members.tsv"), sep = "\t", na = "NA", quote = FALSE)
qual <- if (pick$eligible) "meets both criteria" else
  "NO setting met both criteria: the least-bad one is recommended; widen the grid or relax --split-max / --within-min"
msg(sprintf("recommended %s (%s): dist %s, family_evalue %g, family_min_overlap_frac %g, family_min_informative_cols %d -> %d families (%d dropped motifs, %d split pairs, %d incoherent families)",
            pick$setting, qual, pick$dist, pick$evalue, pick$overlap, as.integer(pick$mincols), pick$n_families,
            pick$n_dropped, pick$n_split_pairs, pick$n_incoherent))
if (res[is_current == TRUE, .N]) {
  cr <- res[is_current == TRUE]
  msg(sprintf("current config (%s): %d families, %d split pairs, %d incoherent families", cr$setting, cr$n_families,
              cr$n_split_pairs, cr$n_incoherent))
}

## recommended values, ready to paste into the motifs: block
writeLines(c(sprintf("# Family tuning %s on %s (%s)", pick$setting, format(Sys.time(), "%Y-%m-%d %H:%M"), qual),
             "# Paste into the motifs: block of the config (replacing the same keys); later runs use them without stopping.",
             sprintf("  family_tomtom_dist: %s", pick$dist),
             sprintf("  family_evalue: %g", pick$evalue),
             sprintf("  family_min_overlap_frac: %g", pick$overlap),
             sprintf("  family_min_informative_cols: %d", as.integer(pick$mincols)),
             sprintf("  # unchanged and used for the grid: family_cut_height %g, family_linkage %s, family_informative_col_prob %g",
                     cut_h, linkage, inf_p)),
           file.path(td, "recommended_config.yaml"))
fwrite(data.table(setting = c("recommended_setting", "criteria", "family_tomtom_dist", "family_evalue",
                              "family_min_overlap_frac", "family_min_informative_cols", "family_cut_height",
                              "family_linkage", "family_informative_col_prob", "split_max", "within_min", "n_motifs",
                              "n_motifs_scored", "n_families", "fimo_thresh", "R"),
                  value = c(pick$setting, qual, pick$dist, pick$evalue, pick$overlap, pick$mincols, cut_h, linkage, inf_p,
                            split_max, within_thr, length(ids), length(scored), pick$n_families, mc$fimo_thresh %||% 1e-4,
                            R.version.string)),
       file.path(td, "family_tuning_record.tsv"), sep = "\t", quote = FALSE)

## figure: families vs split pairs, coloured by the least coherent family; one panel per Tomtom distance
pd <- copy(res[n_families > 0])
pd[, label := fifelse(recommended & is_current, paste0(setting, " recommended = current"),
                fifelse(recommended, paste0(setting, " recommended"), fifelse(is_current, paste0(setting, " current"), "")))]
set.seed(1)   # jitter only: settings with identical results would hide each other
pd[, `:=`(xj = n_families_core + runif(.N, -0.15, 0.15), yj = n_split_pairs + runif(.N, -0.08, 0.08))]
pd[, within_plot := pmax(within_min, 0, na.rm = FALSE)]
gp <- ggplot(pd, aes(xj, yj)) +
  geom_point(aes(colour = within_plot, shape = eligible), size = 2.2, alpha = 0.85) +
  geom_point(data = pd[recommended == TRUE], shape = 21, size = 5, colour = "black", stroke = 0.9) +
  geom_point(data = pd[is_current == TRUE], shape = 22, size = 5, colour = "grey30", stroke = 0.7) +
  geom_text(data = pd[nzchar(label)], aes(label = label), size = 2.6, vjust = -1.6, hjust = 0.1) +
  scale_x_continuous(breaks = function(l) unique(floor(pretty(l)))) +
  scale_y_continuous(breaks = function(l) unique(floor(pretty(l)))) +
  facet_wrap(~dist, labeller = labeller(dist = function(x) paste("Tomtom -dist", x))) +
  scale_colour_gradient(low = "#B2182B", high = "#2166AC", limits = c(0, 1), na.value = "grey60",
                        name = "least coherent\nfamily (within)") +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 4), name = "meets both\ncriteria") +
  labs(x = sprintf("number of families (with a motif of >= %d informative columns)", as.integer(cur$mincols)), y = sprintf("split pairs (families whose sites coincide >= %g)", split_max),
       title = "Motif-family settings: more families without splitting one motif in two",
       subtitle = sprintf("%d motifs (%d scored by their sites). Circle: recommended; square: current config. Each point is one family_evalue x min_overlap_frac x min_informative_cols\nsetting (slightly jittered; exact values in family_tuning_grid.tsv).",
                          length(ids), length(scored))) +
  theme_minimal(base_size = 9) + theme(plot.title.position = "plot")
ggsave(file.path(td, "family_tuning.png"), gp, width = 10, height = 6.5, dpi = 150, bg = "white")
ggsave(file.path(td, "family_tuning.pdf"), gp, width = 10, height = 6.5)
msg("wrote ", td, "/family_tuning_grid.tsv, family_tuning_families.tsv, family_tuning_members.tsv, family_tuning.png, recommended_config.yaml")
