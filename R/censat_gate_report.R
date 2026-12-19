#!/usr/bin/env Rscript
## Standalone: what the CenSat secondary-class gates would keep, on the bin table that is already built.
## Runs the same coverage computation as step 18 (R/66_term_coverage.R) without fitting anything or writing into
## the pipeline's outputs, so the gates can be chosen before the models are rerun.
##   Usage: Rscript R/censat_gate_report.R config.yaml [out_dir]
## Needs: work/annot/censat.secondary_sets.tsv (step 01) and the bin table with its secondary_set column (step 17).
## Writes out_dir (default <work>/models/gate_report/):
##   secondary_class_coverage.tsv  per secondary class: bins, clusters (arrays / blocks), terms with sites, and how
##                                 many term x class comparisons pass each candidate gate
##   gate_grid.tsv                 for every candidate (min_bins, min_clusters): the share of comparisons gated out
##                                 and the classes left with no term at all
## Nothing here changes a model: pick the pair you want and put it in binding_models.secondary.site_gate.
here <- dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "utils.R")); source(file.path(here, "bin_io.R")); source(file.path(here, "models_lib.R"))
a <- commandArgs(TRUE)
cfg <- args_config(); s <- bm_settings(cfg)
B <- bin_dir(cfg)
OUT <- if (length(a) > 1) a[2] else file.path(cfg$work, "models", "gate_report")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
if (!file.exists(file.path(B, "secondary_sets.tsv")))
  stop(B, "/secondary_sets.tsv not found: rerun step 01 and step 17 with repeats.secondary_classes on")
A <- load_model_annot(cfg, B, s)
if (!sum(A$keep_seq & A$n_secondary > 0)) stop("no bin that passes the filters has a CenSat secondary class")
fam <- model_families(cfg, s, B)
cv <- term_coverage(cfg, B, A, fam, s, stratum = "secondary")

sl <- secondary_long(A, which(A$keep_seq), s)
bins <- cbind(A[sl$i, .(cluster)], class = sl$secondary_class)[
  , .(bins = .N, clusters = uniqueN(cluster)), by = class]
P <- cv[class != "ALL"]
cov_by_class <- merge(bins, P[, .(terms_with_sites = uniqueN(term_id)), by = .(class, term_set)], by = "class", all.x = TRUE)
setorder(cov_by_class, -bins)
fwrite(cov_by_class, file.path(OUT, "secondary_class_coverage.tsv"), sep = "\t")

## candidate gates: the share of term x class comparisons each pair removes, and the classes it empties
grid <- CJ(min_bins = c(5L, 10L, 20L, 30L, 50L), min_clusters = c(2L, 3L, 4L, 5L, 10L))
gg <- rbindlist(lapply(unique(P$term_set), function(ts) {
  x <- P[term_set == ts]
  grid[, {
    pass <- x$bins_with_sites >= min_bins & x$clusters_with_sites >= min_clusters
    .(term_set = ts, comparisons = nrow(x), passing = sum(pass), share_gated_out = 1 - mean(pass),
      classes_with_a_term = uniqueN(x$class[pass]), classes = uniqueN(x$class),
      median_terms_per_class = if (any(pass)) as.numeric(median(x[pass, .N, by = class]$N)) else 0)
  }, by = .(min_bins, min_clusters)]
}))
fwrite(gg, file.path(OUT, "gate_grid.tsv"), sep = "\t")

msg(sprintf("%d secondary classes over %s bins (%s multi-label bins %s); %d classes have at least %d bins (binding_models.secondary.min_bins_per_class)",
            nrow(bins), format(sum(bins$bins), big.mark = ","),
            format(sum(A$keep_seq & A$n_secondary > 1), big.mark = ","),
            switch(s$secondary_multilabel, hold_out = "held out", duplicate = "counted in each class", composite = "as composite classes"),
            sum(bins$bins >= s$secondary_min_bins), s$secondary_min_bins))
msg(sprintf("current setting (min_bins %d, min_clusters %d) gates out %.1f%% of the term x class comparisons",
            s$secondary_min_cov_bins, s$secondary_min_cov_clusters,
            100 * gg[min_bins == s$secondary_min_cov_bins & min_clusters == s$secondary_min_cov_clusters][1]$share_gated_out))
print(gg[term_set == gg$term_set[1]][order(min_bins, min_clusters)])
msg("wrote ", file.path(OUT, "secondary_class_coverage.tsv"), " and ", file.path(OUT, "gate_grid.tsv"))
