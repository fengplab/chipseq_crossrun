## Binding models, step 18 (after R/65_design.R): site coverage of every model term in every model class, and the
## site gate. Needs the bin table (step 17) and, for module terms, the modules of step 05.
## A term (motif family, or module term with binding_models.modules.enabled) passes the gate in a class when its
## sites fall in at least binding_models.site_gate.min_bins bins spread over at least min_clusters clusters (satellite
## arrays, or non-array blocks: the units the standard errors are clustered on). Coverage is counted on the bins that
## pass the sequence filter and the CenSat exclusions, before each sample's input filter, so the same terms pass in
## every sample. Level 1 still fits a failing term (it keeps absorbing its own sites) but marks it site_gate = fail,
## and Levels 2-3 leave it out.
## Outputs
##   work/models/term_coverage.tsv                     read by Level 1 (step 19)
##   tables/table09p_models_term_coverage.tsv          the same, one row per term x class (class ALL = pooled fits)
##   tables/table09q_models_site_gate_tuning.tsv       per stratum (primary / secondary), term set and percentile of
##                                                     the coverage over the per-class comparisons:
##                                                     the threshold that gates out the comparisons at or below it,
##                                                     and the share it gates out on its own
## Usage: Rscript R/66_term_coverage.R config.yaml
here <- dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "utils.R")); source(file.path(here, "bin_io.R")); source(file.path(here, "models_lib.R"))
cfg <- args_config(); s <- bm_settings(cfg)
if (!s$enabled) { msg("binding models disabled"); quit(status = 0) }
B <- bin_dir(cfg)
A <- load_model_annot(cfg, B, s)
ex <- attr(A, "excluded")
if (nrow(ex)) msg(sprintf("CenSat classes excluded from the binding models: %s",
                          paste(sprintf("%s (%s bins)", ex$class, format(ex$bins, big.mark = ",")), collapse = ", ")))
fam <- model_families(cfg, s, B)
## primary CenSat classes, and (binding_models.secondary.strata) the secondary classes as their own strata, with
## their own gates: secondary classes are fewer and more clustered in space, so the primary gates are too strict.
strata <- "primary"
n_sec_bins <- sum(A$keep_seq & A$n_secondary > 0)
if (s$secondary_strata) {
  if (n_sec_bins == 0) msg("no bin with a CenSat secondary class: no secondary strata (rerun steps 01 and 17?)")
  else strata <- c(strata, "secondary")
}
cv <- rbindlist(lapply(strata, function(st) term_coverage(cfg, B, A, fam, s, stratum = st)), use.names = TRUE)
if ("secondary" %in% strata) {
  sl <- secondary_long(A, which(A$keep_seq), s)
  msg(sprintf("secondary strata: %s of %s bins with a secondary class enter the fits (%s multi-label bins, %s), %d classes",
              format(uniqueN(sl$i), big.mark = ","), format(n_sec_bins, big.mark = ","),
              format(sum(A$keep_seq & A$n_secondary > 1), big.mark = ","),
              switch(s$secondary_multilabel, hold_out = "held out", duplicate = "in every one of their classes",
                     composite = "their own composite class"), uniqueN(sl$secondary_class)))
}
MD <- file.path(cfg$work, "models"); dir.create(MD, showWarnings = FALSE, recursive = TRUE)
## replaced only when it changes: step 19 reruns every Level 1 task that is older than this file
dst <- file.path(MD, "term_coverage.tsv"); tmp <- paste0(dst, ".tmp")
fwrite(cv, tmp, sep = "\t")
if (file.exists(dst) && identical(unname(tools::md5sum(tmp)), unname(tools::md5sum(dst)))) invisible(file.remove(tmp)) else invisible(file.rename(tmp, dst))
wt(cv, cfg, "table09p_models_term_coverage")

## comparisons the gate is tuned on: term x class pairs that get a per-class fit (class large enough) and have sites
P <- cv[class != "ALL" & per_class_fit == TRUE]
if (!nrow(P)) stop("no term x class comparison with sites in a class large enough for a per-class fit")
pct <- c(0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50)
tun <- rbindlist(lapply(split(P, by = c("stratum", "term_set")), function(x) rbindlist(lapply(c("clusters_with_sites", "bins_with_sites"), function(dim) {
  v <- x[[dim]]
  ## threshold = the percentile's value + 1: the gate (>= threshold to pass) then removes every comparison at or below
  ## that value, i.e. at least that share of the comparisons (more when several share the value)
  thr <- as.integer(quantile(v, pct, type = 1, names = FALSE)) + 1L
  data.table(stratum = x$stratum[1], term_set = x$term_set[1], dimension = dim, percentile = pct, threshold = thr,
             share_gated_out = vapply(thr, function(t) mean(v < t), 0), comparisons = length(v))
}))))
wt(tun, cfg, "table09q_models_site_gate_tuning")

for (st in unique(P$stratum)) for (ts in unique(P[stratum == st]$term_set)) {
  x <- P[stratum == st & term_set == ts]
  gb <- if (st == "primary") s$gate_min_bins else s$secondary_min_cov_bins
  gc_ <- if (st == "primary") s$gate_min_clusters else s$secondary_min_cov_clusters
  msg(sprintf("site gate (min_bins %d, min_clusters %d), %s %s: %d of %d term x class comparisons fail (%.1f%%)",
              gb, gc_, st, ts, sum(x$site_gate == "fail"), nrow(x), 100 * mean(x$site_gate == "fail")))
  for (p in c(0.10, 0.20)) {
    t <- tun[stratum == st & term_set == ts & dimension == "clusters_with_sites" & percentile == p]
    msg(sprintf("  sparsest %d%% by clusters: min_clusters %d would gate out %.1f%% on its own (ties can make it more)",
                round(100 * p), t$threshold, 100 * t$share_gated_out))
  }
}
