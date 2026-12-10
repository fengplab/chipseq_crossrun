#!/usr/bin/env Rscript
## DNA physical properties (step 12): tables and figures from work/dna_physics/tests.tsv (bin/dna_physics_test.py)
## and the per-family run_info files (bin/dna_physics_sites.py).
## Tables:  table05a_dna_physics_background (target vs GC-matched random positions),
##          table05b_dna_physics_bound (in-peak vs matched out-of-peak sites), table05c_dna_physics_sets
## Figures: fig05a_dna_physics_background, fig05b_dna_physics_bound
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "utils.R"))
cfg <- args_config()
dp <- cfg$dna_physics %||% list()
fdr <- as.numeric(dp[["fdr"]] %||% 0.05)
D <- file.path(cfg$work, "dna_physics")
clear_figures(cfg, "^fig05[ab]_dna_physics_")
te <- rd(file.path(D, "tests.tsv"))
if (is.null(te)) stop(file.path(D, "tests.tsv"), " missing: run step 12 from the start")
te[, significant := !is.na(q) & q < fdr]
ri <- rbindlist(lapply(list.files(D, "\\.run_info\\.tsv$", full.names = TRUE), function(f) {
  x <- fread(f); as.data.table(setNames(as.list(x$value), x$key))
}), fill = TRUE)
if (nrow(ri)) wt(ri, cfg, "table05c_dna_physics_sets")

FEAT_LAB <- c(core_MGW = "Core: minor groove width", core_ProT = "Core: propeller twist", core_Roll = "Core: roll",
              core_HelT = "Core: helix twist", core_EP = "Core: electrostatic potential",
              window_MGW = "Window: minor groove width", window_ProT = "Window: propeller twist", window_Roll = "Window: roll",
              window_HelT = "Window: helix twist", window_EP = "Window: electrostatic potential",
              nuc_occ_centre = "Nucleosome occupancy (centre)", nuc_occ_mean147 = "Nucleosome occupancy (147 bp)",
              aww_period = "10-bp A/T periodicity", cpg_oe = "CpG observed/expected")
for (cmp in c("background", "bound")) {
  x <- te[comparison == cmp]
  name <- if (cmp == "background") "table05a_dna_physics_background" else "table05b_dna_physics_bound"
  wt(x[order(unit_type, unit_id, feature)], cfg, name)
  pd <- x[status == "tested"]
  if (!nrow(pd)) { msg("no ", cmp, " comparison tested"); next }
  num <- suppressWarnings(as.numeric(sub("^\\D*(\\d+).*$", "\\1", pd$unit_id)))
  ord <- unique(pd[order(unit_type, is.na(num), num, unit_id), unit_id])
  pd[, unit := factor(unit_id, levels = rev(ord))]
  pd[, feat := ifelse(feature %in% names(FEAT_LAB), FEAT_LAB[feature], feature)]
  pd[, feat := factor(feat, levels = unique(c(FEAT_LAB[names(FEAT_LAB) %in% pd$feature], sort(unique(feat)))))]
  pd[, utype := factor(fifelse(unit_type == "family", "Families", "Modules"), levels = c("Families", "Modules"))]
  lim <- max(0.2, quantile(abs(pd$smd), 0.98, na.rm = TRUE))
  fig <- if (cmp == "background") "fig05a_dna_physics_background" else "fig05b_dna_physics_bound"
  p <- ggplot(pd, aes(feat, unit, fill = pmax(-lim, pmin(lim, smd)))) + geom_tile(colour = "white") +
    geom_text(aes(label = ifelse(significant, "*", "")), size = 3, vjust = 0.75) +
    facet_grid(utype ~ ., scales = "free_y", space = "free_y") +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-lim, lim),
                         name = "Standardised\ndifference") +
    labs(x = NULL, y = NULL,
         title = if (cmp == "background") "DNA physical properties of motif sites vs GC-matched random positions"
                 else "DNA physical properties of bound (in-peak) vs unbound motif sites",
         subtitle = sprintf("%s\n* q < %g (block bootstrap, %s resamples, p floor %.0e; BH within families and within modules)",
                            if (cmp == "background") "Each family's genome-wide sites minus GC-matched random genome positions"
                            else "In-peak sites minus out-of-peak sites of the same family matched on CenSat class and GC",
                            fdr, format(max(pd$resamples), big.mark = ","), min(pd$p_floor))) +
    theme_minimal(base_size = 9) + theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank(),
                                         plot.title.position = "plot")
  save_plot(p, cfg, fig, max(6, 3 + 0.35 * nlevels(pd$feat)), max(4, 2 + 0.16 * nlevels(pd$unit)))
  fig_note(cfg, fig, sprintf("%d families and %d modules tested; %d of %d tests significant.",
                             uniqueN(pd[unit_type == "family", unit_id]), uniqueN(pd[unit_type == "module", unit_id]),
                             pd[significant == TRUE, .N], nrow(pd)))
}
