## Binding models, Levels 2 and 3 (step 20), from the Level 1 tables of every modelled sample.
## Level 2: for each read version x model x repeat class x term set x term (motif family, or module term), the per-sample
##   estimates (with their standard errors) are combined by random-effects meta-analysis (metafor::rma, REML):
##     overall   intercept-only: the effect pooled over samples, with tau2 (spread between samples) and I2
##     terms     meta-regression on the model terms (binding_models.terms; default every term step 18 marks estimable):
##               each term's change in the motif effect relative to the reference level, and the omnibus test QM
##   P-values are BH-adjusted within read version x model x term set (overall) and within read version x model x term set
##   x condition term (terms).
## Level 3: ashr shrinkage of the overall effects (per read version x model x term set) and of each condition term's
##   effects; ranked by the shrunk effect. No significance threshold is applied in the tables.
## Estimates whose term x class fails the site gate (step 18, binding_models.site_gate) are left out of Levels 2-3.
## Families and module terms are pooled, adjusted and shrunk separately (term_set), and so are the primary and the
## secondary CenSat analysis (column stratum): their classes are different strata over partly the same bins, so one
## multiple-testing family across both would be neither independent nor interpretable. The secondary-class
## covariates of the primary fits (term_set secondary_class, kind covariate) are pooled as their own term set.
## Outputs: tables/table09*_models_*.tsv and figures fig09a-fig09e, fig09h, fig09i (see report/figures.yaml).
here <- dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "utils.R")); source(file.path(here, "bin_io.R")); source(file.path(here, "models_lib.R"))
cfg <- args_config(); s <- bm_settings(cfg)
if (!s$enabled) { msg("binding models disabled"); quit(status = 0) }
need_pkgs(c("metafor", "ashr"))
suppressPackageStartupMessages(library(ggplot2))
L1 <- file.path(cfg$work, "models", "level1")
dm <- design_matrix(cfg); terms <- model_terms(cfg, s)
msg("model terms: ", if (nrow(terms)) paste(terms$term, collapse = ", ") else "none (overall effects only)")

rd_all <- function(pat) rbindlist(lapply(Sys.glob(file.path(L1, pat)), function(f) if (file.size(f) > 1) fread(f) else NULL), fill = TRUE)
co <- rd_all("*.coef.tsv"); info <- rd_all("*.info.tsv"); va <- rd_all("*.valid.tsv")
if (!nrow(co)) stop("no Level 1 results in ", L1, ": run step 19 (and its array job) first")
miss <- setdiff(dm$sample_id, unique(co$sample_id))
if (length(miss)) msg("WARNING: no Level 1 results for ", paste(miss, collapse = ", "), "; they are left out of Levels 2-3")
co <- co[sample_id %in% dm$sample_id]
wt(co, cfg, "table09d_models_level1_coefficients"); wt(info, cfg, "table09e_models_level1_info")

## Level 1 files from before the CenSat secondary classes: one stratum, motif terms only
if (!"stratum" %in% names(co)) co[, stratum := "primary"]
if (!"kind" %in% names(co)) co[, kind := "term"]

## ---------------------------------------------------------------- Level 2
if (!"site_gate" %in% names(co)) stop("Level 1 results without site_gate / term_set columns (made before step 18 wrote ",
                                       "term coverage): rerun steps 18-19")
gated <- co[status == "estimated" & kind == "term" & site_gate != "pass", .N, by = .(stratum, arm, term_set)]
for (i in seq_len(nrow(gated))) msg(sprintf("%s reads, %s %s: %d per-sample estimates below the site gate left out",
                                            gated$arm[i], gated$stratum[i], gated$term_set[i], gated$N[i]))
## secondary-class covariates have no site coverage of their own, so no gate applies to them
D <- co[status == "estimated" & (site_gate == "pass" | kind == "covariate") & is.finite(estimate) & is.finite(se) & se > 0]
D <- merge(D, dm, by = "sample_id")
fit_group <- function(g) {
  k <- nrow(g); base <- list(k = k)
  ov <- tryCatch(metafor::rma(yi = g$estimate, sei = g$se, method = if (k >= 3) "REML" else "FE"), error = function(e) NULL)
  o <- if (is.null(ov)) data.table(k = k, estimate = NA_real_, se = NA_real_, ci_low = NA_real_, ci_high = NA_real_, p = NA_real_,
                                   tau2 = NA_real_, I2 = NA_real_, method = "failed") else
    data.table(k = k, estimate = as.numeric(ov$b), se = ov$se, ci_low = ov$ci.lb, ci_high = ov$ci.ub, p = ov$pval,
               tau2 = ov$tau2, I2 = ov$I2, method = ov$method)
  tt <- data.table()
  if (nrow(terms)) {
    use <- terms$term[vapply(terms$term, function(t) length(unique(g[[t]])) > 1, logical(1))]
    dropped <- setdiff(terms$term, use)
    if (length(use) && k > length(use) + 1) {
      X <- as.matrix(g[, ..use])
      mr <- tryCatch(metafor::rma(yi = g$estimate, sei = g$se, mods = X, method = "REML"), error = function(e) NULL)
      if (!is.null(mr)) {
        cf <- data.table(term = sub("^X", "", rownames(mr$beta))[-1], estimate = as.numeric(mr$beta)[-1], se = mr$se[-1],
                         p = mr$pval[-1], qm_p = mr$QMp, tau2_residual = mr$tau2, k = k, status = "estimated")
        cf[, term := use[match(term, make.names(use))] %||% term]
        cf[is.na(term), term := use[seq_len(.N)]]
        tt <- cf
      }
    }
    lack <- setdiff(terms$term, tt$term)
    if (length(lack)) tt <- rbind(tt, data.table(term = lack, estimate = NA_real_, se = NA_real_, p = NA_real_, qm_p = NA_real_,
                                                 tau2_residual = NA_real_, k = k,
                                                 status = ifelse(lack %in% dropped, "no variation among the samples with an estimate",
                                                                 "too few samples for the meta-regression")), fill = TRUE)
  }
  list(o = o, t = tt)
}
keys <- c("stratum", "arm", "model", "class", "term_set", "kind", "term_id")
G <- split(D, by = keys, keep.by = TRUE)
res <- lapply(G, fit_group)
OV <- rbindlist(lapply(seq_along(G), function(i) cbind(G[[i]][1, ..keys], res[[i]]$o)))
TE <- rbindlist(lapply(seq_along(G), function(i) if (nrow(res[[i]]$t)) cbind(G[[i]][1, ..keys], res[[i]]$t) else NULL), fill = TRUE)
OV[, q := bh(p), by = .(stratum, arm, model, term_set)]
if (nrow(TE)) TE[, q := bh(p), by = .(stratum, arm, model, term_set, term)]

## ---------------------------------------------------------------- Level 3 (ashr)
shrink <- function(x) {
  ok <- is.finite(x$estimate) & is.finite(x$se) & x$se > 0
  x[, `:=`(shrunk = NA_real_, shrunk_sd = NA_real_, lfsr = NA_real_)]
  if (sum(ok) >= 3) {
    a <- ashr::ash(x$estimate[ok], x$se[ok], mixcompdist = "normal")
    x[ok, `:=`(shrunk = ashr::get_pm(a), shrunk_sd = ashr::get_psd(a), lfsr = ashr::get_lfsr(a))]
  }
  x
}
OV <- rbindlist(lapply(split(OV, by = c("stratum", "arm", "model", "term_set")), shrink))
OV[, rank := frank(-shrunk, na.last = "keep", ties.method = "min"), by = .(stratum, arm, model, term_set)]
if (nrow(TE)) TE <- rbindlist(lapply(split(TE, by = c("stratum", "arm", "model", "term_set", "term")), shrink))
setorder(OV, stratum, term_set, arm, model, rank, na.last = TRUE)
num4 <- function(x) { for (c in names(x)) if (is.double(x[[c]])) set(x, j = c, value = signif(x[[c]], 4)); x }
wt(num4(copy(OV)), cfg, "table09f_models_motif_effects")
if (nrow(TE)) wt(num4(copy(TE)), cfg, "table09g_models_condition_effects")

## before and after: pooled effect ignoring repeat class vs within repeat class
BA <- dcast(OV[kind == "term" & model %in% c("pooled_unadjusted", "pooled_adjusted")], arm + term_set + term_id ~ model,
            value.var = c("estimate", "se", "shrunk", "shrunk_sd", "lfsr"))
if (nrow(BA)) {
  BA[, `:=`(difference = estimate_pooled_unadjusted - estimate_pooled_adjusted,
            share_explained_by_repeat_context = fifelse(abs(estimate_pooled_unadjusted) > 2 * se_pooled_unadjusted,   # only for a clear unadjusted effect
                                                        1 - estimate_pooled_adjusted / estimate_pooled_unadjusted, NA_real_))]
  wt(num4(copy(BA)), cfg, "table09h_models_before_after")
}
## read versions: all reads vs unique reads, per class and family
if (all(c("all", "uniq") %in% OV$arm)) {
  AG <- dcast(OV[kind == "term" & model == "per_class"], class + term_set + term_id ~ arm, value.var = c("estimate", "se", "shrunk"))
  AG[, same_sign := sign(estimate_all) == sign(estimate_uniq)]
  wt(num4(copy(AG)), cfg, "table09k_models_read_version_agreement")
}
## held-out arrays, summarised over samples
if (nrow(va)) {
  va <- va[sample_id %in% dm$sample_id]
  wt(num4(copy(va)), cfg, "table09j_models_validation_by_sample")
  VS <- va[site_gate == "pass", .(n_samples = .N, mean_delta_mse = mean(delta_mse, na.rm = TRUE), median_delta_mse = median(delta_mse, na.rm = TRUE),
                                   samples_improved = sum(delta_mse > 0, na.rm = TRUE), mean_mse_full = mean(mse_full, na.rm = TRUE)),
           by = .(arm, class, term_set, term_id)]
  VS[, mean_relative_delta := mean_delta_mse / mean_mse_full]
  wt(num4(copy(VS)), cfg, "table09i_models_validation")
  ## families vs modules: held-out MSE of the full model of each set, same folds, per sample and class
  if (all(c("families", "modules") %in% va$term_set)) {
    MF <- dcast(unique(va[, .(sample_id, arm, class, term_set, mse_full)]), sample_id + arm + class ~ term_set, value.var = "mse_full")
    MF <- MF[is.finite(families) & is.finite(modules)]
    if (nrow(MF)) {
      FM <- MF[, .(n_samples = .N, mean_mse_families = mean(families), mean_mse_modules = mean(modules),
                   mean_relative_difference = mean((modules - families) / families),
                   samples_modules_as_good = sum(modules <= families)), by = .(arm, class)]
      wt(num4(copy(FM)), cfg, "table09r_models_family_vs_module_fit")
    }
  }
}

## ---------------------------------------------------------------- figures
## Figures 9a-9e show the motif families (term_set families); Figure 9h the module terms.
A1 <- if ("all" %in% OV$arm) "all" else OV$arm[1]
effects_plot <- function(pc, unit, id, note_what) {
  topf <- pc[, .(m = max(abs(shrunk))), by = term_id][order(-m)][seq_len(min(30, .N)), term_id]
  pd <- pc[term_id %in% topf][, term_id := factor(term_id, rev(topf))]
  ncl <- uniqueN(pd$class)
  ttl <- sprintf("%s effects within repeat classes (%s reads)", unit, A1)
  if (ncl <= 6) {
    ## few classes: one panel per class, shrunk effect with its 95% interval
    p1 <- ggplot(pd, aes(shrunk, term_id)) + geom_vline(xintercept = 0, colour = "grey60") +
      geom_errorbar(aes(xmin = shrunk - 1.96 * shrunk_sd, xmax = shrunk + 1.96 * shrunk_sd), width = 0, orientation = "y", colour = "grey40") +
      geom_point(size = 1.6, colour = "#2a78d6") + facet_wrap(~class, nrow = 1) +
      labs(x = "Effect on binding per unit motif term (shrunk, 95% interval)", y = NULL, title = ttl) + theme_x(9)
    w1 <- max(7, 2.5 + 1.8 * ncl); h1 <- max(4, 1.2 + 0.18 * length(topf))
  } else {
    ## many classes (CenSat, and RepeatMasker with model_classes censat_repeatmasker): one row per term, one column per class; colour = shrunk effect,
    ## dot = lfsr < 0.05 (sign of the effect reliable). One panel per class would exceed ggsave's 50-inch limit.
    lim <- max(abs(pd$shrunk), 1e-6)
    p1 <- ggplot(pd, aes(class, term_id, fill = shrunk)) + geom_tile(colour = "white") +
      geom_point(data = pd[lfsr < 0.05], size = 0.9, colour = "black", show.legend = FALSE) +
      scale_fill_gradient2(low = "#2a78d6", mid = "#f7f7f7", high = "#e34948", limits = c(-lim, lim),
                           name = "Effect per unit\nmotif term\n(shrunk)") +
      labs(x = NULL, y = NULL, caption = "Dot: local false sign rate < 0.05", title = ttl) + theme_x(9) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank(), legend.position = "right")
    w1 <- max(7, 3 + 0.22 * ncl + text_in(as.character(topf), 9)); h1 <- max(4, 1.8 + 0.18 * length(topf) + text_in(unique(pd$class), 9) * 0.7)
  }
  save_plot(p1, cfg, id, w1, h1)
  fig_note(cfg, id, sprintf("%d %s with the largest shrunk effect in any class; %d samples; site gate min_bins %d, min_clusters %d.",
                            length(topf), note_what, uniqueN(co$sample_id), s$gate_min_bins, s$gate_min_clusters))
}
pc <- OV[term_set == "families" & arm == A1 & model == "per_class" & is.finite(shrunk)]
if (nrow(pc)) effects_plot(pc, "Motif", "fig09a_motif_effects", "families")
clear_figures(cfg, "^fig09h_")
pm <- OV[term_set == "modules" & arm == A1 & model == "per_class" & is.finite(shrunk)]
if (nrow(pm)) effects_plot(pm, "Module", "fig09h_module_effects", "module terms (modules, and families without a module)")
## the secondary-class analysis: the same plot with CenSat secondary classes as the strata
clear_figures(cfg, "^fig09i_")
ps <- OV[stratum == "secondary" & term_set == "families" & arm == A1 & model == "per_secondary_class" & is.finite(shrunk)]
if (nrow(ps)) effects_plot(ps, "Motif", "fig09i_motif_effects_secondary_classes", "families, within CenSat secondary classes")
if (nrow(sc <- OV[kind == "covariate" & arm == A1 & model == "per_class" & is.finite(estimate)]))
  wt(num4(copy(sc)), cfg, "table09s_models_secondary_class_covariates")
if (exists("BA") && nrow(BA[term_set == "families" & arm == A1])) {
  bd <- BA[term_set == "families" & arm == A1 & is.finite(shrunk_pooled_unadjusted)]
  bd <- bd[order(-abs(shrunk_pooled_unadjusted))][seq_len(min(30, .N))]
  bd[, term_id := factor(term_id, rev(term_id))]
  p2 <- ggplot(bd, aes(y = term_id)) + geom_vline(xintercept = 0, colour = "grey60") +
    geom_segment(aes(x = shrunk_pooled_unadjusted, xend = shrunk_pooled_adjusted, yend = term_id), colour = "grey50") +
    geom_point(aes(x = shrunk_pooled_unadjusted, colour = "Repeat class ignored"), size = 2) +
    geom_point(aes(x = shrunk_pooled_adjusted, colour = "Within repeat class"), size = 2) +
    scale_colour_manual(values = c("Repeat class ignored" = "#eb6834", "Within repeat class" = "#2a78d6"), name = NULL) +
    labs(x = "Effect on binding per unit motif term (shrunk)", y = NULL, title = "Motif effects before and after the repeat-class comparison") + theme_x(9)
  save_plot(p2, cfg, "fig09b_before_after", 7, max(4, 1.4 + 0.18 * nrow(bd)))
  fig_note(cfg, "fig09b_before_after", sprintf("%d families; pooled over repeat classes, %s reads.", nrow(bd), A1))
}
if (nrow(TE) && nrow(te <- TE[term_set == "families" & arm == A1 & model == "pooled_adjusted" & is.finite(shrunk)])) {
  topf <- te[, .(m = max(abs(shrunk))), by = term_id][order(-m)][seq_len(min(30, .N)), term_id]
  te <- te[term_id %in% topf][, term_id := factor(term_id, rev(topf))]
  lim <- max(abs(te$shrunk), 1e-6)
  p3 <- ggplot(te, aes(term, term_id, fill = shrunk)) + geom_tile(colour = "white") +
    scale_fill_gradient2(low = "#2a78d6", mid = "#f7f7f7", high = "#e34948", limits = c(-lim, lim), name = "Change in\nmotif effect") +
    labs(x = NULL, y = NULL, title = "Condition effects on motif effects (pooled over repeat classes, within class)") + theme_x(9) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank(), legend.position = "right")
  save_plot(p3, cfg, "fig09c_condition_effects", max(6, 3 + 0.6 * uniqueN(te$term)), max(4, 1.6 + 0.18 * length(topf)))
  fig_note(cfg, "fig09c_condition_effects", sprintf("%d terms x %d families (largest shrunk change).", uniqueN(te$term), length(topf)))
}
if (exists("VS") && nrow(vd <- VS[term_set == "families" & arm == A1])) {
  p4 <- ggplot(vd, aes(class, term_id, fill = mean_relative_delta)) + geom_tile(colour = "white") +
    scale_fill_gradient2(low = "#2a78d6", mid = "#f7f7f7", high = "#1baf7a", name = "Held-out MSE\nreduction\n(relative)") +
    labs(x = NULL, y = NULL, title = "Held-out arrays: prediction improvement from each motif family") + theme_x(9) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank(), legend.position = "right")
  save_plot(p4, cfg, "fig09d_validation", max(5, 3 + 0.22 * uniqueN(vd$class) + text_in(unique(vd$term_id), 9)),
            max(4, 1.4 + 0.16 * uniqueN(vd$term_id) + 0.7 * text_in(unique(vd$class), 9)))
  fig_note(cfg, "fig09d_validation", sprintf("%d CenSat classes with at least %d arrays; mean over samples; families passing the site gate.",
                                             uniqueN(vd$class), s$validation_folds))
}
if (exists("AG") && nrow(ag5 <- AG[term_set == "families" & is.finite(estimate_all) & is.finite(estimate_uniq)])) {
  p5 <- ggplot(ag5, aes(estimate_all, estimate_uniq)) +
    geom_hline(yintercept = 0, colour = "grey80") + geom_vline(xintercept = 0, colour = "grey80") +
    geom_abline(linetype = 2, colour = "grey50") + geom_point(alpha = 0.6, colour = "#2a78d6") + facet_wrap(~class, ncol = nc5 <- min(uniqueN(ag5$class), 6)) +
    labs(x = "Effect, all reads", y = "Effect, uniquely placed reads", title = "Motif effects: all reads vs unique reads") + theme_x(9)
  save_plot(p5, cfg, "fig09e_read_versions", max(6, 1 + 2 * nc5), max(4, 1 + 2 * ceiling(uniqueN(ag5$class) / nc5)))
  fig_note(cfg, "fig09e_read_versions", sprintf("%d family x class effects with both read versions.", nrow(ag5)))
}
msg(sprintf("Levels 2-3: %s; %d condition-effect estimates",
            paste(OV[, sprintf("%d %s x class x model x read-version groups", .N, term_set), by = term_set]$V1, collapse = ", "),
            if (nrow(TE)) TE[status == "estimated", .N] else 0L))
