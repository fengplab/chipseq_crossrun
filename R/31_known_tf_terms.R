#!/usr/bin/env Rscript
## Q3b: which TF classes, families, GO biological processes and Reactome pathways the known motifs matched by each
## co-occupancy module belong to (functions and rules: R/tf_terms.R).
## Inputs: work/known/known_motif_index.tsv, work/known/tomtom_reps_vs_known.tsv (family representatives vs the
##         known-motif databases), work/motifs/family_modules.tsv (step 05; optional), tf_class_table (optional),
##         tf_gene_sets (optional; bin/fetch_tf_gene_sets.py)
## Tables:  table04e_module_tf_terms, table04f_module_tf_genes
## Figure:  fig04c_module_tf_terms
here <- dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "utils.R"))
source(file.path(here, "tf_terms.R"))
cfg <- args_config()
mc <- cfg$motifs
ke <- as.numeric(mc$known_evalue %||% 0.05)
tt <- mc$tf_terms %||% list()
min_set <- as.integer(tt[["min_set_size"]] %||% 10)
max_set <- as.integer(tt[["max_set_size"]] %||% 500)
fdr <- as.numeric(tt[["fdr"]] %||% 0.05)
clear_figures(cfg, "^fig04c_module_tf_terms\\.")
for (n in c("table04e_module_tf_terms", "table04f_module_tf_genes")) unlink(file.path(cfg$tables, paste0(n, ".tsv")))

kidx <- rd(file.path(cfg$work, "known", "known_motif_index.tsv"))
if (is.null(kidx)) { msg("no known motif databases configured; skipping TF term enrichment"); quit(save = "no") }
if (!is.null(cfg$tf_class_table) && file.exists(cfg$tf_class_table)) {
  tc <- fread(cfg$tf_class_table)
  kidx <- merge(kidx, tc[, .(motif_id, tf_class, tf_family)], by = "motif_id", all.x = TRUE)
}
mg <- motif_gene_table(kidx)
universe <- unique(mg$gene)
msg(sprintf("known-motif databases: %d motifs, %d TF genes (the universe)", nrow(kidx), length(universe)))

gs <- class_sets(kidx, mg)
if (is.null(gs)) msg("NOTE: no tf_class_table: no JASPAR TF class / family terms")
if (!is.null(cfg$tf_gene_sets)) {
  if (!file.exists(cfg$tf_gene_sets)) stop("tf_gene_sets not found: ", cfg$tf_gene_sets)
  g2 <- fread(cfg$tf_gene_sets, sep = "\t", quote = "", na.strings = "", skip = "source\tterm_id")   # after the # header lines
  miss <- setdiff(c("source", "term_id", "term_name", "gene"), names(g2))
  if (length(miss)) stop("tf_gene_sets lacks column(s): ", paste(miss, collapse = ", "))
  g2[, gene := toupper(gene)]
  gs <- rbind(gs, g2[, .(source, term_id, term_name, gene)])
} else msg("NOTE: no tf_gene_sets: no GO / Reactome terms (bin/fetch_tf_gene_sets.py builds the table)")
if (is.null(gs) || !nrow(gs)) { msg("no term sources (tf_class_table, tf_gene_sets): skipping TF term enrichment"); quit(save = "no") }
for (s in unique(gs$source)) {
  a <- length(intersect(universe, gs[source == s, gene]))
  msg(sprintf("%s: %d terms; %d of %d universe TF genes annotated (%.0f%%)", s, uniqueN(gs[source == s, term_id]),
              a, length(universe), 100 * a / length(universe)))
}

tr <- read_tomtom(file.path(cfg$work, "known", "tomtom_reps_vs_known.tsv"))
if (is.null(tr) || !nrow(tr[e_value <= ke])) { msg("no family representative matches a known motif at E <= ", ke, "; skipping"); quit(save = "no") }
matches <- unique(tr[e_value <= ke, .(family_id = query, motif_id = target, e_value)])[order(family_id, e_value)]
unk <- setdiff(matches$motif_id, kidx$motif_id)
if (length(unk)) stop(length(unk), " Tomtom target(s) not in known_motif_index.tsv, e.g. ", unk[1])

feat <- rd(file.path(cfg$work, "motifs", "family_rep_features.tsv"))
fams <- sort(unique(c(if (!is.null(feat)) feat$family_id, matches$family_id)))
mods_f <- file.path(cfg$work, "motifs", "family_modules.tsv")
mods <- if (file.exists(mods_f)) fread(mods_f, na.strings = "NA") else NULL
if (!is.null(mods) && "membership" %in% names(mods)) mods <- mods[membership == "primary"]   # primary members only
m <- if (is.null(mods)) data.table(family_id = character(), module_id = character()) else
  unique(mods[!is.na(module_id) & family_id %in% fams, .(family_id, module_id = as.character(module_id))])
m <- rbind(m, data.table(family_id = setdiff(fams, m$family_id), module_id = setdiff(fams, m$family_id)))
sets <- split(m$family_id, m$module_id)
if (is.null(mods)) msg("NOTE: no co-occupancy modules: every family is tested on its own")

## gene table: what each module's TF count is made of
gt <- merge(matches, kidx[, .(motif_id, alt_id)], by = "motif_id")
gt <- merge(gt, mg, by = "motif_id", allow.cartesian = TRUE)
gt <- merge(gt, m, by = "family_id", allow.cartesian = TRUE)
ann <- gs[, .(sources = paste(sort(unique(source)), collapse = ";")), by = gene]
gt <- merge(gt, ann, by = "gene", all.x = TRUE)
gt[is.na(sources), sources := "none"]
setcolorder(gt, c("module_id", "family_id", "motif_id", "alt_id", "e_value", "gene", "sources"))
wt(gt[order(module_id, family_id, e_value, gene)], cfg, "table04f_module_tf_genes")

res <- tf_term_enrichment(matches, sets, mg, gs, universe, min_set, max_set)
if (!nrow(res)) { msg("no module TF overlaps any term within ", min_set, "-", max_set, " universe genes"); quit(save = "no") }
res[, significant := q < fdr]
wt(res, cfg, "table04e_module_tf_terms")
msg(sprintf("%d module x term tests; %d significant at q < %g (BH within each source): %s", nrow(res), res[significant == TRUE, .N],
            fdr, paste(res[, .(n = sum(significant)), by = source][, sprintf("%s %d", source, n)], collapse = ", ")))

## figure: significant terms (or, without any, the 3 smallest p per source), modules as columns
keys <- if (res[significant == TRUE, .N]) res[significant == TRUE] else res[order(p)][, head(.SD, 3), by = source]
keys <- keys[, .(pmin = min(p)), by = .(source, term_id)][order(pmin)][, head(.SD, 15), by = source]   # <= 15 terms per source
pd <- res[keys[, .(source, term_id)], on = .(source, term_id)]
pd[, lab := ifelse(nchar(term_name) > 60, paste0(substr(term_name, 1, 57), "..."), term_name)]
pd[, lab := factor(paste(source, lab, sep = " | "), levels = rev(unique(paste(source, lab, sep = " | ")[order(source, term_name)])))]
pd[, module_id := factor(module_id, levels = sort(unique(module_id)))]
pd[, src := factor(source)]
p20 <- ggplot(pd, aes(module_id, lab)) +
  geom_point(aes(size = n_overlap, colour = pmin(-log10(q), 10), shape = significant)) +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), name = sprintf("q < %g", fdr)) +
  scale_colour_gradient(low = "grey85", high = "#B2182B", limits = c(0, NA), name = "-log10 q") + scale_size_area(max_size = 5, name = "TFs") +
  facet_grid(src ~ ., scales = "free_y", space = "free_y") +
  scale_y_discrete(labels = function(x) sub("^.* \\| ", "", x)) +
  labs(x = "Module (members: table04e, column families)", y = NULL,
       title = "Terms of the TFs whose known motifs each module matches",
       subtitle = sprintf("Tomtom E <= %g; one-sided Fisher test against the TFs of the motif databases;\nBH within each source", ke)) +
  theme_minimal(base_size = 9) + theme(axis.text.x = element_text(angle = 45, hjust = 1), strip.text.y = element_text(angle = 0),
                                       panel.grid.minor = element_blank(), plot.title.position = "plot")
save_plot(p20, cfg, "fig04c_module_tf_terms", max(6, 4 + 0.35 * nlevels(pd$module_id)), max(4, 2 + 0.18 * nlevels(pd$lab)))
fig_note(cfg, "fig04c_module_tf_terms",
         sprintf("%d modules x %d terms shown (%s); universe %d TF genes from the known-motif databases.",
                 nlevels(pd$module_id), nlevels(pd$lab),
                 if (res[significant == TRUE, .N]) "terms significant in at least one module" else "no term significant: the 3 smallest p per source",
                 length(universe)))
