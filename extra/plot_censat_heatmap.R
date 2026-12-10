## Heatmap of motif sites by CenSat class, one row per family (by family number), one column per class.
## Usage: Rscript extra/plot_censat_heatmap.R <table> [out.png]
##   <table>: tables/table02f_genome_sites_by_censat.tsv (genome-wide sites), or the in-peak table made from
##            work/scan/*.site_labels.tsv (columns family_id, label, n_sites, total_sites, pct_of_family_sites)
library(data.table); library(ggplot2)
a <- commandArgs(TRUE); f <- a[1]; out <- if (length(a) > 1) a[2] else "sites_by_family_censat_heatmap.png"
x0 <- fread(f); x <- copy(x0)
genome <- "class_bp" %in% names(x0)          # tables/table02f_genome_sites_by_censat.tsv (genome-wide sites)
for (c in c("family_id", "label", "n_sites", "total_sites", "pct_of_family_sites"))
  if (!c %in% names(x)) stop(f, " lacks column ", c)
# fill every family x class pair (a class with no sites of a family is 0%, not missing)
x <- CJ(family_id = unique(x$family_id), label = unique(x$label))[x, on = .(family_id, label), `:=`(
  n_sites = i.n_sites, pct = i.pct_of_family_sites)][is.na(n_sites), `:=`(n_sites = 0L, pct = 0)]
# families by family number (F001 at the top; ids without a number after them, alphabetically); classes by total
# sites, outside_censat last
ids <- unique(x$family_id); num <- suppressWarnings(as.numeric(sub("^\\D*(\\d+).*$", "\\1", ids)))
fam_ord <- ids[order(is.na(num), num, ids)]
cls_ord <- x[label != "outside_censat", .(n = sum(n_sites)), by = label][order(-n), label]
tot <- unique(x0[, .(family_id, total_sites)])
lab <- setNames(sprintf("%s (n=%d)", tot$family_id, tot$total_sites), tot$family_id)
x[, family_lab := factor(lab[family_id], levels = lab[rev(fam_ord)])]
x[, label := factor(label, levels = c(cls_ord, intersect("outside_censat", unique(label))))]
p <- ggplot(x, aes(label, family_lab, fill = pct)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  geom_text(aes(label = ifelse(pct >= 1, sprintf("%.0f", pct), "")), size = 2.3) +
  scale_fill_gradient(low = "white", high = "#B2182B", limits = c(0, 100), name = "% of family's\nsites") +
  labs(x = "CenSat class (site midpoint)",
       y = if (genome) "Motif family (genome-wide sites)" else "Motif family (total sites, summed over samples)",
       title = if (genome) "Genome-wide motif sites by CenSat class" else "Motif sites in peaks by CenSat class") +
  theme_minimal(base_size = 9) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank(), plot.title.position = "plot")
ggsave(out, p, width = max(5, 2 + 0.45 * nlevels(x$label)), height = max(3, 1.2 + 0.18 * nlevels(x$family_lab)),
       dpi = 300, limitsize = FALSE)
cat("wrote", out, ":", nlevels(x$family_lab), "families x", nlevels(x$label), "classes\n")
