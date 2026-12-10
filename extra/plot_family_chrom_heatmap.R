## Heatmap of motif sites in peaks by chromosome: one row per family (by family number), one column per chromosome.
## Usage: Rscript extra/plot_family_chrom_heatmap.R <table> [out.png] [metric]
##   <table>: tables/table02j_genome_sites_by_chromosome.tsv (work/scan/genome_sites.by_chrom.tsv is the same file)
##   metric : pct    (default) % of the family's in-peak sites that lie on the chromosome
##            count  number of in-peak sites on the chromosome
##            log2   log2(share of the family's in-peak sites on the chromosome / share of the genome the chromosome
##                   covers); 0 = as expected from chromosome length, > 0 enriched. Chromosomes with no in-peak
##                   sites of the family are drawn grey (log2 of 0 is undefined).
## Only sites whose midpoint lies in a peak of any sample are used (column n_sites_in_peaks).
library(data.table); library(ggplot2)
a <- commandArgs(TRUE)
if (length(a) < 1) stop("usage: Rscript extra/plot_family_chrom_heatmap.R <table> [out.png] [pct|count|log2]")
f <- a[1]; out <- if (length(a) > 1) a[2] else "peak_sites_by_family_chromosome_heatmap.png"
metric <- if (length(a) > 2) a[3] else "pct"
if (!metric %in% c("pct", "count", "log2")) stop("metric must be pct, count or log2, not ", metric)
x <- fread(f)
for (c in c("family_id", "chrom", "chrom_length", "n_sites_in_peaks"))
  if (!c %in% names(x)) stop(f, " lacks column ", c)
if (anyDuplicated(x[, .(family_id, chrom)])) stop(f, " has more than one row for a family and chromosome")

# every family x chromosome pair (a chromosome with no sites of a family is 0, not missing)
len <- unique(x[, .(chrom, chrom_length)])
if (anyDuplicated(len$chrom)) stop(f, " gives one chromosome more than one length")
x <- CJ(family_id = unique(x$family_id), chrom = len$chrom)[x, on = .(family_id, chrom), n := i.n_sites_in_peaks][is.na(n), n := 0L]
x[len, on = "chrom", chrom_length := i.chrom_length]
x[, fam_total := sum(n), by = family_id]
x[, pct := ifelse(fam_total > 0, 100 * n / fam_total, 0)]
x[, log2er := ifelse(n > 0, log2((n / fam_total) / (chrom_length / sum(len$chrom_length))), NA_real_)]
cat("families:", uniqueN(x$family_id), "| chromosomes:", nrow(len), "| families with no in-peak sites:",
    uniqueN(x[fam_total == 0, family_id]), "\n")

# families by family number (F001 at the top; ids without a number after them, alphabetically); chromosomes in
# natural order (chr1 ... chr22, chrX, chrY, then anything else alphabetically)
ids <- unique(x$family_id); num <- suppressWarnings(as.numeric(sub("^\\D*(\\d+).*$", "\\1", ids)))
fam_ord <- ids[order(is.na(num), num, ids)]
cn <- len$chrom; core <- sub("^chr", "", cn, ignore.case = TRUE)
rank <- ifelse(grepl("^\\d+$", core), suppressWarnings(as.numeric(core)), ifelse(toupper(core) == "X", 1e3, ifelse(toupper(core) == "Y", 1e3 + 1, 1e4)))
chr_ord <- cn[order(rank, cn)]
tot <- unique(x[, .(family_id, fam_total)])
lab <- setNames(sprintf("%s (n=%d)", tot$family_id, tot$fam_total), tot$family_id)
x[, family_lab := factor(lab[family_id], levels = lab[rev(fam_ord)])]
x[, chrom := factor(chrom, levels = chr_ord)]

p <- ggplot(x, aes(chrom, family_lab)) + geom_tile(colour = "white", linewidth = 0.3)
if (metric == "pct") {
  p <- p + aes(fill = pct) + geom_text(aes(label = ifelse(pct >= 1, sprintf("%.0f", pct), "")), size = 2.3) +
    scale_fill_gradient(low = "white", high = "#B2182B", limits = c(0, max(x$pct, 1)), name = "% of family's\nin-peak sites")
} else if (metric == "count") {
  p <- p + aes(fill = n) + geom_text(aes(label = ifelse(n > 0, format(n, big.mark = ","), "")), size = 2) +
    scale_fill_gradient(low = "white", high = "#B2182B", limits = c(0, max(x$n, 1)), name = "in-peak sites")
} else {
  p <- p + aes(fill = pmax(pmin(log2er, 2), -2)) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-2, 2),
                         na.value = "grey85", name = "log2 enrichment\n(clipped at +/-2)")
}
p <- p + labs(x = "Chromosome (site midpoint)", y = "Motif family (in-peak sites)",
              title = "Motif sites in peaks by chromosome") +
  theme_minimal(base_size = 9) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank(), plot.title.position = "plot")
ggsave(out, p, width = max(5, 2 + 0.4 * nlevels(x$chrom)), height = max(3, 1.2 + 0.18 * nlevels(x$family_lab)),
       dpi = 300, limitsize = FALSE)
cat("wrote", out, ":", nlevels(x$family_lab), "families x", nlevels(x$chrom), "chromosomes, metric", metric, "\n")
