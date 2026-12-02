#!/usr/bin/env Rscript
## Step 04b: cluster every de novo motif (all samples) into cross-run motif families.
## The rules are in R/family_clustering.R (shared with the tuning step tune/tune_families.sh):
##   - motifs with fewer than motifs.family_min_informative_cols informative columns are dropped first
##     (work/motifs/dropped_low_information.tsv; they stay in tables/xstreme_motifs.tsv);
##   - pair distance d = min(1, E / family_evalue) from Tomtom (distance motifs.family_tomtom_dist), counted only
##     when the alignment covers >= motifs.family_min_overlap_frac of the shorter motif; other pairs d = 1;
##   - hclust with motifs.family_linkage (complete: every pair in a family has d <= family_cut_height), cut at
##     motifs.family_cut_height.
## Output: work/motifs/families.tsv (motif_uid, sample_id, family_id, is_representative, ...),
##         work/motifs/family_pairs.tsv (pairs that count as similar), work/motifs/dropped_low_information.tsv
here <- dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "utils.R"))
source(file.path(here, "family_clustering.R"))
cfg <- args_config()
mc <- cfg$motifs
thr <- mc$family_evalue %||% 0.05
cut_h <- mc$family_cut_height %||% 0.5
linkage <- mc$family_linkage %||% "complete"
min_ov <- mc$family_min_overlap_frac %||% 0.5
min_inf <- mc$family_min_informative_cols %||% 8
inf_p <- mc$family_informative_col_prob %||% 0.6

meme_f <- file.path(cfg$work, "motifs", "all_discovered.meme")
pw <- read_meme_pwms(meme_f)
ids <- names(pw$pwm)
if (length(ids) == 0) stop("no de novo motifs found in any XSTREME output")
info <- motif_info(pw, inf_p)
tt <- read_tomtom(file.path(cfg$work, "motifs", "tomtom_all_vs_all.tsv"))
res <- cluster_motifs(ids, tt, info, thr, cut_h, linkage, min_ov, min_inf)

xm <- rd(file.path(cfg$tables, "xstreme_motifs.tsv"))
dr <- res$dropped[, .(motif_uid, sample_id = sub("__.*$", "", motif_uid), width, informative_cols, total_ic, mean_ic)]
if (!is.null(xm) && nrow(dr)) dr <- merge(dr, unique(xm[, .(motif_uid, consensus, source)], by = "motif_uid"),
                                          by = "motif_uid", all.x = TRUE)
fwrite(dr, file.path(cfg$work, "motifs", "dropped_low_information.tsv"), sep = "\t", na = "NA", quote = FALSE)
if (!length(res$cluster)) stop("every motif was dropped by motifs.family_min_informative_cols = ", min_inf)
fam <- name_families(res$cluster, xm)
fam <- merge(fam, info[, .(motif_uid, informative_cols, total_ic)], by = "motif_uid", all.x = TRUE)
setorder(fam, family_id, -is_representative)
fwrite(fam, file.path(cfg$work, "motifs", "families.tsv"), sep = "\t", na = "NA", quote = FALSE)
fwrite(res$pairs, file.path(cfg$work, "motifs", "family_pairs.tsv"), sep = "\t", na = "NA", quote = FALSE)
msg(sprintf("%d motifs: %d dropped (< %d informative columns, top base >= %g), %d -> %d families ",
            length(ids), nrow(res$dropped), min_inf, inf_p, length(res$cluster), uniqueN(fam$family_id)),
    sprintf("(%s linkage, Tomtom E <= %g x %g, overlap >= %g of the shorter motif; %d singletons)",
            linkage, cut_h, thr, min_ov, fam[, .N, by = family_id][N == 1, .N]))
