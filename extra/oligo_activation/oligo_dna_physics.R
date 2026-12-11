#!/usr/bin/env Rscript
## DNA physical properties of the transfected oligos vs their cGAS activation (exploratory; companion of
## oligo_motif_activation.R, whose oligo_activation.tsv it reads).
## Usage: Rscript extra/oligo_activation/oligo_dna_physics.R --activation <dir>/oligo_activation.tsv [--out DIR]
##          [--nucleosome auto|yes|no] [--permutations 99999] [--seed 7] [--fdr 0.05]
## Run from the bundle directory, crossrun environment active (needs DNAshapeR; NuPoP for nucleosome occupancy).
## Cluster, login node or laptop: a few dozen short sequences, seconds to minutes.
##   Activation: median_rank of oligo_activation.tsv = median over readouts of each oligo's rank, ranks taken on the
##     log2 folds averaged over replicates (1 = strongest). Oligos without a median rank (skipped there) are left out.
##   Features of each whole oligo (R/dna_physics_lib.R, as in pipeline step 12): DNAshapeR minor groove width,
##     propeller twist, roll, helix twist and electrostatic potential (means over the predicted positions; the 2 bp at
##     each end have no prediction), GC, CpG o/e, 10-bp A/T periodicity (NA for oligos under 32 bp), and NuPoP
##     occupancy at the centre and over the central 147 bp (--nucleosome auto: only when every oligo is >= 147 bp,
##     since NuPoP models nucleosome-length DNA).
##   Test: Spearman rho between each feature and median_rank; two-sided permutation p (median ranks permuted,
##     --permutations times, seeded; floor 1 / (permutations + 1)); BH over features. rho < 0: the feature is higher
##     in oligos that activate more (rank 1 = strongest).
##   Few oligos: treat the result as exploratory. GC correlates with several shape features, so its own row is the
##   first thing to check before reading a shape correlation as independent of composition.
## Writes in --out (default: the folder of --activation): oligo_dna_physics_features.tsv,
## oligo_dna_physics_correlations.tsv, oligo_dna_physics.png/.pdf (temporary names, renamed on success).
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
self <- normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(dirname(self), "..", "..", "R", "dna_physics_lib.R"))
args <- commandArgs(trailingOnly = TRUE)
opt <- list(activation = NULL, out = NULL, nucleosome = "auto", permutations = 99999, seed = 7, fdr = 0.05)
i <- 1
while (i <= length(args)) {
  k <- sub("^--", "", args[i])
  if (k %in% c("h", "help")) { cat(sub("^## ?", "", grep("^##", readLines(self), value = TRUE)), sep = "\n"); quit(save = "no") }
  if (!k %in% names(opt) || i == length(args)) stop("unknown option or missing value: ", args[i])
  opt[[k]] <- args[i + 1]; i <- i + 2
}
`%||%` <- function(a, b) if (is.null(a)) b else a
die <- function(...) { message("[oligo_dna_physics] ERROR: ", ...); quit(save = "no", status = 1) }
say <- function(...) message("[oligo_dna_physics] ", ...)
if (is.null(opt$activation) || !file.exists(opt$activation)) die("--activation <oligo_activation.tsv> is required")
out <- opt$out %||% dirname(opt$activation)
B <- as.integer(opt$permutations); fdr <- as.numeric(opt$fdr)
if (is.na(B) || B < 999) die("--permutations must be >= 999")
if (!opt$nucleosome %in% c("auto", "yes", "no")) die("--nucleosome must be auto, yes or no")
if (!requireNamespace("DNAshapeR", quietly = TRUE)) die("R package DNAshapeR is needed (environment.yml)")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

oa <- fread(opt$activation)
for (c in c("oligo_id", "sequence", "median_rank")) if (!c %in% names(oa)) die(opt$activation, " lacks column ", c)
n0 <- nrow(oa)
oa <- oa[!is.na(median_rank)]
if (nrow(oa) < n0) say("WARNING: ", n0 - nrow(oa), " oligo(s) without a median rank left out: ",
                       paste(setdiff(fread(opt$activation)$oligo_id, oa$oligo_id), collapse = ", "))
if (nrow(oa) < 5) die("fewer than 5 oligos with a median rank")
oa[, sequence := toupper(sequence)]
if (any(grepl("[^ACGT]", oa$sequence))) die("sequences must contain only A, C, G, T")
if (any(nchar(oa$sequence) < 5)) die("oligos shorter than 5 bp have no DNA shape prediction")

tmp <- tempfile("oligo_dp_", tmpdir = out); dir.create(tmp)
fa <- file.path(tmp, "oligos.fa")
writeLines(as.vector(rbind(paste0(">", oa$oligo_id), oa$sequence)), fa)
ft <- shape_means(fa, prefix = "oligo")
if (!identical(ft$id, oa$oligo_id)) die("DNAshapeR output order differs from the input")
gcm <- t(vapply(oa$sequence, gc_cpg, numeric(2)))
ft[, `:=`(gc = gcm[, "gc"], cpg_oe = gcm[, "cpg_oe"], aww_period = vapply(oa$sequence, aww_period, 0))]
use_nuc <- switch(opt$nucleosome, yes = TRUE, no = FALSE, auto = all(nchar(oa$sequence) >= 147))
if (use_nuc) {
  if (!requireNamespace("NuPoP", quietly = TRUE)) die("R package NuPoP is needed for --nucleosome (environment.yml)")
  occ <- t(vapply(oa$sequence, nupop_occupancy, numeric(2), workdir = tmp))
  ft[, `:=`(nuc_occ_centre = occ[, 1], nuc_occ_mean147 = occ[, 2])]
} else say("nucleosome occupancy not computed (", if (opt$nucleosome == "no") "--nucleosome no" else
           sprintf("shortest oligo %d bp < 147", min(nchar(oa$sequence))), ")")
setnames(ft, "id", "oligo_id")
ft <- merge(oa[, .(oligo_id, length = nchar(sequence), median_rank)], ft, by = "oligo_id")

feats <- setdiff(names(ft), c("oligo_id", "length", "median_rank"))
set.seed(as.integer(opt$seed))
perm <- replicate(B, sample(ft$median_rank))                         # the same permutations for every feature
cr <- rbindlist(lapply(feats, function(f) {
  ok <- is.finite(ft[[f]]); x <- rank(ft[[f]][ok]); n <- sum(ok)
  if (n < 5 || stats::var(x) == 0) return(data.table(feature = f, n_oligos = n, rho = NA_real_, p = NA_real_))
  y <- ft$median_rank[ok]
  rho <- stats::cor(x, rank(y))
  rp <- stats::cor(x, apply(perm[ok, , drop = FALSE], 2, rank))
  data.table(feature = f, n_oligos = n, rho = rho, p = (1 + sum(abs(rp) >= abs(rho) - 1e-12)) / (B + 1))
}))
cr[!is.na(p), q := p.adjust(p, "BH")]
cr[, `:=`(significant = !is.na(q) & q < fdr, p_floor = 1 / (B + 1), permutations = B)]
cr <- cr[order(p)]

pd <- melt(ft, id.vars = c("oligo_id", "median_rank"), measure.vars = feats, variable.name = "feature")
pd <- merge(pd, cr[, .(feature, lab = sprintf("%s\nrho %.2f, q %s", feature, rho, ifelse(is.na(q), "NA", format(q, digits = 2))))],
            by = "feature")
pd[, lab := factor(lab, levels = cr[, sprintf("%s\nrho %.2f, q %s", feature, rho, ifelse(is.na(q), "NA", format(q, digits = 2)))])]
p <- ggplot(pd[is.finite(value)], aes(value, median_rank)) + geom_point(size = 1.6) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.4, colour = "grey50") +
  facet_wrap(~lab, scales = "free_x") + scale_y_reverse() +
  labs(x = "Feature value", y = "Median activation rank (1 = strongest, top)",
       title = "Oligo DNA physical properties vs cGAS activation",
       subtitle = sprintf("%d oligos; Spearman rho, permutation p (%s permutations), BH over features; exploratory",
                          nrow(ft), format(B, big.mark = ","))) +
  theme_minimal(base_size = 9) + theme(plot.title.position = "plot")
ncol_f <- ceiling(sqrt(length(feats)))
for (ext in c("png", "pdf")) ggsave(file.path(out, paste0("oligo_dna_physics.tmp.", ext)), p, width = 2.2 * ncol_f + 1,
                                    height = 2 * ceiling(length(feats) / ncol_f) + 1, dpi = 150, bg = "white")
fwrite(ft, file.path(out, "oligo_dna_physics_features.tsv.tmp"), sep = "\t", na = "NA", quote = FALSE)
fwrite(cr, file.path(out, "oligo_dna_physics_correlations.tsv.tmp"), sep = "\t", na = "NA", quote = FALSE)
for (f in c("oligo_dna_physics_features.tsv", "oligo_dna_physics_correlations.tsv"))
  invisible(file.rename(file.path(out, paste0(f, ".tmp")), file.path(out, f)))
for (ext in c("png", "pdf")) invisible(file.rename(file.path(out, paste0("oligo_dna_physics.tmp.", ext)), file.path(out, paste0("oligo_dna_physics.", ext))))
unlink(tmp, recursive = TRUE)
say(sprintf("%d oligos, %d features; %d with q < %g. Strongest: %s", nrow(ft), length(feats), sum(cr$significant), fdr,
            paste(head(cr[!is.na(p), sprintf("%s (rho %.2f, p %.2g)", feature, rho, p)], 3), collapse = ", ")))
say("wrote ", file.path(out, "oligo_dna_physics_correlations.tsv"))
