#!/usr/bin/env Rscript
## DNA physical properties, step 2 of 3 (steps/23_dna_physics.sh): features of every site of one family's site sets
## (bin/dna_physics_sites.py output). Features and their definitions: R/dna_physics_lib.R.
## Usage: Rscript R/dna_physics_features.R PREFIX NUCLEOSOME(true|false) NUC_MAX_PER_SET SEED
##   core_*    DNAshapeR on the motif site (PREFIX.core.fa)
##   window_*  DNAshapeR on the window centred on the midpoint (PREFIX.window.fa); gc and cpg_oe on that window
##   aww_period and nuc_occ_* on the context window (PREFIX.context.fa); NuPoP on up to NUC_MAX_PER_SET sites per
##   set (seeded random sample; the others are NA), because it runs one sequence at a time
## Writes PREFIX.features.tsv (temporary name, renamed on success).
here <- dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
suppressPackageStartupMessages(library(data.table))
source(file.path(here, "dna_physics_lib.R"))
a <- commandArgs(trailingOnly = TRUE)
if (length(a) != 4) stop("usage: dna_physics_features.R PREFIX NUCLEOSOME NUC_MAX_PER_SET SEED")
pre <- a[1]; do_nuc <- tolower(a[2]) %in% c("true", "1", "yes"); nuc_max <- as.integer(a[3]); seed <- as.integer(a[4])
msg <- function(...) message(sprintf("[dna_physics_features] %s: ", basename(pre)), ...)
st <- fread(paste0(pre, ".sites.tsv"))
if (!nrow(st)) stop("no sites in ", pre, ".sites.tsv")
for (p in c("DNAshapeR", if (do_nuc) "NuPoP"))
  if (!requireNamespace(p, quietly = TRUE)) stop("R package ", p, " is not installed (environment.yml)")

## DNAshapeR writes its prediction files next to the input: work on copies in a private directory
tmp <- paste0(pre, ".tmp_features"); unlink(tmp, recursive = TRUE); dir.create(tmp)   # removed at the end
feat <- data.table(id = st$id)
for (sc in c("core", "window")) {
  f <- file.path(tmp, paste0(sc, ".fa")); file.copy(paste0(pre, ".", sc, ".fa"), f)
  sm <- shape_means(f, prefix = sc)
  if (!identical(sm$id, st$id)) stop(sc, ".fa records are not in the order of sites.tsv")
  feat <- cbind(feat, sm[, -1])
  msg(sc, ": ", nrow(sm), " sequences")
}
win <- read_fa(paste0(pre, ".window.fa"))
w <- substring(win$seq, 3, nchar(win$seq) - 2)                       # drop the 2-bp pentamer pads
gcm <- t(vapply(w, gc_cpg, numeric(2)))
feat[, `:=`(gc = gcm[, "gc"], cpg_oe = gcm[, "cpg_oe"])]
ctx <- read_fa(paste0(pre, ".context.fa"))
if (!identical(ctx$id, st$id)) stop("context.fa records are not in the order of sites.tsv")
feat[, aww_period := vapply(ctx$seq, aww_period, 0)]
feat[, `:=`(nuc_occ_centre = NA_real_, nuc_occ_mean147 = NA_real_)]
if (do_nuc) {
  set.seed(seed)
  pick <- st[, .(id = if (.N > nuc_max) sample(id, nuc_max) else id), by = set]$id
  nd <- file.path(tmp, "nupop"); dir.create(nd)
  t0 <- Sys.time()
  occ <- t(vapply(match(pick, ctx$id), function(i) nupop_occupancy(ctx$seq[i], nd), numeric(2)))
  feat[match(pick, id), `:=`(nuc_occ_centre = occ[, 1], nuc_occ_mean147 = occ[, 2])]
  msg(sprintf("NuPoP: %d sequences in %.0f s", length(pick), as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}
fwrite(feat, paste0(pre, ".features.tsv.tmp"), sep = "\t", na = "NA", quote = FALSE)
invisible(file.rename(paste0(pre, ".features.tsv.tmp"), paste0(pre, ".features.tsv")))
unlink(tmp, recursive = TRUE)
msg("wrote ", pre, ".features.tsv (", nrow(feat), " sites, ", ncol(feat) - 1, " features)")
