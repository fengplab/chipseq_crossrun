#!/usr/bin/env Rscript
## fig08d / table08i: a condition's replicates are POOLED and the median insert shift taken from the pooled
## fragment distribution. The case that matters is where the pooled median differs from every summary of the
## per-library medians -- that is why this is computed from the per-class histograms and not from table08f.
## Usage: Rscript tests/test_insert_shift_pooling.R
suppressPackageStartupMessages({library(data.table); library(ggplot2)})
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "..", "R", "utils.R"))
ok <- function(cond, what) if (isTRUE(cond)) cat("  ok:", what, "\n") else stop("FAIL: ", what)

## the block under test, copied from R/60_qc.R
wmed <- function(size, n) { o <- order(size); cw <- cumsum(n[o]) / sum(n); size[o][which(cw >= .5)[1]] }
pool_shift <- function(pairs, ins) {
  cond <- pairs[, .(condition = short_id(sample_id), ip, ctl)]
  pool <- function(lib) merge(lib, ins, by = "library_id", allow.cartesian = TRUE)[
    , .(med = wmed(insert_size, n), n_frag = sum(n)), by = .(condition, class, class_name)]
  sh <- merge(pool(unique(cond[, .(condition, library_id = ip)])),
              pool(unique(cond[!is.na(ctl), .(condition, library_id = ctl)]))[
                , .(condition, class, med_ctl = med, n_ctl = n_frag)], by = c("condition", "class"))
  sh <- merge(sh, cond[, .(n_replicates = uniqueN(ip), n_controls = uniqueN(ctl[!is.na(ctl)])), by = condition],
              by = "condition")
  sh[n_frag >= 50 & n_ctl >= 50][, shift := med - med_ctl][]
}
hist1 <- function(lib, sizes, ns) data.table(library_id = lib, class = 1L, class_name = "hor",
                                             insert_size = sizes, n = ns)

## REP1: 100 fragments at 100 bp. REP2: 900 at 200 bp. Pooled median = 200; the mean of the two medians is 150
## and their weighted mean 190 -- neither is the median of the pool.
ins <- rbind(hist1("ipA1", c(100L, 200L), c(100L, 0L)),
             hist1("ipA2", c(100L, 200L), c(0L, 900L)),
             hist1("ctlA", c(100L, 200L), c(500L, 500L)))
pairs <- data.table(sample_id = c("A_REP1", "A_REP2"), ip = c("ipA1", "ipA2"), ctl = c("ctlA", "ctlA"))
sh <- pool_shift(pairs, ins)
ok(nrow(sh) == 1, "one row per condition and class, not one per replicate")
ok(sh$med == 200, "the IP median comes from the pooled fragments (200), not the mean of the medians (150)")
ok(sh$n_frag == 1000, "the pooled IP fragment count is the sum over replicates")
ok(sh$n_ctl == 1000, "the shared control is counted ONCE, not once per replicate")
ok(sh$n_controls == 1 && sh$n_replicates == 2, "the replicate and control counts are reported")
ok(sh$shift == 200 - sh$med_ctl, "the shift is the difference of the two pooled medians")

## distinct controls per replicate are both pooled
ins2 <- rbind(hist1("ipB1", 150L, 100L), hist1("ipB2", 150L, 100L),
              hist1("ctlB1", 100L, 100L), hist1("ctlB2", 300L, 100L))
pairs2 <- data.table(sample_id = c("B_REP1", "B_REP2"), ip = c("ipB1", "ipB2"), ctl = c("ctlB1", "ctlB2"))
sh2 <- pool_shift(pairs2, ins2)
ok(sh2$n_ctl == 200 && sh2$n_controls == 2, "two distinct controls are both pooled")

## the 50-fragment floor applies to the pooled counts
ins3 <- rbind(hist1("ipC1", 150L, 30L), hist1("ipC2", 150L, 30L), hist1("ctlC", 150L, 60L))
sh3 <- pool_shift(data.table(sample_id = c("C_REP1", "C_REP2"), ip = c("ipC1", "ipC2"), ctl = "ctlC"), ins3)
ok(nrow(sh3) == 1 && sh3$n_frag == 60, "two replicates of 30 fragments pass the floor once pooled")

## one tile per condition, no overplotting
b <- ggplot_build(ggplot(sh, aes(condition, class_name, fill = shift)) + geom_tile())$data[[1]]
ok(nrow(b) == 1, "one tile per condition and class (two replicates previously drew two tiles on one cell)")
## --- the two figures that keep the replicates separate instead -------------------------------------
## fig04a known-motif dotplot: full sample ids, so two replicates are two positions
dd <- data.table(sample_id = c("S_REP1", "S_REP2"), label = "CTCF", q = c(2, 40))
dd[, sample := factor(sample_id, levels = unique(sample_id))]
bp <- ggplot_build(ggplot(dd, aes(sample, label)) + geom_point(aes(size = q)))$data[[1]]
ok(length(unique(bp$x)) == 2, "fig04a: replicates are separate points (both previously sat at one x)")

## fig09f similarity: full sample ids, so the annotation frame has unique row names
sg <- c("S_REP1", "S_REP2")
S <- matrix(1, 2, 2, dimnames = list(sg, sg))
ann <- data.frame(virus = c("HSV-1", "HSV-1"), stringsAsFactors = FALSE)
r <- try({ rownames(ann) <- sg; TRUE }, silent = TRUE)
ok(isTRUE(r) && !anyDuplicated(rownames(S)),
   "fig09f: unique dimnames and annotation row names (short ids raised 'duplicate row.names are not allowed')")
cat("[test] insert-shift pooling and replicate-separate figures: all checks passed\n")
