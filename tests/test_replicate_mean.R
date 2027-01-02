#!/usr/bin/env Rscript
## replicate_mean(): the mean of a per-sample value over each condition's replicates, used by fig03b.
## Before this existed, fig03b mapped x = short_id(sample_id) over per-sample rows, so geom_col stacked the
## replicates of a condition and a two-replicate bar showed twice the real percentage.
## Usage: Rscript tests/test_replicate_mean.R
suppressPackageStartupMessages({library(data.table); library(ggplot2)})
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "..", "R", "utils.R"))
ok <- function(cond, what) if (isTRUE(cond)) cat("  ok:", what, "\n") else stop("FAIL: ", what)

## A: two replicates, one of them without hsat2 at all.  B: one replicate.  C: in the run but with no rows here.
x <- data.table(sample_id = c("A_REP1", "A_REP1", "A_REP2", "B_REP1"),
                lab = c("hor", "hsat2", "hor", "hor"), pct = c(40, 20, 60, 30))
samples <- c("A_REP1", "A_REP2", "B_REP1", "C_REP1")
m <- replicate_mean(x, samples)
ok(m[condition == "A" & lab == "hor", pct] == 50, "two replicates are averaged, not summed (40 and 60 -> 50)")
ok(m[condition == "A" & lab == "hsat2", pct] == 10, "a group missing in one replicate counts as 0 there (20 -> 10)")
ok(m[condition == "B" & lab == "hor", pct] == 30, "a single replicate is unchanged")
ok(m[condition == "A", unique(n)] == 2 && m[condition == "B", unique(n)] == 1, "n reports the replicates averaged")
ok(nrow(m[condition == "C"]) == 0, "a sample with no rows adds no group, but is in the denominator of its own condition")

## the denominator includes a sample that has no rows in x
x2 <- data.table(sample_id = "D_REP1", lab = "hor", pct = 80)
ok(replicate_mean(x2, c("D_REP1", "D_REP2"))[, pct] == 40,
   "a replicate with no CenSat peaks halves its condition's percentage instead of being ignored")

## a sample in x but not in samples is a caller error, not a silent wrong denominator
ok(inherits(try(replicate_mean(x, c("A_REP1", "A_REP2")), silent = TRUE), "try-error"),
   "a condition missing from samples stops rather than dividing by NA")

## what the figure draws: one bar per condition, at the averaged height
b <- ggplot_build(ggplot(m, aes(condition, pct, fill = lab)) + geom_col(width = 0.7))$data[[1]]
tops <- tapply(b$ymax, b$x, max)
ok(length(tops) == 2 && abs(tops[[1]] - 60) < 1e-9 && abs(tops[[2]] - 30) < 1e-9,
   "fig03b bars reach the mean CenSat percentage (A 60, B 30), not the stacked 120")
cat("[test] replicate_mean: all checks passed\n")
