## Motif-family statistics used by R/10_motifs.R (repeat-likeness, Table 2). Kept here so they can be unit-tested
## (tests/test_motif_stats.R) without a pipeline run.
suppressPackageStartupMessages(library(data.table))

## Site spacing summary per family, from a table of family_id x spacing (bp, >= 2) x n (site pairs).
##   spacing_mode      most common spacing
##   spacing_mode_frac share of pairs at spacing_mode
##   periodic_frac     share of pairs within +/- 1 bp of a multiple of spacing_mode (NA if the mode is < 3 bp)
##   periodic_chance   the share expected by chance: the fraction of all whole spacings 2..(largest observed spacing of
##                     the family) that satisfy the same rule, i.e. for pairs spread evenly over the observed range.
##                     It is about 3 / spacing_mode, so 0.30 for a 10 bp mode: a 10 bp mode with periodic_frac 0.3 is
##                     no evidence of periodicity at all.
##   periodic_excess   (periodic_frac - periodic_chance) / (1 - periodic_chance): 0 = chance, 1 = every pair periodic,
##                     negative = fewer periodic pairs than chance
##   n_spacings        total site pairs
spacing_summary <- function(per) {
  if (!nrow(per)) return(data.table(family_id = character(), spacing_mode = integer(), spacing_mode_frac = numeric(),
                                    periodic_frac = numeric(), periodic_chance = numeric(), periodic_excess = numeric(),
                                    n_spacings = numeric()))
  per[, {
    mode <- spacing[which.max(n)]
    tot <- sum(n)
    near_multiple <- function(d) (d %% mode) %in% c(0, 1, mode - 1)
    pf <- if (mode >= 3) sum(n[near_multiple(spacing)]) / tot else NA_real_
    pc <- if (mode >= 3) mean(near_multiple(2:max(spacing))) else NA_real_
    pe <- if (mode >= 3 && pc < 1) (pf - pc) / (1 - pc) else NA_real_
    .(spacing_mode = mode, spacing_mode_frac = max(n) / tot, periodic_frac = pf, periodic_chance = pc,
      periodic_excess = pe, n_spacings = tot)
  }, by = family_id]
}

## Repeat type of a repeat-consensus sequence name: the name before '#', with one trailing lowercase variant letter
## removed when it follows an upper-case letter or digit (ALRa, ALRb -> ALR; BSRb -> BSR; Tigger16a -> Tigger16;
## L1P4b_5end and HSATII are unchanged).
repeat_type <- function(x) sub("^(.*[A-Z0-9])[a-z]$", "\\1", sub("#.*$", "", x))

## Which repeat a family comes from, from its matches to repeat consensus sequences.
## dfam: one row per family x consensus sequence with columns family_id, dfam_sequence, best_p (FIMO p).
## The best match must be at least min_gap orders of magnitude (log10) better than the best match to any OTHER repeat
## type; otherwise the identity is "ambiguous". With only one repeat type matched there is no competitor: the gap is NA
## and the identity is named.
repeat_consensus_identity <- function(dfam, min_gap = 2) {
  d <- copy(dfam)[order(family_id, best_p)]
  d[, rtype := repeat_type(dfam_sequence)]
  d[, {
    other <- which(rtype != rtype[1])
    gap <- if (length(other)) log10(best_p[other[1]]) - log10(best_p[1]) else NA_real_
    .(repeat_consensus_hit = dfam_sequence[1], repeat_consensus_p = best_p[1],
      repeat_consensus_runner_up = if (length(other)) dfam_sequence[other[1]] else NA_character_,
      repeat_consensus_runner_up_p = if (length(other)) best_p[other[1]] else NA_real_,
      repeat_consensus_gap_log10 = gap,
      repeat_consensus_identity = if (is.na(gap) || gap >= min_gap) rtype[1] else "ambiguous",
      n_repeat_consensus_hit = uniqueN(dfam_sequence))
  }, by = family_id]
}
