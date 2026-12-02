## Correlate cGAS activation by transfected peak-sequence oligos with the motif families in their sequences.
## Run through extra/oligo_activation/oligo_motif_activation.sh, which scans the oligos with FIMO first.
## Usage: Rscript oligo_motif_activation.R --fimo FILE --fimo-thresh P --features FILE --qpcr SUMMARY.tsv
##          --oligos FASTA --out DIR [--min-group 3] [--permutations 10000] [--seed 20261202] [--fdr 0.1]
##          [--dup-jaccard 0.5] [--dup-k 8] [--reps MEME] [--min-carriers 2] [--exact-max 200000] [--pseudo 0.1]
##   --fimo         FIMO --text output of every family representative on every oligo at --thresh 1 (all positions)
##   --fimo-thresh  p-value below which a position counts as a site (the crossrun's motifs.fimo_thresh)
##   --features     work/motifs/family_rep_features.tsv of the crossrun (family list, consensus, width)
##   --qpcr         PREFIX.summary.tsv from extra/oligo_activation/tidy_qpcr.py
##   --oligos       FASTA of the transfected sequences; record ids must match the layout's oligo_id column
##   --reps         work/motifs/family_reps.meme (needed for the affinity feature; without it affinity is skipped)
## Readouts: every target x dose with oligo conditions and a calibrator (log2 fold = -ddCq), analysed separately.
## Features per oligo and family (both strands; the oligos are treated as double-stranded DNA):
##   site_count  distinct site positions with FIMO p < --fimo-thresh
##   best_score  -log10 of the best FIMO p anywhere in the oligo (continuous; catches sub-threshold matches).
##               Below the site threshold it mostly reflects base composition: oligos full of one repeat leave little
##               room for chance matches to other motifs, so best_score of an absent family can correlate (negatively)
##               with activation whenever the repeat does. Read it together with site_count, not alone.
## Test per readout x feature x family: Spearman rho between the feature and the log2 fold over the oligos.
##   p: two-sided permutation p-value, (1 + #|rho_perm| >= |rho|) / (1 + B), with the same B permutations of the
##      oligos (seeded) for every family of one readout. q: Benjamini-Hochberg over the families tested for that
##      readout and feature.
##   site_count is tested only when >= --min-group oligos have a site and >= --min-group have none.
##
## View 2, presence patterns (oligo_motif_patterns.tsv, oligo_motif_patterns.png/pdf). With 0-2 sites per oligo,
## presence is what the site count carries, and families from one repeat are often carried by exactly the same
## oligos, so no test can tell them apart. Families whose carrier sets (oligos with >= 1 site) are identical are
## merged into one pattern; each pattern is compared between carriers and non-carriers, per readout:
##   median_diff     median log2 fold of carriers - median of non-carriers
##   hl_estimate     Hodges-Lehmann shift (carriers - non-carriers) with its confidence interval (wilcox.test;
##                   hl_ci_level is the level actually achieved: with very few carriers 95% may not be attainable)
##   p_perm          two-sided permutation p of median_diff: all carrier assignments when there are at most
##                   --exact-max of them (p_method exact), otherwise --permutations seeded random ones; BH per readout
##   tested only when >= --min-carriers oligos carry the pattern and >= --min-carriers do not.
##   Patterns are tested one at a time, so a pattern that merely avoids the oligos carrying an active one (or
##   co-occurs with it without being identical) shows an effect of its own: compare carrier lists before reading
##   two significant patterns as two effects.
## View 2b, empirical-Bayes shrinkage (same table): the mean difference and its pooled-variance standard error
## (df = n - 2) of every tested pattern of a readout go to ashr::ash (t likelihood, default uniform mixture with a
## point mass at 0). Patterns carried by few oligos have large standard errors and are pulled toward 0.
##   ash_posterior_mean, ash_posterior_sd, ash_lfsr (local false sign rate: probability the sign is wrong).
##   Needs >= 3 tested patterns in the readout.
## View 3, affinity (feature "affinity" in oligo_motif_association.tsv; oligo_motif_affinity.png/pdf): for every
## family, log10 of the summed likelihood ratio (motif vs background) over every position on both strands,
## computed from the family PWM with --pseudo x background added to each probability and renormalised. It is never
## zero, so it is not sparse, but like best_score it largely tracks base composition. Tested like the Spearman
## features (permutation p, BH per readout).
## Near-duplicate oligos (Jaccard similarity of canonical k-mer sets >= --dup-jaccard) are reported, not merged:
## they are not independent, so a family carried by one duplicated sequence can look stronger than it is.
## No covariates (GC, peak signal, plate position) are adjusted for. Each condition is one transfection measured
## in technical replicate: these are screening statistics over the oligos, not replicated effects.
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
a <- commandArgs(TRUE)
if (!length(a) || a[1] %in% c("-h", "--help")) {
  f <- sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)); h <- readLines(f)
  cat(sub("^## ?", "", h[seq_len(which(!grepl("^##", h))[1] - 1)]), sep = "\n"); quit(status = 0)
}
known <- c("--fimo", "--fimo-thresh", "--features", "--qpcr", "--oligos", "--out", "--min-group", "--permutations",
           "--seed", "--fdr", "--dup-jaccard", "--dup-k", "--reps", "--min-carriers", "--exact-max", "--pseudo")
bad <- setdiff(a[seq(1, length(a), 2)], known)
die <- function(...) { message("[oligo_motif] ERROR: ", ...); quit(status = 1) }
say <- function(...) message("[oligo_motif] ", ...)
if (length(bad) || length(a) %% 2) die("unknown or incomplete options: ", paste(bad, collapse = " "))
opt <- function(n, d = NULL) { i <- match(n, a); if (is.na(i)) d else a[i + 1] }
need <- function(n) { v <- opt(n); if (is.null(v)) die(n, " is required"); v }
num <- function(n, d) { v <- suppressWarnings(as.numeric(opt(n, d))); if (is.na(v)) die(n, " must be a number"); v }
fimo_f <- need("--fimo"); thr <- num("--fimo-thresh", NA); feat_f <- need("--features"); qpcr_f <- need("--qpcr")
fa_f <- need("--oligos"); out <- need("--out")
min_group <- num("--min-group", 3); B <- num("--permutations", 10000); seed <- num("--seed", 20261202)
fdr <- num("--fdr", 0.1); dup_j <- num("--dup-jaccard", 0.5); dup_k <- num("--dup-k", 8)
reps_f <- opt("--reps"); min_carr <- num("--min-carriers", 2); exact_max <- num("--exact-max", 2e5)
pseudo <- num("--pseudo", 0.1)
if (min_carr < 1) die("--min-carriers must be at least 1")
if (!is.null(reps_f) && !file.exists(reps_f)) die("not found: ", reps_f)
if (!requireNamespace("ashr", quietly = TRUE)) die("R package ashr is needed (r-ashr in environment.yml)")
if (thr <= 0 || thr >= 1) die("--fimo-thresh must be between 0 and 1")
if (B < 99) die("--permutations must be at least 99")
for (f in c(fimo_f, feat_f, qpcr_f, fa_f)) if (!file.exists(f)) die("not found: ", f)
dir.create(out, recursive = TRUE, showWarnings = FALSE)

## ---- oligos ------------------------------------------------------------------------------------------------
fl <- readLines(fa_f); fl <- fl[nzchar(trimws(fl))]
hi <- grep("^>", fl)
if (!length(hi) || hi[1] != 1) die(fa_f, " is not a FASTA file")
ol <- data.table(oligo_id = sub("^>(\\S+).*", "\\1", fl[hi]), header = sub("^>", "", fl[hi]),
                 sequence = vapply(seq_along(hi), function(i) {
                   e <- if (i < length(hi)) hi[i + 1] - 1 else length(fl)
                   toupper(paste(trimws(fl[(hi[i] + 1):e]), collapse = "")) }, ""))
if (anyDuplicated(ol$oligo_id)) die("duplicate oligo ids in ", fa_f)
if (any(grepl("[^ACGT]", ol$sequence))) die("oligo sequences must contain only A, C, G, T: ",
                                              paste(ol$oligo_id[grepl("[^ACGT]", ol$sequence)], collapse = ", "))
ol[, length := nchar(sequence)]
ol[, gc_fraction := nchar(gsub("[AT]", "", sequence)) / length]

## ---- activation readouts -------------------------------------------------------------------------------------
q <- fread(qpcr_f, na.strings = "NA", colClasses = list(character = c("dose", "oligo_id", "calibrator")))
for (c in c("target", "condition", "dose", "role", "oligo_id", "calibrator", "log2_fold", "range_flag"))
  if (!c %in% names(q)) die(qpcr_f, " lacks column ", c, " (is it tidy_qpcr.py's .summary.tsv?)")
q[is.na(dose), dose := ""]; q[is.na(oligo_id), oligo_id := ""]; q[is.na(range_flag), range_flag := ""]
q[, readout := ifelse(nzchar(dose), paste0(target, " dose ", dose), target)]
qo <- q[role == "oligo" & !is.na(log2_fold)]
if (!nrow(qo)) die("no oligo conditions with a fold in ", qpcr_f)
miss <- setdiff(unique(qo$oligo_id), ol$oligo_id)
if (length(miss)) die("oligo_id(s) in the qPCR table but not in ", fa_f, ": ", paste(miss, collapse = ", "))
dup <- qo[, .N, by = .(readout, oligo_id)][N > 1]
if (nrow(dup)) die("more than one condition per oligo and readout, e.g. ", dup$oligo_id[1], " in ", dup$readout[1])
unused <- setdiff(ol$oligo_id, qo$oligo_id)
if (length(unused)) say("NOTE: ", length(unused), " oligo(s) in the FASTA have no activation data: ",
                        paste(unused, collapse = ", "))
readouts <- unique(qo$readout)
say(length(readouts), " readouts (", paste(readouts, collapse = "; "), "), ",
    uniqueN(qo$oligo_id), " oligos")

## controls: positive controls should beat every negative control of the same readout
ctl <- q[role != "oligo" & !is.na(log2_fold), .(readout, condition, sample, role, log2_fold, range_flag)]
for (r in unique(ctl$readout)) {
  pos <- ctl[readout == r & role == "positive_control"]; neg <- ctl[readout == r & role == "negative_control"]
  if (nrow(pos) && nrow(neg) && min(pos$log2_fold) <= max(neg$log2_fold))
    say("WARNING: ", r, ": a positive control (", paste(pos$condition, collapse = ", "),
        ") is not above every negative control (", paste(neg$condition, collapse = ", "), ")")
}

## ---- motif features --------------------------------------------------------------------------------------------
feat <- fread(feat_f)
if (!all(c("family_id", "pwm_consensus", "width") %in% names(feat))) die(feat_f, " lacks family_id/pwm_consensus/width")
fi <- fread(fimo_f, sep = "\t", na.strings = c("", "NA"))
setnames(fi, sub("^#", "", names(fi)))
for (c in c("motif_id", "sequence_name", "start", "strand", "p-value"))
  if (!c %in% names(fi)) die(fimo_f, " lacks FIMO column ", c)
setnames(fi, "p-value", "p")
fi[, sequence_name := sub("::.*$", "", sequence_name)]
stray <- setdiff(unique(fi$sequence_name), ol$oligo_id)
if (length(stray)) die("FIMO reports sequences not in the oligo FASTA: ", paste(head(stray), collapse = ", "))
stray <- setdiff(unique(fi$motif_id), feat$family_id)
if (length(stray)) die("FIMO reports motifs not in ", feat_f, ": ", paste(head(stray), collapse = ", "))
grid <- CJ(oligo_id = ol$oligo_id, family_id = feat$family_id)
sc <- fi[, .(site_count = uniqueN(start[p < thr]), best_p = min(p)), by = .(oligo_id = sequence_name, family_id = motif_id)]
sc <- merge(grid, sc, by = c("oligo_id", "family_id"), all.x = TRUE)
sc <- merge(sc, feat[, .(family_id, width)], by = "family_id")
sc <- merge(sc, ol[, .(oligo_id, length)], by = "oligo_id")
## a family scanned over an oligo always gets a best p (thresh 1); none means the motif is longer than the oligo
sc[is.na(best_p) & width <= length, site_count := 0L]
if (sc[is.na(best_p) & width <= length, .N]) {
  say("NOTE: some oligo x family pairs have no FIMO row although the motif fits; treated as 0 sites, no best score")
}
sc[is.na(best_p) & width > length, site_count := NA_integer_]
sc[, best_score := -log10(best_p)]
say("sites (p < ", thr, "): ", sc[!is.na(site_count), sum(site_count)], " over ", nrow(ol), " oligos x ",
    nrow(feat), " families; ", sc[site_count > 0, uniqueN(family_id)], " families with >= 1 site")

## ---- affinity: summed likelihood ratio over all positions and both strands ---------------------------------
read_meme <- function(f) {
  L <- readLines(f)
  bg <- c(A = 0.25, C = 0.25, G = 0.25, T = 0.25)
  bi <- grep("^Background letter frequencies", L)
  if (length(bi)) {
    v <- strsplit(trimws(L[bi[1] + 1]), "\\s+")[[1]]
    if (length(v) >= 8) { bg <- setNames(as.numeric(v[c(2, 4, 6, 8)]), v[c(1, 3, 5, 7)])[c("A", "C", "G", "T")] }
  }
  mi <- grep("^MOTIF ", L)
  pw <- lapply(mi, function(i) {
    h <- grep("^letter-probability matrix", L[i:length(L)])[1] + i - 1
    w <- as.integer(sub(".*w= *([0-9]+).*", "\\1", L[h]))
    m <- do.call(rbind, lapply(strsplit(trimws(L[(h + 1):(h + w)]), "\\s+"), as.numeric))
    if (ncol(m) != 4 || nrow(m) != w) die(f, ": cannot read the matrix of ", L[i])
    colnames(m) <- c("A", "C", "G", "T"); m
  })
  list(bg = bg / sum(bg), pwm = setNames(pw, sub("^MOTIF +(\\S+).*", "\\1", L[mi])))
}
sc[, affinity := NA_real_]
if (!is.null(reps_f)) {
  mm <- read_meme(reps_f)
  miss <- setdiff(feat$family_id, names(mm$pwm))
  if (length(miss)) die(reps_f, " lacks families: ", paste(head(miss), collapse = ", "))
  enc <- function(s) match(strsplit(s, "")[[1]], c("A", "C", "G", "T"))
  rcs <- function(s) chartr("ACGT", "TGCA", paste(rev(strsplit(s, "")[[1]]), collapse = ""))
  aff <- rbindlist(lapply(feat$family_id, function(fam) {
    m <- mm$pwm[[fam]]
    m <- sweep(m + pseudo * matrix(mm$bg, nrow(m), 4, byrow = TRUE), 1, 1 + pseudo, "/")
    llr <- log(m) - matrix(log(mm$bg), nrow(m), 4, byrow = TRUE)          # natural-log likelihood ratio per base
    w <- nrow(m)
    rbindlist(lapply(seq_len(nrow(ol)), function(i) {
      tot <- -Inf
      for (s in list(enc(ol$sequence[i]), enc(rcs(ol$sequence[i])))) {
        if (length(s) < w) next
        sc_ <- vapply(seq_len(length(s) - w + 1), function(st) sum(llr[cbind(seq_len(w), s[st:(st + w - 1)])]), 0)
        mx <- max(sc_, tot); tot <- mx + log(exp(tot - mx) + sum(exp(sc_ - mx)))   # log-sum-exp
      }
      data.table(oligo_id = ol$oligo_id[i], family_id = fam, affinity = if (is.finite(tot)) tot / log(10) else NA_real_)
    }))
  }))
  sc[aff, affinity := i.affinity, on = .(oligo_id, family_id)]
  say("affinity: summed PWM likelihood ratio (pseudo ", pseudo, " x background) for ", nrow(feat), " families")
} else say("NOTE: --reps not given: affinity (view 3) skipped")

## ---- near-duplicate oligos ------------------------------------------------------------------------------------------
rc <- function(s) chartr("ACGT", "TGCA", paste(rev(strsplit(s, "")[[1]]), collapse = ""))
kset <- lapply(ol$sequence, function(s) {
  n <- nchar(s) - dup_k + 1
  if (n < 1) return(character())
  k <- substring(s, seq_len(n), seq_len(n) + dup_k - 1)
  unique(pmin(k, vapply(k, rc, "")))
})
pairs <- rbindlist(lapply(seq_len(nrow(ol) - 1), function(i) rbindlist(lapply((i + 1):nrow(ol), function(j) {
  u <- length(union(kset[[i]], kset[[j]]))
  data.table(oligo_a = ol$oligo_id[i], oligo_b = ol$oligo_id[j],
             jaccard = if (u) length(intersect(kset[[i]], kset[[j]])) / u else 0)
}))))
dpairs <- pairs[jaccard >= dup_j]
## connected components of near-duplicate pairs
grp <- setNames(seq_len(nrow(ol)), ol$oligo_id)
for (k in seq_len(nrow(dpairs))) {
  g1 <- grp[dpairs$oligo_a[k]]; g2 <- grp[dpairs$oligo_b[k]]; grp[grp == g2] <- g1
}
ol[, dup_group := {
  g <- grp[oligo_id]; sz <- table(g)[as.character(g)]
  ifelse(sz > 1, paste0("D", match(g, unique(g[sz > 1]))), "")
}]
say(nrow(dpairs), " near-duplicate oligo pair(s) (", dup_k, "-mer Jaccard >= ", dup_j, ")")

## ---- association ------------------------------------------------------------------------------------------------
set.seed(seed)
res <- list()
for (r in readouts) {
  y <- qo[readout == r][match(ol$oligo_id, oligo_id), log2_fold]
  keep <- !is.na(y)
  ids <- ol$oligo_id[keep]; y <- y[keep]; n <- length(y)
  ## the same permutations for every family and feature of this readout
  perm <- replicate(B, sample.int(n))
  ry <- rank(y)
  ryp <- matrix(ry[perm], nrow = n)
  for (fe in c("site_count", "best_score", if (!is.null(reps_f)) "affinity")) {
    for (fam in feat$family_id) {
      x <- sc[family_id == fam][match(ids, oligo_id)][[fe]]
      ok <- !is.na(x)
      n_with <- sum(x[ok] > 0); n_without <- sum(x[ok] == 0)
      why <- ""
      if (sum(ok) < n) why <- "feature missing for some oligos (motif longer than the oligo, or no FIMO row)"
      else if (fe == "site_count" && (n_with < min_group || n_without < min_group))
        why <- sprintf("fewer than %d oligos with or without a site", min_group)
      else if (length(unique(x)) < 2) why <- "no variation"
      rho <- p <- NA_real_
      if (!nzchar(why)) {
        rx <- rank(x)
        rho <- cor(rx, ry)
        rp <- as.vector(cor(rx, ryp))
        p <- (1 + sum(abs(rp) >= abs(rho) - 1e-12)) / (B + 1)
      }
      res[[length(res) + 1]] <- data.table(
        readout = r, feature = fe, family_id = fam, n_oligos = n, n_with_site = if (fe == "site_count") n_with else NA_integer_,
        n_without_site = if (fe == "site_count") n_without else NA_integer_,
        median_log2_fold_with = if (fe == "site_count" && n_with) median(y[ok][x[ok] > 0]) else NA_real_,
        median_log2_fold_without = if (fe == "site_count" && n_without) median(y[ok][x[ok] == 0]) else NA_real_,
        spearman_rho = rho, p_perm = p, tested = !nzchar(why), not_tested_reason = why)
    }
  }
}
res <- rbindlist(res)
res[, q_bh := NA_real_]
res[tested == TRUE, q_bh := p.adjust(p_perm, "BH"), by = .(readout, feature)]
res <- merge(res, feat[, .(family_id, pwm_consensus, width)], by = "family_id", sort = FALSE)
res[, n_readouts_q := sum(tested & q_bh < fdr, na.rm = TRUE), by = .(family_id, feature)]
setcolorder(res, c("readout", "feature", "family_id", "pwm_consensus", "width"))
setorder(res, feature, readout, p_perm, family_id, na.last = TRUE)
say(res[tested == TRUE, .N], " tests; ", res[tested == TRUE & q_bh < fdr, .N], " with q < ", fdr)

## ---- view 2: presence patterns, carriers vs non-carriers, with empirical-Bayes shrinkage ------------------------------
pres <- dcast(sc[, .(oligo_id, family_id, present = as.integer(!is.na(site_count) & site_count > 0))],
              family_id ~ oligo_id, value.var = "present")
pm <- as.matrix(pres[, -1]); rownames(pm) <- pres$family_id
pm <- pm[feat$family_id, ol$oligo_id, drop = FALSE]
carrier_key <- apply(pm, 1, paste, collapse = "")      # one character per oligo: 1 = carries the family
pat <- data.table(family_id = rownames(pm), carrier_key = carrier_key)[
  , .(families = paste(family_id, collapse = "+"), n_families = .N), by = carrier_key]
pat <- pat[order(-nchar(gsub("0", "", carrier_key)), families)]
pat[, pattern_id := sprintf("P%02d", seq_len(.N))]
pat[, carriers := vapply(carrier_key, function(k) paste(ol$oligo_id[strsplit(k, "")[[1]] == "1"], collapse = ","), "")]
say(nrow(pat), " presence patterns from ", nrow(feat), " families (families with identical carrier sets merged)")
set.seed(seed + 1)
pres_res <- list()
for (r in readouts) {
  y <- qo[readout == r][match(ol$oligo_id, oligo_id), log2_fold]
  keep <- !is.na(y); y <- y[keep]; n <- length(y)
  for (k in seq_len(nrow(pat))) {
    z <- strsplit(pat$carrier_key[k], "")[[1]][keep] == "1"
    n1 <- sum(z); n0 <- n - n1
    out_k <- data.table(readout = r, pattern_id = pat$pattern_id[k], families = pat$families[k],
                        n_families = pat$n_families[k], n_carriers = n1, n_non_carriers = n0,
                        carriers = paste(ol$oligo_id[keep][z], collapse = ","),
                        median_with = if (n1) median(y[z]) else NA_real_,
                        median_without = if (n0) median(y[!z]) else NA_real_,
                        median_diff = NA_real_, hl_estimate = NA_real_, hl_ci_low = NA_real_, hl_ci_high = NA_real_,
                        hl_ci_level = NA_real_, p_perm = NA_real_, p_method = "", mean_diff = NA_real_,
                        se_pooled = NA_real_, tested = FALSE, not_tested_reason = "")
    if (n1 < min_carr || n0 < min_carr) {
      out_k[, not_tested_reason := sprintf("fewer than %d carriers or non-carriers", min_carr)]
    } else {
      d_obs <- median(y[z]) - median(y[!z])
      ncomb <- choose(n, n1)
      if (ncomb <= exact_max) {
        cm <- combn(n, n1)
        dp <- apply(cm, 2, function(ix) median(y[ix]) - median(y[-ix]))
        p <- mean(abs(dp) >= abs(d_obs) - 1e-12); meth <- sprintf("exact (%d assignments)", ncomb)
      } else {
        dp <- replicate(B, { ix <- sample.int(n, n1); median(y[ix]) - median(y[-ix]) })
        p <- (1 + sum(abs(dp) >= abs(d_obs) - 1e-12)) / (B + 1); meth <- sprintf("random (%d permutations)", B)
      }
      wt_ <- suppressWarnings(wilcox.test(y[z], y[!z], conf.int = TRUE, conf.level = 0.95))
      sp <- sqrt((sum((y[z] - mean(y[z]))^2) + sum((y[!z] - mean(y[!z]))^2)) / (n - 2))
      out_k[, `:=`(median_diff = d_obs, hl_estimate = unname(wt_$estimate), hl_ci_low = wt_$conf.int[1],
                   hl_ci_high = wt_$conf.int[2], hl_ci_level = attr(wt_$conf.int, "conf.level"), p_perm = p,
                   p_method = meth, mean_diff = mean(y[z]) - mean(y[!z]), se_pooled = sp * sqrt(1 / n1 + 1 / n0),
                   tested = TRUE)]
    }
    pres_res[[length(pres_res) + 1]] <- out_k
  }
}
pres_res <- rbindlist(pres_res)
pres_res[, q_bh := NA_real_]
pres_res[tested == TRUE, q_bh := p.adjust(p_perm, "BH"), by = readout]
pres_res[, `:=`(ash_posterior_mean = NA_real_, ash_posterior_sd = NA_real_, ash_lfsr = NA_real_, ash_note = "")]
for (r in readouts) {
  ix <- pres_res[, which(readout == r & tested & se_pooled > 0)]
  if (length(ix) < 3) { pres_res[readout == r & tested == TRUE, ash_note := "fewer than 3 tested patterns"]; next }
  n_r <- pres_res$n_carriers[ix[1]] + pres_res$n_non_carriers[ix[1]]
  fit <- ashr::ash(pres_res$mean_diff[ix], pres_res$se_pooled[ix], df = n_r - 2)
  set(pres_res, ix, "ash_posterior_mean", ashr::get_pm(fit))
  set(pres_res, ix, "ash_posterior_sd", ashr::get_psd(fit))
  set(pres_res, ix, "ash_lfsr", ashr::get_lfsr(fit))
}
setorder(pres_res, readout, p_perm, pattern_id, na.last = TRUE)
say(pres_res[tested == TRUE, .N], " pattern tests; ", pres_res[tested == TRUE & q_bh < fdr, .N], " with q < ", fdr,
    "; ", pres_res[!is.na(ash_lfsr) & ash_lfsr < 0.05, .N], " with ash lfsr < 0.05")

## ---- tables -------------------------------------------------------------------------------------------------------
wt <- function(x, f) { fwrite(x, file.path(out, paste0(f, ".tmp")), sep = "\t", na = "NA", quote = FALSE); f }
act <- dcast(qo, oligo_id ~ readout, value.var = "log2_fold")
setnames(act, setdiff(names(act), "oligo_id"), paste0("log2_fold: ", setdiff(names(act), "oligo_id")))
flags <- qo[range_flag != "", .(cq_range_flags = paste(readout, collapse = "; ")), by = oligo_id]
oa <- merge(ol[, .(oligo_id, header, length, gc_fraction, dup_group, sequence)], act, by = "oligo_id", all.x = TRUE)
oa <- merge(oa, flags, by = "oligo_id", all.x = TRUE)
oa[is.na(cq_range_flags), cq_range_flags := ""]
oa <- oa[order(match(oligo_id, ol$oligo_id))]
files <- c(wt(oa, "oligo_activation.tsv"),
           wt(sc[order(match(oligo_id, ol$oligo_id), family_id), .(oligo_id, family_id, site_count, best_p, best_score, affinity)],
              "oligo_motif_sites.tsv"),
           wt(res, "oligo_motif_association.tsv"),
           wt(ctl, "oligo_controls.tsv"),
           wt(pairs[order(-jaccard)][, near_duplicate := jaccard >= dup_j], "oligo_near_duplicates.tsv"),
           wt(pres_res, "oligo_motif_patterns.tsv"))

## ---- figure: rho per family x readout, both features ----------------------------------------------------------------
pd <- res[feature %in% c("site_count", "best_score")]
pd[, lab := ifelse(tested & q_bh < fdr, "*", ifelse(!tested, "n.t.", ""))]
pd[, family := factor(paste(family_id, pwm_consensus), levels = rev(unique(paste(feat$family_id, feat$pwm_consensus))))]
pd[, feature := factor(feature, c("site_count", "best_score"),
                       c(sprintf("site count (p < %g)", thr), "best match score (-log10 p)"))]
g <- ggplot(pd, aes(readout, family, fill = spearman_rho)) + geom_tile(colour = "white") +
  geom_text(aes(label = lab), size = 2.8) + facet_wrap(~feature) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-1, 1),
                       na.value = "grey90", name = "Spearman rho") +
  labs(x = NULL, y = NULL, title = "Motif families in transfected oligos vs activation (log2 fold over calibrator)",
       subtitle = sprintf("%d oligos, one transfection each; no covariates adjusted.\n* q < %g (permutation p, BH per readout and feature); n.t. = not tested (see the table)",
                          uniqueN(qo$oligo_id), fdr)) +
  theme_minimal(base_size = 9) + theme(axis.text.x = element_text(angle = 30, hjust = 1), panel.grid = element_blank(),
                                       plot.title.position = "plot")
h <- max(3, 1.2 + 0.18 * nrow(feat))
w <- max(6, 2.5 + 0.9 * length(readouts) * 2)
ggsave(file.path(out, "oligo_motif_association.png.tmp"), g, width = w, height = h, dpi = 200, device = "png")
ggsave(file.path(out, "oligo_motif_association.pdf.tmp"), g, width = w, height = h, device = "pdf")
files <- c(files, "oligo_motif_association.png", "oligo_motif_association.pdf")

## ---- figure 2: presence patterns (carriers - non-carriers), raw Hodges-Lehmann shift and ash-shrunken mean ---------
fp <- pres_res[tested == TRUE]
if (nrow(fp)) {
  fp[, label := sprintf("%s  %s  (%d/%d)", pattern_id, ifelse(nchar(families) > 40, paste0(substr(families, 1, 38), ".."),
                                                               families), n_carriers, n_carriers + n_non_carriers)]
  fp[, label := factor(label, levels = rev(unique(label[order(pattern_id)])))]
  fp[, mark := ifelse(q_bh < fdr, "*", "")]
  g2 <- ggplot(fp, aes(y = label)) + geom_vline(xintercept = 0, colour = "grey60") +
    geom_segment(aes(x = hl_ci_low, xend = hl_ci_high, yend = label), colour = "grey40") +
    geom_point(aes(x = hl_estimate), colour = "black", size = 1.6) +
    geom_point(aes(x = ash_posterior_mean, colour = ash_lfsr < 0.05), shape = 18, size = 2.6,
               position = position_nudge(y = -0.25), na.rm = TRUE) +
    geom_text(aes(x = hl_ci_high, label = mark), hjust = -0.6, size = 3.5) +
    scale_colour_manual(values = c(`TRUE` = "#B2182B", `FALSE` = "#6BAED6"), name = "ash lfsr < 0.05", drop = FALSE) +
    facet_wrap(~readout, nrow = 1) +
    labs(x = "log2 fold, carriers - non-carriers", y = NULL,
         title = "Motif presence patterns (families with identical carrier sets merged) vs activation",
         subtitle = sprintf(paste0("Black: Hodges-Lehmann shift with CI (level in the table); diamond: ash-shrunken mean difference.\n",
                                   "* q < %g (permutation p of the median difference, BH per readout). (k/n) = carriers / oligos. ",
                                   "One transfection per oligo."), fdr)) +
    theme_minimal(base_size = 9) + theme(plot.title.position = "plot", legend.position = "bottom")
  h2 <- max(3, 1.6 + 0.22 * uniqueN(fp$pattern_id)); w2 <- max(7, 3.5 + 2.2 * length(readouts))
  ggsave(file.path(out, "oligo_motif_patterns.png.tmp"), g2, width = w2, height = h2, dpi = 200, device = "png")
  ggsave(file.path(out, "oligo_motif_patterns.pdf.tmp"), g2, width = w2, height = h2, device = "pdf")
  files <- c(files, "oligo_motif_patterns.png", "oligo_motif_patterns.pdf")
} else say("NOTE: no pattern could be tested: oligo_motif_patterns figure not drawn")

## ---- figure 3: affinity (summed likelihood ratio) rho per family x readout ------------------------------------------
if (!is.null(reps_f)) {
  pa <- res[feature == "affinity"]
  pa[, lab := ifelse(tested & q_bh < fdr, "*", ifelse(!tested, "n.t.", ""))]
  pa[, family := factor(paste(family_id, pwm_consensus), levels = rev(unique(paste(feat$family_id, feat$pwm_consensus))))]
  g3 <- ggplot(pa, aes(readout, family, fill = spearman_rho)) + geom_tile(colour = "white") +
    geom_text(aes(label = lab), size = 2.8) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-1, 1),
                         na.value = "grey90", name = "Spearman rho") +
    labs(x = NULL, y = NULL, title = "Motif affinity of transfected oligos vs activation",
         subtitle = sprintf(paste0("Affinity: log10 summed PWM likelihood ratio over all positions, both strands.\n",
                                   "Never zero, but largely tracks base composition. %d oligos, one transfection each.\n* q < %g ",
                                   "(permutation p, BH per readout); n.t. = not tested"), uniqueN(qo$oligo_id), fdr)) +
    theme_minimal(base_size = 9) + theme(axis.text.x = element_text(angle = 30, hjust = 1), panel.grid = element_blank(),
                                         plot.title.position = "plot")
  w3 <- max(6.5, 3 + 0.9 * length(readouts))
  ggsave(file.path(out, "oligo_motif_affinity.png.tmp"), g3, width = w3, height = h, dpi = 200, device = "png")
  ggsave(file.path(out, "oligo_motif_affinity.pdf.tmp"), g3, width = w3, height = h, device = "pdf")
  files <- c(files, "oligo_motif_affinity.png", "oligo_motif_affinity.pdf")
}

info <- data.table(setting = c("fimo", "fimo_thresh", "features", "qpcr", "oligos", "min_group", "permutations",
                               "seed", "fdr", "dup_jaccard", "dup_k", "reps", "min_carriers", "exact_max", "pseudo",
                               "n_patterns", "n_oligos", "readouts", "R", "data.table", "ggplot2", "ashr"),
                   value = c(normalizePath(fimo_f), thr, normalizePath(feat_f), normalizePath(qpcr_f), normalizePath(fa_f),
                             min_group, B, seed, fdr, dup_j, dup_k, if (is.null(reps_f)) "" else normalizePath(reps_f),
                             min_carr, exact_max, pseudo, nrow(pat), uniqueN(qo$oligo_id), paste(readouts, collapse = "; "),
                             R.version.string, as.character(packageVersion("data.table")),
                             as.character(packageVersion("ggplot2")), as.character(packageVersion("ashr"))))
files <- c(files, wt(info, "run_info.tsv"))
for (f in files) file.rename(file.path(out, paste0(f, ".tmp")), file.path(out, f))
say("wrote ", paste(files, collapse = ", "), " to ", out)
