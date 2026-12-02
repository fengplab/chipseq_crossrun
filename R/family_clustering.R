## Motif-family clustering shared by step 04 (R/04_cluster_families.R) and the family tuning step
## (tune/tune_families.R), so the tuning scores exactly what the pipeline will do.
##
## A family is meant to hold motifs that are the same motif up to a shift (frame) or reverse complement:
##   1. information gate: a motif with fewer than min_informative_cols informative columns (most likely base has
##      probability >= informative_col_prob) is dropped before clustering. Such degenerate motifs (mostly N/S/W)
##      resemble almost everything and would otherwise bridge unrelated motifs. Mean information per column is
##      NOT used: it would drop gapped motifs (e.g. CTCF with its upstream module) and GC-rich motifs whose
##      informative columns are strong.
##   2. pair similarity from Tomtom: d = min(1, E / evalue) using the better of the two directions, counted only
##      when the aligned overlap covers >= min_overlap_frac of the SHORTER motif (a frame-shifted copy overlaps
##      most of the other motif; a corner of 5 positions does not). Other pairs: d = 1.
##   3. hclust with `linkage` (complete by default), cut at cut_height. With complete linkage EVERY pair in a
##      family has d <= cut_height, i.e. Tomtom E <= cut_height x evalue and enough overlap: no member joins only
##      through a third motif.
suppressPackageStartupMessages(library(data.table))

## PWMs from a MEME-format file: list(bg = named A/C/G/T, pwm = named list of w x 4 matrices)
read_meme_pwms <- function(path) {
  L <- readLines(path)
  bg <- c(A = 0.25, C = 0.25, G = 0.25, T = 0.25)
  bi <- grep("^Background letter frequencies", L)
  if (length(bi)) {
    v <- strsplit(trimws(L[bi[1] + 1]), "\\s+")[[1]]
    if (length(v) >= 8) bg <- setNames(as.numeric(v[c(2, 4, 6, 8)]), v[c(1, 3, 5, 7)])[c("A", "C", "G", "T")]
  }
  mi <- grep("^MOTIF ", L)
  pw <- lapply(mi, function(i) {
    h <- grep("^letter-probability matrix", L[i:length(L)])[1] + i - 1
    if (is.na(h)) stop(path, ": no letter-probability matrix after ", L[i])
    w <- as.integer(sub(".*w= *([0-9]+).*", "\\1", L[h]))
    m <- do.call(rbind, lapply(strsplit(trimws(L[(h + 1):(h + w)]), "\\s+"), as.numeric))
    if (!is.matrix(m) || ncol(m) != 4 || nrow(m) != w) stop(path, ": cannot read the matrix of ", L[i])
    colnames(m) <- c("A", "C", "G", "T"); m
  })
  list(bg = bg / sum(bg), pwm = setNames(pw, sub("^MOTIF +(\\S+).*", "\\1", L[mi])))
}

## Per motif: width, informative columns, information content (bits, vs the file's background)
motif_info <- function(pwms, informative_col_prob = 0.6) {
  bg <- pwms$bg
  rbindlist(lapply(names(pwms$pwm), function(id) {
    m <- pwms$pwm[[id]]
    p <- pmax(m, 1e-9)
    ic <- rowSums(m * log2(sweep(p, 2, bg, "/")))
    data.table(motif_uid = id, width = nrow(m), informative_cols = sum(apply(m, 1, max) >= informative_col_prob),
               total_ic = sum(ic), mean_ic = mean(ic))
  }))
}

## Cluster motifs into families.
## ids: motif ids; tt: Tomtom table from read_tomtom() (query, target, e_value, overlap); info: motif_info().
## Returns list(cluster = named integer vector over the kept ids, dropped = data.table of dropped motifs,
##              pairs = data.table a, b, e_value, overlap_frac, d of the pairs that count as similar)
cluster_motifs <- function(ids, tt, info, evalue, cut_height, linkage = "complete", min_overlap_frac = 0.5,
                           min_informative_cols = 0) {
  if (!linkage %in% c("complete", "average", "single")) stop("linkage must be complete, average or single")
  info <- info[motif_uid %in% ids]
  miss <- setdiff(ids, info$motif_uid)
  if (length(miss)) stop("no matrix for motif(s): ", paste(head(miss), collapse = ", "))
  dropped <- info[informative_cols < min_informative_cols]
  keep <- setdiff(ids, dropped$motif_uid)
  n <- length(keep)
  pairs <- data.table(a = character(), b = character(), e_value = numeric(), overlap_frac = numeric(), d = numeric())
  if (n == 0) return(list(cluster = integer(), dropped = dropped, pairs = pairs))
  D <- matrix(1, n, n, dimnames = list(keep, keep)); diag(D) <- 0
  if (!is.null(tt) && nrow(tt) && n > 1) {
    if (!"overlap" %in% names(tt)) stop("Tomtom output has no Overlap column")
    t2 <- tt[query %in% keep & target %in% keep & query != target, .(query, target, e_value, overlap = as.numeric(overlap))]
    w <- setNames(info$width, info$motif_uid)
    t2[, overlap_frac := overlap / pmin(w[query], w[target])]
    t2 <- t2[overlap_frac >= min_overlap_frac]
    if (nrow(t2)) {
      t2[, d := pmin(1, e_value / evalue)]
      t2 <- t2[order(d, -overlap_frac)][, .SD[1], by = .(a = pmin(query, target), b = pmax(query, target))]
      D[cbind(t2$a, t2$b)] <- t2$d
      D[cbind(t2$b, t2$a)] <- t2$d
      pairs <- t2[d < 1, .(a, b, e_value, overlap_frac, d)]
    }
  }
  cl <- if (n > 1) {
    hc <- hclust(as.dist(D), method = linkage)
    hc$height <- cummax(round(hc$height, 12))  # guard against floating-point non-monotonicity with tied distances
    cutree(hc, h = cut_height)
  } else setNames(1L, keep)
  list(cluster = cl[keep], dropped = dropped, pairs = pairs)
}

## Family table in the pipeline's layout: representative = best SEA p-value (then E-value, then width);
## families ordered by samples covered, then best p. xm: tables/xstreme_motifs.tsv (or NULL).
name_families <- function(cl, xm = NULL) {
  fam <- data.table(motif_uid = names(cl), cluster = unname(cl))
  fam[, sample_id := sub("__.*$", "", motif_uid)]
  fam[, motif_id := sub("^.*?__", "", motif_uid)]
  if (!is.null(xm)) {
    xm <- unique(xm[, .(motif_uid, consensus, width, source, sea_pvalue = suppressWarnings(as.numeric(sea_pvalue)),
                        evalue = suppressWarnings(as.numeric(evalue)))], by = "motif_uid")
    fam <- merge(fam, xm, by = "motif_uid", all.x = TRUE)
  } else {
    fam[, `:=`(consensus = NA_character_, width = NA_integer_, source = NA_character_, sea_pvalue = NA_real_,
               evalue = NA_real_)]
  }
  fam[, rank_p := fifelse(is.na(sea_pvalue), fifelse(is.na(evalue), 1, evalue), sea_pvalue)]
  setorder(fam, cluster, rank_p, -width)
  fam[, is_representative := seq_len(.N) == 1L, by = cluster]
  ord <- fam[, .(n_samples = uniqueN(sample_id), best = min(rank_p)), by = cluster][order(-n_samples, best)]
  ord[, family_id := sprintf("F%03d", seq_len(.N))]
  fam <- merge(fam, ord[, .(cluster, family_id, family_n_samples = n_samples)], by = "cluster")
  fam[, family_size := .N, by = family_id]
  setorder(fam, family_id, -is_representative, rank_p)
  fam[, c("cluster", "rank_p") := NULL]
  fam[]
}
