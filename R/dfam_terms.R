## Dfam term enrichment per co-occupancy module (step 09, R/10_motifs.R; motifs.dfam_terms).
##
## Question: which Dfam repeat groups does a module's motifs match more than the other families' motifs do?
## Terms come from the Dfam names in repeat_consensus_fasta, "<name>#<class>/<family>":
##   level class_family  Dfam class/family (superfamily), e.g. LINE/L1, LTR/ERV1, DNA/TcMar-Tigger (names with a "/")
##   level class         Dfam class, e.g. LINE, LTR, DNA, Satellite
## Score of family f on consensus c: s = -log10(p_seq), the FIMO best p corrected for the consensus length,
##   p_seq = 1 - (1 - best_p)^n,  n = 2 x max(1, L - w + 1)  (both strands, every position of a consensus of length L
##   for a motif of width w), so a long consensus gets no advantage from its many positions. No FIMO match: s = 0.
## Statistic for module M and term T: mean over the module's families of
##   d_f = mean(s[f, T]) - mean(s[f, every other consensus]).
## p, one-sided (enrichment), BH within each level; two nulls (motifs.dfam_terms.null_model):
##   families   permuting families between modules: the statistic for every set of families of the module's size
##              (exact when there are at most exact_max sets, else B random sets). It keeps each consensus's tendency
##              to be matched by every motif, but p cannot go below 1 / choose(families, module size): with 24
##              families a 2-family module cannot get below 1/276, a 1-family module below 1/24 (min_possible_p).
##   sequences  scores centred per consensus on their median over families (a sequence most motifs match adds ~0), then the
##              module's centred mean on the term against B random sets of as many sequences: p down to 1/(B+1), but
##              related sequences of one term (subfamilies) are not independent, so p is optimistic.
## elim (Alexa et al. 2006), applied from the finest level up: a class/family significant for a module has its
##   sequences removed before that module is tested on the parent class (and from the other sequences it is compared
##   with), so a class is reported only when sequences outside its significant class/families carry it; a class left
##   with fewer than min_term_seqs sequences is "implied by" those children and not tested.
## Universal sequences: matched (p_seq <= universal_p) by at least universal_frac of all families. They are not
##   removed (the permutation already cancels them); they are listed, and each term reports its share of them.
suppressPackageStartupMessages(library(data.table))
if (!exists("%||%")) `%||%` <- function(a, b) if (is.null(a)) b else a

## repeat consensus FASTA -> one row per sequence: name (first header token), length, class, class_family
read_consensus_fasta <- function(f) {
  l <- readLines(f, warn = FALSE)
  h <- grep("^>", l)
  if (!length(h)) stop(f, ": no FASTA headers")
  sl <- nchar(gsub("[^A-Za-z]", "", l)); sl[h] <- 0L
  len <- diff(c(cumsum(sl)[h], sum(sl)))
  nm <- sub("^>(\\S+).*$", "\\1", l[h])
  lab <- ifelse(grepl("#", nm), sub("^[^#]*#", "", nm), "")
  x <- data.table(dfam_sequence = nm, length = as.integer(len),
                  class = ifelse(nzchar(lab), sub("/.*$", "", lab), NA_character_),
                  class_family = ifelse(grepl("/", lab), lab, NA_character_))
  if (anyDuplicated(x$dfam_sequence)) stop(f, ": duplicated sequence names, e.g. ", x$dfam_sequence[anyDuplicated(x$dfam_sequence)])
  if (any(x$length <= 0)) stop(f, ": empty sequences: ", paste(head(x[length <= 0, dfam_sequence]), collapse = ", "))
  x
}

## families x consensus matrix of length-corrected scores (0 = no FIMO match)
dfam_score_matrix <- function(matches, cons, widths) {
  fams <- sort(unique(widths$family_id))
  S <- matrix(0, length(fams), nrow(cons), dimnames = list(fams, cons$dfam_sequence))
  m <- merge(matches[, .(family_id, dfam_sequence, best_p)], cons[, .(dfam_sequence, length)], by = "dfam_sequence")
  miss <- setdiff(unique(matches$dfam_sequence), cons$dfam_sequence)
  if (length(miss)) stop(length(miss), " matched sequences are not in the repeat consensus FASTA, e.g. ", miss[1])
  m <- merge(m, widths[, .(family_id, width)], by = "family_id")
  m <- m[family_id %in% fams]
  n <- 2 * pmax(1, m$length - m$width + 1)
  p_seq <- -expm1(n * log1p(-pmin(m$best_p, 1)))                 # 1 - (1 - p)^n without loss for small p
  S[cbind(match(m$family_id, fams), match(m$dfam_sequence, cons$dfam_sequence))] <- -log10(pmax(p_seq, 1e-300))
  S
}

universal_sequences <- function(S, cons, universal_p, universal_frac) {
  hit <- S >= -log10(universal_p)
  x <- data.table(dfam_sequence = colnames(S), n_families_matched = colSums(hit), n_families = nrow(S))
  x[, frac_families := n_families_matched / n_families]
  x[, universal := frac_families >= universal_frac]
  x[, families_matched := vapply(seq_len(ncol(S)), function(j) paste(rownames(S)[hit[, j]], collapse = ","), "")]
  x <- merge(cons, x, by = "dfam_sequence")
  setorder(x, -frac_families, dfam_sequence)
  x
}

## modules: data.table family_id, module_id (a family may be in several modules); families without a module become
## one-family modules named after the family
module_list <- function(mods, fams) {
  m <- if (is.null(mods)) data.table(family_id = character(), module_id = character()) else
    unique(mods[!is.na(module_id) & family_id %in% fams, .(family_id, module_id = as.character(module_id))])
  lone <- setdiff(fams, m$family_id)
  m <- rbind(m, data.table(family_id = lone, module_id = lone))
  split(m$family_id, m$module_id)
}

## family sets for the "families" null: every set of size k when there are at most exact_max of them (exact p), else
## B random sets; returned as a (sets x families) weight matrix whose rows average a set's rows of D
family_sets <- function(nf, k, B, exact_max) {
  if (choose(nf, k) <= exact_max) {
    idx <- t(utils::combn(nf, k)); exact <- TRUE
  } else {
    idx <- t(replicate(B, sample.int(nf, k))); exact <- FALSE
    if (k == 1) idx <- matrix(idx, ncol = 1)
  }
  M <- matrix(0, nrow(idx), nf); M[cbind(rep(seq_len(nrow(idx)), k), as.vector(idx))] <- 1 / k
  list(M = M, exact = exact)
}

## one level: every module x term; excl = per-module sequences removed by elim (names), or NULL
##   null "families":  the statistic for every (or B random) sets of families of the module's size; p cannot go below
##                     1 / choose(families, module size) (reported as min_possible_p)
##   null "sequences": scores centred per consensus on their median over families (a sequence most motifs match adds ~0),
##                     the module's centred mean on the term vs B random sets of as many sequences from the same pool
test_level <- function(S, cons, terms, modules, excl, B, seed, min_term_seqs, level, uni, null = "families",
                       exact_max = 20000) {
  set.seed(seed)
  nf <- nrow(S); fams <- rownames(S)
  ## centred per consensus on its median over families (null "sequences"): a sequence most motifs match adds ~0, while
  ## a sequence matched by one module stays 0 for every other family (mean centring would make it negative for them
  ## and so make every unrelated term look enriched by comparison)
  Sc <- sweep(S, 2, apply(S, 2, stats::median))
  sets <- if (null == "families") lapply(setNames(sort(unique(lengths(modules))), sort(unique(lengths(modules)))),
                                         function(k) family_sets(nf, k, B, exact_max)) else NULL
  out <- list()
  for (mid in names(modules)) {
    mem <- modules[[mid]]; k <- length(mem)
    ex <- if (is.null(excl)) character() else excl[[mid]] %||% character()
    keep <- !colnames(S) %in% ex
    tl <- lapply(terms, function(tt) setdiff(tt, ex))
    n_tested <- lengths(tl)
    ok <- n_tested >= min_term_seqs & n_tested < sum(keep)
    obs <- nm <- nsd <- p <- rep(NA_real_, length(terms)); minp <- rep(NA_real_, length(terms)); exact <- NA
    if (null == "families") {
      D <- matrix(0, nf, length(terms), dimnames = list(fams, names(terms)))
      for (j in which(ok)) {
        inT <- colnames(S) %in% tl[[j]]
        D[, j] <- rowMeans(S[, inT, drop = FALSE]) - rowMeans(S[, keep & !inT, drop = FALSE])
      }
      obs <- colMeans(D[mem, , drop = FALSE])
      fs <- sets[[as.character(k)]]; nl <- fs$M %*% D; nn <- nrow(nl); exact <- fs$exact
      p <- if (exact) colSums(sweep(nl, 2, obs - 1e-12, ">=")) / nn else (1 + colSums(sweep(nl, 2, obs - 1e-12, ">="))) / (nn + 1)
      nm <- colMeans(nl); nsd <- apply(nl, 2, sd)
      minp <- rep(if (exact) 1 / nn else 1 / (nn + 1), length(terms))
    } else {
      v <- colMeans(Sc[mem, keep, drop = FALSE]); pool <- names(v); N <- length(v); tot <- sum(v)
      for (j in which(ok)) {
        n <- n_tested[j]
        st <- function(sm) sm / n - (tot - sm) / (N - n)
        obs[j] <- st(sum(v[tl[[j]]]))
        nl <- st(vapply(seq_len(B), function(b) sum(v[sample.int(N, n)]), 0))
        p[j] <- (1 + sum(nl >= obs[j] - 1e-12)) / (B + 1); nm[j] <- mean(nl); nsd[j] <- sd(nl)
      }
      minp <- rep(1 / (B + 1), length(terms))
    }
    lead <- vapply(seq_along(terms), function(j) {
      if (!ok[j]) return("")
      sc <- colMeans(S[mem, tl[[j]], drop = FALSE]); sc <- sort(sc[sc > 0], decreasing = TRUE)
      if (!length(sc)) return("")
      paste(sprintf("%s (%.1f)", names(head(sc, 5)), head(sc, 5)), collapse = "; ")
    }, "")
    matched <- vapply(tl, function(tt) sum(colSums(S[mem, tt, drop = FALSE] > 0) > 0), 0)
    out[[mid]] <- data.table(
      module_id = mid, n_families = k, families = paste(sort(mem), collapse = "+"), level = level, term = names(terms),
      n_seqs_term = lengths(terms), n_seqs_tested = n_tested, n_seqs_removed_elim = lengths(terms) - n_tested,
      n_seqs_matched_by_module = matched,
      pct_universal = vapply(tl, function(tt) if (length(tt)) 100 * mean(uni[tt]) else NA_real_, 0),
      null = null, statistic = ifelse(ok, obs, NA_real_), null_mean = ifelse(ok, nm, NA_real_),
      z = ifelse(ok & nsd > 0, (obs - nm) / nsd, ifelse(ok & abs(obs - nm) < 1e-12, 0, NA_real_)),
      p = ifelse(ok, p, NA_real_),
      min_possible_p = ifelse(ok, minp, NA_real_), exact_p = if (null == "families") exact else FALSE,
      leading_sequences = lead,
      status = ifelse(ok, "tested", ifelse(lengths(terms) - n_tested > 0 & n_tested < min_term_seqs,
                                           "implied by significant class/families (elim)",
                                           sprintf("fewer than %d sequences", min_term_seqs))))
  }
  res <- rbindlist(out)
  res[, q := NA_real_][status == "tested", q := p.adjust(p, "BH")]
  res
}

## both levels with elim; returns list(terms = table, universal = table)
dfam_module_terms <- function(matches, cons, widths, mods, B = 10000, seed = 7, fdr = 0.05, min_term_seqs = 3,
                              universal_p = 0.01, universal_frac = 0.75, null = "families", exact_max = 20000) {
  if (!null %in% c("families", "sequences")) stop("dfam_terms null must be families or sequences")
  S <- dfam_score_matrix(matches, cons, widths)
  uni_t <- universal_sequences(S, cons, universal_p, universal_frac)
  uni <- setNames(uni_t$universal, uni_t$dfam_sequence)
  modules <- module_list(mods, rownames(S))
  cf <- cons[!is.na(class_family)]; cl <- cons[!is.na(class)]
  t2 <- split(cf$dfam_sequence, cf$class_family)
  t1 <- split(cl$dfam_sequence, cl$class)
  r2 <- test_level(S, cons, t2, modules, NULL, B, seed, min_term_seqs, "class_family", uni, null, exact_max)
  r2[, significant := !is.na(q) & q < fdr]
  ## elim: per module, the sequences of its significant class/families leave the class tests
  sig2 <- r2[significant == TRUE]
  excl <- lapply(setNames(names(modules), names(modules)), function(mid) unlist(t2[sig2[module_id == mid, term]]))
  r1 <- test_level(S, cons, t1, modules, excl, B, seed + 1L, min_term_seqs, "class", uni, null, exact_max)
  r1[, significant := !is.na(q) & q < fdr]
  r1[, implied_by := vapply(seq_len(.N), function(i) {
    ch <- sig2[module_id == module_id[i] & sub("/.*$", "", term) == term[i], term]
    paste(ch, collapse = ",") }, "")]
  r2[, implied_by := ""]
  res <- rbind(r2, r1)
  res[, level := factor(level, levels = c("class_family", "class"))]
  setorder(res, level, module_id, p, na.last = TRUE)
  res[, level := as.character(level)]
  list(terms = res, universal = uni_t, scores = S, modules = modules)
}

