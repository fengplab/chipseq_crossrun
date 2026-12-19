## Shared code for the binding models (steps 19-21): settings, the bin table, the bin filter, binding values,
## motif-count matrices, strata, clusters and the model terms. Source after utils.R and bin_io.R.
suppressPackageStartupMessages(library(data.table))

## ---------------------------------------------------------------- settings (binding_models block, with defaults)
bm_settings <- function(cfg) {
  bm <- cfg$binding_models %||% list()
  s <- list(
    enabled = !isFALSE(bm$enabled),
    terms = bm$terms %||% "auto",                      # auto | list of covariates (e.g. [virus, time_bin, cgas_construct])
    arms = unlist(bm$arms %||% c("all", "uniq")),      # read versions: all reads, uniquely placed reads
    families = bm$families %||% "detected",            # detected | all | list of family ids
    max_families = as.integer(bm$max_families %||% 50),
    count_transform = bm$count_transform %||% "log2p1",  # log2p1 | raw | presence
    model_classes = bm$model_classes %||% "censat",    # censat | censat_repeatmasker: the repeat classes the models use
    gc_bins = as.integer(bm$gc_bins %||% 10),          # GC strata: quantile bins over the filtered bins
    mappability_breaks = as.numeric(unlist(bm$mappability_breaks %||% c(0.25, 0.5, 0.9))),
    min_bins_per_class = as.integer(bm$min_bins_per_class %||% 1000),
    max_n_frac = as.numeric(bm$max_n_frac %||% 0.1),
    input_min_quantile = as.numeric(bm$input_min_quantile %||% 0.01),
    nonarray_block = as.numeric(bm$nonarray_block %||% 1e6),
    min_clusters = as.integer(bm$min_clusters %||% 10),    # fewer clusters in a fit: heteroskedasticity-robust SE instead
    validation_folds = as.integer(bm$validation_folds %||% 5),
    validation_arms = unlist(bm$validation_arms %||% "all"),
    similarity_arm = bm$similarity_arm %||% "all",
    similarity_max_bins = as.numeric(bm$similarity_max_bins %||% 2e6),
    permutations = as.integer(bm$permutations %||% 999),
    level1_mode = bm$level1_mode %||% "slurm",         # slurm (models/level1.sbatch array) | inline (inside step 19)
    threads = as.integer(bm$level1_threads %||% cfg$threads %||% 4),
    seed = as.integer(bm$seed %||% 7),
    exclude_censat_classes = as.character(unlist(bm$exclude_censat_classes %||% character())),  # exact CenSat class names
    modules = !isFALSE((bm$modules %||% list())$enabled),                     # module terms alongside the families
    module_distinct = as.character(unlist((bm$modules %||% list())$distinct_sites %||% character())),
    gate_min_bins = as.integer((bm$site_gate %||% list())$min_bins %||% 50),          # site gate per term x class
    gate_min_clusters = as.integer((bm$site_gate %||% list())$min_clusters %||% 10),
    ## CenSat secondary classes. The primary fits keep every bin and carry the secondary classes as covariates
    ## (secondary_covariate); the secondary analysis is a separate set of fits stratified by secondary class,
    ## over the bins that have one (secondary_strata). Its gates are separate because secondary classes are
    ## fewer and more clustered in space than the primary ones.
    secondary_covariate = isTRUE((bm$secondary %||% list())$covariate %||% TRUE),
    secondary_strata = isTRUE((bm$secondary %||% list())$strata %||% TRUE),
    secondary_multilabel = (bm$secondary %||% list())$multilabel %||% "hold_out",   # hold_out | duplicate | composite
    secondary_min_bins = as.integer((bm$secondary %||% list())$min_bins_per_class %||% 200),
    secondary_min_cov_bins = as.integer(((bm$secondary %||% list())$site_gate %||% list())$min_bins %||% 20),
    secondary_min_cov_clusters = as.integer(((bm$secondary %||% list())$site_gate %||% list())$min_clusters %||% 4),
    secondary_covariate_min_bins = as.integer((bm$secondary %||% list())$covariate_min_bins %||% 200),
    exclude_secondary_classes = as.character(unlist((bm$secondary %||% list())$exclude %||% character())))
  if (!s$secondary_multilabel %in% c("hold_out", "duplicate", "composite"))
    stop("binding_models.secondary.multilabel must be hold_out, duplicate or composite")
  bad <- setdiff(s$arms, c("all", "uniq")); if (length(bad)) stop("binding_models.arms: unknown read version(s) ", paste(bad, collapse = ", "), " (use all, uniq)")
  if (!s$count_transform %in% c("log2p1", "raw", "presence")) stop("binding_models.count_transform must be log2p1, raw or presence")
  if (!s$model_classes %in% c("censat", "censat_repeatmasker"))
    stop("binding_models.model_classes must be censat or censat_repeatmasker")
  if (!s$level1_mode %in% c("slurm", "inline")) stop("binding_models.level1_mode must be slurm or inline")
  if (s$validation_folds < 2) stop("binding_models.validation_folds must be at least 2")
  s
}

## the bin table at the configured size (work/config.env BINS_SIZE, written by step 0)
bin_dir <- function(cfg) {
  env <- readLines(file.path(cfg$work, "config.env"), warn = FALSE)
  w <- sub("^export BINS_SIZE=", "", grep("^export BINS_SIZE=", env, value = TRUE))
  w <- gsub("[\"']", "", w)
  if (!length(w) || !nzchar(w)) stop("no bin size: set bins.size or bins.tuning_record in the config and rerun step 0")
  d <- file.path(cfg$work, "bins", paste0("w", w))
  if (!file.exists(file.path(d, "manifest.tsv"))) stop("bin table ", d, " not found: run step 17 at this bin size first")
  d
}

## ---------------------------------------------------------------- design: samples and model terms
## Terms: 'auto' = every level step 18 marks estimable; a list of covariates = the estimable levels of those covariates.
## A covariate with no estimable level (all aliased or absent) is refused with step 18's reason.
model_terms <- function(cfg, s) {
  MD <- file.path(cfg$work, "models")
  et <- fread(file.path(MD, "estimable_terms.tsv"))
  est <- fread(file.path(cfg$tables, "table09b_design_estimability.tsv"))
  if (identical(s$terms, "auto") || identical(unlist(s$terms), "auto")) return(et)
  want <- unlist(s$terms)
  unknown <- setdiff(want, est$covariate)
  if (length(unknown)) stop("binding_models.terms: not a covariate of the design: ", paste(unknown, collapse = ", "),
                            " (covariates: ", paste(unique(est$covariate), collapse = ", "), ")")
  none <- setdiff(want, et$covariate)
  if (length(none)) {
    why <- est[covariate %in% none & status != "reference level", paste0(covariate, " ", level, ": ", status,
                 ifelse(is.na(aliased_with), "", paste0(" (", aliased_with, ")")))]
    stop("binding_models.terms: no estimable level for ", paste(none, collapse = ", "), ". Step 18 says: ", paste(why, collapse = "; "))
  }
  et[covariate %in% want]
}
design_matrix <- function(cfg) fread(file.path(cfg$work, "models", "design_matrix.tsv"))

## IP/control library directories of each modelled sample
model_libraries <- function(cfg, B) {
  libs <- fread(file.path(B, "libraries.tsv"))
  P <- lib_pairs(libs[, .(sample_id, library, name, dir = file.path(B, name))])
  dm <- design_matrix(cfg)
  P[sample_id %in% dm$sample_id]
}

## ---------------------------------------------------------------- bins, filter, binding
## annotation + filter flags shared by every sample (blacklist / include, N fraction)
load_model_annot <- function(cfg, B, s) {
  A <- load_annot(B, cols = c("class", "array_id", "edge_dist", "mappability", "gc", "n_frac", "secondary_set"))
  m <- bin_manifest(B); bs <- m$bin_size[1]
  A[, `:=`(start = bin * bs, end = pmin(bin * bs + bin_len, bin * bs + bs))]
  A[, keep_seq := !is.na(n_frac) & n_frac <= s$max_n_frac & !is.na(gc) & !is.na(mappability)]
  ## include / exclude regions (BED, 0-based half-open; a bin is in a region when its midpoint is: mid = start + len/2)
  inreg <- function(bed) {
    r <- fread(bed, header = FALSE, select = 1:3, col.names = c("chrom", "s", "e"), colClasses = list(character = 1))
    mid <- A[, .(chrom, x = start + bin_len / 2)][, i := .I]
    setkey(r, chrom, s, e)
    hit <- foverlaps(mid[, .(chrom, s = x, e = x, i)], r, type = "within", nomatch = 0L)
    seq_len(nrow(A)) %in% hit$i
  }
  ann <- file.path(cfg$work, "annot")
  if (file.exists(f <- file.path(ann, "include.bed")) && file.size(f) > 0) A[, keep_seq := keep_seq & inreg(f)]
  if (file.exists(f <- file.path(ann, "exclude.bed")) && file.size(f) > 0) A[, keep_seq := keep_seq & !inreg(f)]
  ## clusters: a satellite array, or a fixed-size block of the chromosome outside arrays
  A[, cluster := fifelse(!is.na(array_id) & array_id >= 0, paste0("a", array_id), paste0(chrom, ":", start %/% s$nonarray_block))]
  A[, is_censat := !is.na(class_source) & class_source == "censat"]
  ## model_classes censat: RepeatMasker classes are not used; every bin outside CenSat is one class, outside_censat.
  ## censat_repeatmasker: bins outside CenSat keep their RepeatMasker class (by bin midpoint), the rest are 'none'.
  if (s$model_classes == "censat") A[, class_name := fifelse(is_censat, class_name, "outside_censat")]
  A[, class_name := fifelse(is.na(class_name), "none", class_name)]
  ## binding_models.exclude_censat_classes: exact CenSat class names (and outside_censat with model_classes censat).
  ## Their bins leave every binding-model fit, like bins in exclude.bed. Counts before the exclusion are kept in
  ## attr(A, "excluded") for the info tables.
  if (length(s$exclude_censat_classes)) {
    valid <- sort(unique(A$class_name[A$is_censat]))
    if (s$model_classes == "censat") valid <- c(valid, "outside_censat")
    bad <- setdiff(s$exclude_censat_classes, valid)
    if (length(bad)) stop("binding_models.exclude_censat_classes: not a CenSat class of the bin table: ", paste(bad, collapse = ", "),
                          " (classes: ", paste(valid, collapse = ", "), ")")
    A[, excluded_class := class_name %in% s$exclude_censat_classes]
    attr(A, "excluded") <- A[excluded_class == TRUE, .(bins = .N, bins_seq_ok = sum(keep_seq)), by = .(class = class_name)]
    A[, keep_seq := keep_seq & !excluded_class]
  } else {
    A[, excluded_class := FALSE]
    attr(A, "excluded") <- data.table(class = character(), bins = integer(), bins_seq_ok = integer())
  }
  ## CenSat secondary classes: secondary_set is the set of the record holding the bin midpoint (0 = none),
  ## resolved through <bins>/w<size>/secondary_sets.tsv. Only the set id and the number of members are kept on A
  ## (one row per bin, genome-wide); the labels are expanded on the model subset by secondary_long().
  SS <- file.path(B, "secondary_sets.tsv")
  setalloccol(A)                      # A comes from a chain of [ ] calls: make room for the new columns
  if ("secondary_set" %in% names(A) && file.exists(SS)) {
    ss <- fread(SS, colClasses = list(character = "members"))
    if (length(s$exclude_secondary_classes)) {
      valid <- unique(unlist(strsplit(ss$members[ss$members != "NA"], ",", fixed = TRUE)))
      bad <- setdiff(s$exclude_secondary_classes, valid)
      if (length(bad)) stop("binding_models.secondary.exclude: not a CenSat secondary class of the bin table: ",
                            paste(bad, collapse = ", "), " (", length(valid), " classes; see tables/table03h)")
      ss[, members := vapply(strsplit(members, ",", fixed = TRUE), function(v) {
        v <- setdiff(v[v != "NA"], s$exclude_secondary_classes); if (!length(v)) "NA" else paste(v, collapse = ",") },
        character(1))]
      ss[, n_secondary := fifelse(members == "NA", 0L, lengths(strsplit(members, ",", fixed = TRUE)))]
    }
    bad <- setdiff(unique(A$secondary_set), ss$set_id)
    if (length(bad)) stop(SS, ": the bin table uses set id(s) ", paste(head(bad, 5), collapse = ", "),
                          " that it does not define; rerun step 17 after step 01")
    set(A, j = "n_secondary", value = ss$n_secondary[match(A$secondary_set, ss$set_id)])
    setattr(A, "secondary_sets", ss)
  } else {
    set(A, j = "secondary_set", value = 0L); set(A, j = "n_secondary", value = 0L)
    setattr(A, "secondary_sets", data.table(set_id = 0L, members = "NA", n_secondary = 0L))
  }
  A
}

## Secondary-class labels of a set of bins: one row per bin index and secondary class.
##   hold_out  (default) bins whose record lists several secondary classes are left out of the secondary fits:
##             they would otherwise enter more than one stratum and make the strata non-independent
##   duplicate every bin enters the stratum of each of its secondary classes (strata share bins)
##   composite the whole member list is one stratum ('A,B' is its own class, independent of 'A' and 'B')
secondary_long <- function(A, idx, s) {
  ss <- attr(A, "secondary_sets")
  d <- data.table(i = idx, set_id = A$secondary_set[idx], n = A$n_secondary[idx])[n > 0]
  if (!nrow(d)) return(data.table(i = integer(), secondary_class = character()))
  if (s$secondary_multilabel == "hold_out") d <- d[n == 1L]
  if (s$secondary_multilabel == "composite")
    return(merge(d[, .(i, set_id)], ss[, .(set_id, secondary_class = members)], by = "set_id")[, .(i, secondary_class)])
  ## expand once per set, not once per bin
  ex <- ss[n_secondary > 0, .(secondary_class = strsplit(members, ",", fixed = TRUE)[[1]]), by = set_id]
  merge(d[, .(i, set_id)], ex, by = "set_id", allow.cartesian = TRUE)[, .(i, secondary_class)]
}

## binding of one sample in one read version, with the input filter; NULL when the version has no reads
sample_binding <- function(P_i, arm, s) {
  ip <- load_signal(P_i$ip_dir, cols = arm); ct <- load_signal(P_i$ctl_dir, cols = arm)
  Li <- attr(ip, "library"); Lc <- attr(ct, "library")
  key <- if (arm == "all") "fragments" else "unique"
  n_ip <- as.numeric(Li[[key]]); n_ct <- as.numeric(Lc[[key]])
  if (!length(n_ip) || !length(n_ct) || !is.finite(n_ip) || !is.finite(n_ct) || n_ip <= 0 || n_ct <= 0) return(NULL)
  a <- ip[[arm]]; b <- ct[[arm]]
  y <- binding(a, b, n_ip, n_ct)
  bn <- b / (n_ct / 1e6)                                 # input per million fragments
  thr <- as.numeric(quantile(bn[bn > 0], s$input_min_quantile, na.rm = TRUE))
  list(y = y, input_ok = !is.na(bn) & bn > 0 & bn >= thr, n_ip = n_ip, n_input = n_ct, input_threshold = thr)
}

## ---------------------------------------------------------------- motif counts
## families entering the models: detected in >= 1 sample (crossrun table02c), capped at max_families by samples detected,
## then median % of peaks with a site
model_families <- function(cfg, s, B) {
  sites_fam <- unique(fread(cmd = sprintf("gzip -dc '%s'", file.path(B, "sites.tsv.gz")), select = "family")$family)
  if (is.character(s$families) && length(s$families) > 1 || !s$families %in% c("detected", "all")) {
    fam <- unlist(s$families); miss <- setdiff(fam, sites_fam)
    if (length(miss)) stop("binding_models.families: no genome-wide sites in the bin table for ", paste(miss, collapse = ", "))
    return(fam)
  }
  if (s$families == "all") return(sort(sites_fam))
  pv <- fread(file.path(cfg$tables, "table02c_motif_prevalence.tsv"))
  pv[, det := toupper(as.character(detected)) == "TRUE"]
  st <- pv[, .(n_det = sum(det), med = median(pct_peaks, na.rm = TRUE)), by = family_id][n_det > 0 & family_id %in% sites_fam]
  setorder(st, -n_det, -med, family_id)
  if (!nrow(st)) stop("no motif family is detected in any sample (table02c_motif_prevalence) and has genome-wide sites")
  head(st$family_id, s$max_families)
}

## bins x families matrix of transformed site counts, rows in annotation order
motif_matrix <- function(B, A, fam, s) {
  st <- fread(cmd = sprintf("gzip -dc '%s'", file.path(B, "sites.tsv.gz")), colClasses = list(character = c("family", "chrom")))
  st <- st[family %in% fam]
  idx <- A[, .(chrom, bin, row = .I)]
  st <- merge(st, idx, by = c("chrom", "bin"))
  X <- matrix(0, nrow(A), length(fam), dimnames = list(NULL, fam))
  X[cbind(st$row, match(st$family, fam))] <- switch(s$count_transform, log2p1 = log2(1 + st$n), raw = st$n, presence = 1)
  X
}

## ---------------------------------------------------------------- module terms
## The module term of a bin: the sum of its member families' motif terms (binding_models.count_transform), i.e. the
## family model with one shared coefficient per module: the estimate is the average per-family effect of the module.
## Modules in binding_models.modules.distinct_sites instead count distinct sites (step 17, module_sites.tsv.gz;
## overlapping sites of different member families once), transformed like the family counts.
## Members: primary memberships (work/motifs/family_modules.tsv) among the model families; a model family without a
## module enters as its own term. Returns term_id, kind (sum | distinct | family), members (";"-joined).
module_terms <- function(cfg, fam, s) {
  f <- file.path(cfg$work, "motifs", "family_modules.tsv")
  if (!file.exists(f)) stop("module terms: ", f, " missing (step 05); or set binding_models.modules.enabled: false")
  FM <- fread(f)[membership == "primary" & family_id %in% fam]
  miss <- setdiff(s$module_distinct, FM$module_id)
  if (length(miss)) stop("binding_models.modules.distinct_sites: no module ", paste(miss, collapse = ", "),
                         " among the model families' primary modules (", paste(sort(unique(FM$module_id)), collapse = ", "), ")")
  mt <- FM[!is.na(module_id), .(members = paste(sort(family_id), collapse = ";")), by = module_id][order(module_id)]
  mt[, kind := fifelse(module_id %in% s$module_distinct, "distinct", "sum")]
  lone <- setdiff(fam, FM[!is.na(module_id), family_id])
  rbind(mt[, .(term_id = module_id, kind, members)], data.table(term_id = lone, kind = rep("family", length(lone)), members = lone))
}

## bins x module terms. Xf: transformed family matrix (columns = family ids) for the rows `rows` of A.
module_matrix <- function(B, A, rows, Xf, mt, s) {
  M <- matrix(0, length(rows), nrow(mt), dimnames = list(NULL, mt$term_id))
  for (i in seq_len(nrow(mt))) if (mt$kind[i] != "distinct") {
    m <- strsplit(mt$members[i], ";", fixed = TRUE)[[1]]
    M[, i] <- rowSums(Xf[, m, drop = FALSE])
  }
  if (any(mt$kind == "distinct")) {
    f <- file.path(B, "module_sites.tsv.gz")
    if (!file.exists(f)) stop("binding_models.modules.distinct_sites is set but ", f, " is missing: rerun step 17")
    st <- fread(cmd = sprintf("gzip -dc '%s'", f), colClasses = list(character = c("family", "chrom")))
    idx <- A[, .(chrom, bin, row = .I)][, r := match(row, rows)][!is.na(r)]
    for (m in mt$term_id[mt$kind == "distinct"]) {
      x <- merge(st[family == m], idx, by = c("chrom", "bin"))
      M[x$r, m] <- switch(s$count_transform, log2p1 = log2(1 + x$n), raw = x$n, presence = 1)
    }
  }
  M
}

## Site coverage of every term (families, and module terms when enabled) in every model class and over all classes
## (class ALL, the pooled fits), on the bins that pass the sequence filter and the exclusions (keep_seq). Coverage does
## not depend on a sample: the input filter of each sample is not applied, so the gate keeps the same terms everywhere.
##   bins_with_sites, clusters_with_sites (arrays / non-array blocks, the SE clusters), sites (raw counts; distinct for
##   'distinct' modules). site_gate: pass when bins_with_sites >= min_bins and clusters_with_sites >= min_clusters.
term_coverage <- function(cfg, B, A, fam, s, stratum = "primary") {
  st <- fread(cmd = sprintf("gzip -dc '%s'", file.path(B, "sites.tsv.gz")), colClasses = list(character = c("family", "chrom")))
  st <- st[family %in% fam]
  if (stratum == "primary") {
    K <- A[keep_seq == TRUE, .(chrom, bin, class = class_name, cluster)]
    n_all <- nrow(K)
    g_bins <- s$gate_min_bins; g_clusters <- s$gate_min_clusters; g_class <- s$min_bins_per_class
  } else {
    ## one row per bin and secondary class (see secondary_long for multi-label bins)
    sl <- secondary_long(A, which(A$keep_seq), s)
    K <- cbind(A[sl$i, .(chrom, bin, cluster)], class = sl$secondary_class)
    n_all <- uniqueN(sl$i)
    g_bins <- s$secondary_min_cov_bins; g_clusters <- s$secondary_min_cov_clusters; g_class <- s$secondary_min_bins
  }
  st <- merge(st, K, by = c("chrom", "bin"))
  ## x has one row per term and bin (n = sites in the bin)
  cov1 <- function(x, by) {
    a <- x[, .(bins_with_sites = .N, clusters_with_sites = uniqueN(cluster), sites = sum(n)), by = by]
    b <- x[, .(bins_with_sites = .N, clusters_with_sites = uniqueN(cluster), sites = sum(n)), by = setdiff(by, "class")][, class := "ALL"]
    rbind(a, b, use.names = TRUE)
  }
  out <- cov1(st, c("family", "class"))[, `:=`(term_set = "families", term_id = family, kind = "family", members = family)][, family := NULL]
  if (s$modules) {
    mt <- module_terms(cfg, fam, s)
    mm <- mt[kind != "distinct", .(family = strsplit(members, ";", fixed = TRUE)[[1]]), by = .(term_id, kind, members)]
    ms <- merge(st, mm[, .(family, term_id)], by = "family", allow.cartesian = TRUE)[
      , .(n = sum(n)), by = .(term_id, chrom, bin, class, cluster)]                 # one row per module and bin
    m1 <- if (nrow(ms)) cov1(ms, c("term_id", "class")) else data.table()
    if (any(mt$kind == "distinct")) {
      ds <- fread(cmd = sprintf("gzip -dc '%s'", file.path(B, "module_sites.tsv.gz")), colClasses = list(character = c("family", "chrom")))
      ds <- merge(ds[family %in% mt[kind == "distinct", term_id]], K, by = c("chrom", "bin"))
      if (nrow(ds)) m1 <- rbind(m1, cov1(ds[, term_id := family][, family := NULL], c("term_id", "class")), use.names = TRUE)
    }
    if (nrow(m1)) out <- rbind(out, merge(m1, mt, by = "term_id")[, term_set := "modules"], use.names = TRUE)
  }
  ## one row per bin (primary) or per bin and secondary class (secondary): a bin is in each class once
  ncls <- K[, .(class_bins = .N), by = class]
  ncls <- rbind(ncls, data.table(class = "ALL", class_bins = n_all))
  out <- merge(out, ncls, by = "class", all.x = TRUE)
  out[, per_class_fit := class == "ALL" | class_bins >= g_class]
  out[, site_gate := fifelse(bins_with_sites >= g_bins & clusters_with_sites >= g_clusters, "pass", "fail")]
  out[, stratum := stratum]
  setcolorder(out, c("stratum", "term_set", "term_id", "kind", "members", "class", "class_bins", "per_class_fit",
                     "bins_with_sites", "clusters_with_sites", "sites", "site_gate"))
  out[order(term_set, term_id, class)]
}

## strata: GC quantile bin x mappability bin (computed over the bins entering a fit)
strata_cols <- function(gc, mp, s) {
  qb <- unique(quantile(gc, seq(0, 1, length.out = s$gc_bins + 1), na.rm = TRUE))
  gcb <- if (length(qb) > 2) cut(gc, qb, include.lowest = TRUE, labels = FALSE) else rep(1L, length(gc))
  mb <- findInterval(mp, s$mappability_breaks, rightmost.closed = TRUE)
  paste0("g", gcb, "m", mb)
}

need_pkgs <- function(p) {
  miss <- p[!vapply(p, requireNamespace, logical(1), quietly = TRUE)]
  if (length(miss)) stop("R package(s) not installed: ", paste(miss, collapse = ", "), " (see environment.yml)")
}
