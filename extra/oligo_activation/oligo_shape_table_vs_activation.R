#!/usr/bin/env Rscript
## Correlate an externally computed DNA-shape table of the transfected oligos against their cGAS activation rank.
## Companion of oligo_dna_physics.R, which computes its own features (DNAshapeR, NuPoP, GC, A/T periodicity) from the
## same activation table; this one takes whatever metrics a shape table already holds and tests them the same way.
## Cluster login node or laptop (no Slurm, no module load); needs only data.table; seconds.
##
## Usage: Rscript extra/oligo_activation/oligo_shape_table_vs_activation.R \
##          --shape dna_shape_summary.tsv --activation <dir>/oligo_activation.tsv [options]
##     --shape        the shape table: sequence_id + one numeric column per metric (+ sequence, used for matching)
##     --activation   oligo_activation.tsv from oligo_motif_activation.R: oligo_id, sequence, median_rank
##                    (median over readouts of each oligo's rank on the replicate-averaged log2 folds; 1 = strongest)
##     --rank-column  column of --activation to correlate against (default median_rank)
##     --match        sequence | id | auto (default auto: by sequence when both tables have one, else by id)
##     --out          output prefix (default: the --shape path without .tsv)
##     --permutations 99999      --seed 7      --min-n 8 (metrics with fewer paired values are not tested)
##
## Method: Spearman rho between each numeric metric and the rank, with a two-sided permutation p (the ranks are
## shuffled; p = (1 + #|rho_perm| >= |rho_obs|) / (1 + permutations)), because n is small and these metrics are not
## normal; BH across the metrics tested. Constant, all-missing or too-sparse metrics are reported, not dropped.
## Reading it: rank 1 = strongest, so rho < 0 means the metric is HIGHER in the oligos that activate more.
## Few oligos: exploratory. GC correlates with several shape metrics, so check composition before reading a shape
## correlation as independent of it.
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
self <- sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))
opt <- list(shape = NULL, activation = NULL, `rank-column` = "median_rank", match = "auto", out = NULL,
            permutations = "99999", seed = "7", `min-n` = "8")
i <- 1
while (i <= length(args)) {
  k <- sub("^--", "", args[i])
  if (k %in% c("h", "help")) { cat(sub("^## ?", "", grep("^##", readLines(self), value = TRUE)), sep = "\n"); quit(save = "no") }
  if (!k %in% names(opt) || i == length(args)) stop("unknown option or missing value: ", args[i])
  opt[[k]] <- args[i + 1]; i <- i + 2
}
die <- function(...) { message("[oligo_shape_vs_rank] ERROR: ", ...); quit(save = "no", status = 1) }
if (is.null(opt$shape) || !file.exists(opt$shape)) die("--shape <dna_shape_summary.tsv> is required")
if (is.null(opt$activation) || !file.exists(opt$activation))
  die("--activation <oligo_activation.tsv> is required (the activation ranks; the number in sequence_id is not one)")
PERMS <- as.integer(opt$permutations); MIN_N <- as.integer(opt$`min-n`)
if (is.na(PERMS) || PERMS < 999) die("--permutations must be at least 999")
set.seed(as.integer(opt$seed))
prefix <- if (is.null(opt$out)) sub("\\.tsv$", "", opt$shape) else opt$out

S <- fread(opt$shape, na.strings = c("", "NA"))
A <- fread(opt$activation, na.strings = c("", "NA"))
if (!"sequence_id" %in% names(S)) die(opt$shape, ": no sequence_id column")
rc <- opt$`rank-column`
if (!rc %in% names(A)) die(opt$activation, ": no ", rc, " column (has: ", paste(names(A), collapse = ", "), ")")
id_col <- if ("oligo_id" %in% names(A)) "oligo_id" else names(A)[1]
A <- A[, c(id_col, intersect("sequence", names(A)), rc), with = FALSE]
setnames(A, c("oligo_id", if ("sequence" %in% names(A)) "act_sequence", "rank_value")[seq_len(ncol(A))])
A[, rank_value := as.numeric(rank_value)]
A <- A[is.finite(rank_value)]                                   # oligos skipped in the activation analysis
if (!nrow(A)) die(opt$activation, ": no oligo has a finite ", rc)

## match the two tables: by sequence when both have one (exact, independent of the ids), else by id
norm <- function(x) toupper(gsub("[^A-Za-z]", "", x))
by_seq <- opt$match == "sequence" || (opt$match == "auto" && "sequence" %in% names(S) && "act_sequence" %in% names(A))
if (!opt$match %in% c("auto", "sequence", "id")) die("--match must be sequence, id or auto")
if (by_seq) {
  if (!"sequence" %in% names(S) || !"act_sequence" %in% names(A)) die("--match sequence: both tables need a sequence column")
  S[, .key := norm(sequence)]; A[, .key := norm(act_sequence)]
  if (anyDuplicated(A$.key)) die(opt$activation, ": the same sequence appears more than once")
  matched_on <- "sequence"
} else {
  S[, .key := as.character(sequence_id)]; A[, .key := as.character(oligo_id)]
  matched_on <- "sequence_id / oligo_id"
}
M <- merge(S, A[, .(.key, oligo_id, rank_value)], by = ".key")
lost_s <- setdiff(S$.key, A$.key); lost_a <- setdiff(A$.key, S$.key)
if (length(lost_s)) message("NOTE: no activation rank for ", length(lost_s), " of ", nrow(S), " oligos in the shape table: ",
                            paste(head(S$sequence_id[match(lost_s, S$.key)], 5), collapse = ", "),
                            if (length(lost_s) > 5) ", ..." else "")
if (length(lost_a)) message("NOTE: ", length(lost_a), " oligo(s) of the activation table are not in the shape table: ",
                            paste(head(A$oligo_id[match(lost_a, A$.key)], 5), collapse = ", "),
                            if (length(lost_a) > 5) ", ..." else "")
if (!nrow(M)) die("no oligo matched between the two tables (matched on ", matched_on, "); try --match id or --match sequence")
if (nrow(M) < MIN_N) die("only ", nrow(M), " oligos matched: too few to correlate")
if (anyDuplicated(M$rank_value)) message("NOTE: tied ranks are kept as they are (Spearman handles ties)")

## ---- metrics: every numeric column of the shape table
mets <- setdiff(names(S)[vapply(S, is.numeric, logical(1))], c("sequence_id", "sequence", "atracts", ".key"))
if (!length(mets)) die("no numeric metric columns in ", opt$shape)

## Permuted rank vectors are reused across metrics with the same set of non-missing oligos (one matrix multiply per
## metric instead of PERMS correlations): Spearman rho is Pearson on the ranks, and permuting y changes only sum(xr*yr).
perm_cache <- new.env(parent = emptyenv())
perm_matrix <- function(yr) {
  key <- paste0("n", length(yr), "_", sum(yr * seq_along(yr)))
  if (is.null(perm_cache[[key]])) {
    P <- matrix(yr[replicate(PERMS, sample.int(length(yr)))], nrow = length(yr))
    assign(key, (P - mean(yr)) / sqrt(sum((yr - mean(yr))^2)), envir = perm_cache)
  }
  perm_cache[[key]]
}
spearman_perm <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  n <- sum(ok)
  out <- data.table(n = n, rho = NA_real_, p_perm = NA_real_, p_asymptotic = NA_real_, note = NA_character_)
  if (n < MIN_N)                 { out$note <- sprintf("not tested: only %d values (--min-n %d)", n, MIN_N); return(out) }
  if (length(unique(x[ok])) < 2) { out$note <- "not tested: metric is constant"; return(out) }
  xr <- rank(x[ok]); yr <- rank(y[ok])
  rho <- suppressWarnings(cor(xr, yr))
  if (!is.finite(rho))           { out$note <- "not tested: correlation undefined"; return(out) }
  xs <- (xr - mean(xr)) / sqrt(sum((xr - mean(xr))^2))
  perm <- as.vector(crossprod(xs, perm_matrix(yr)))
  out$rho <- rho
  out$p_perm <- (1 + sum(abs(perm) >= abs(rho) - 1e-12)) / (1 + PERMS)
  out$p_asymptotic <- suppressWarnings(cor.test(xr, yr, method = "pearson")$p.value)   # on ranks = Spearman's t approximation
  nt <- paste(c(if (n < nrow(M)) sprintf("%d of %d oligos have this metric", n, nrow(M)),
                if (length(unique(x[ok])) < 5) sprintf("only %d distinct values: a grouping, not a trend", length(unique(x[ok])))),
              collapse = "; ")
  out$note <- if (nzchar(nt)) nt else NA_character_          # empty -> blank cell, not ""
  out
}

res <- rbindlist(lapply(mets, function(m) cbind(metric = m, spearman_perm(M[[m]], M$rank_value))))
res[is.finite(p_perm), q_bh := p.adjust(p_perm, "BH")]
setorder(res, p_perm, na.last = TRUE)
res[, `:=`(rho = round(rho, 3), p_perm = signif(p_perm, 3), p_asymptotic = signif(p_asymptotic, 3), q_bh = signif(q_bh, 3))]

out_f <- paste0(prefix, "_vs_activation.tsv")
tmp <- paste0(out_f, ".tmp"); fwrite(res, tmp, sep = "\t", na = ""); invisible(file.rename(tmp, out_f))   # written only on success
cat(sprintf("%d oligos matched on %s; rank = %s of %s (1 = strongest); %d metrics, %d tested; %d permutations (p floor %.2g)\n",
            nrow(M), matched_on, rc, basename(opt$activation), length(mets), res[is.finite(rho), .N], PERMS, 1 / (1 + PERMS)))
print(res[], nrows = 100)
cat("\nwrote ", out_f, "\n", sep = "")
if (!res[is.finite(q_bh) & q_bh < 0.05, .N])
  cat(sprintf("No metric is significant after BH. With n = %d, |rho| of about %.2f is needed for an unadjusted p of 0.05, and more after adjustment.\n",
              nrow(M), qnorm(0.975) / sqrt(nrow(M) - 3)))
