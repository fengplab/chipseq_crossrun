## Shared helpers for the R analysis scripts.
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(yaml)
})

## Counts above 2^31 (e.g. genome-wide base counts) would otherwise be read as integer64, which needs the
## bit64 package; without it the values are silently garbled in arithmetic. Doubles are exact up to 2^53.
options(datatable.integer64 = "double")

args_config <- function() {
  a <- commandArgs(trailingOnly = TRUE)
  if (length(a) < 1) stop("usage: Rscript <script>.R config.yaml")
  cfg <- yaml::read_yaml(a[1])
  cfg$outdir <- normalizePath(cfg$outdir %||% "crossrun_out", mustWork = FALSE)
  cfg$work <- file.path(cfg$outdir, "work")
  cfg$tables <- file.path(cfg$outdir, "tables")
  cfg$figures <- file.path(cfg$outdir, "figures")
  dir.create(cfg$tables, showWarnings = FALSE, recursive = TRUE)
  dir.create(cfg$figures, showWarnings = FALSE, recursive = TRUE)
  cfg
}

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a

msg <- function(...) message(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ...)

rd <- function(path, ...) {
  if (!file.exists(path) || file.info(path)$size == 0) return(NULL)
  fread(path, sep = "\t", quote = "", na.strings = c("", "NA"), ...)
}

wt <- function(dt, cfg, name) {
  f <- file.path(cfg$tables, paste0(name, ".tsv"))
  fwrite(dt, f, sep = "\t", na = "NA", quote = FALSE)
  msg("wrote ", f)
  invisible(f)
}

save_plot <- function(p, cfg, name, width = 7, height = 5) {
  for (ext in c("pdf", "png")) {
    f <- file.path(cfg$figures, paste0(name, ".", ext))
    if (ext == "png") ggsave(f, p, width = width, height = height, dpi = 150, bg = "white")
    else ggsave(f, p, width = width, height = height, device = cairo_pdf_or_pdf())
  }
  msg("figure ", name)
}

cairo_pdf_or_pdf <- function() if (capabilities("cairo")) cairo_pdf else "pdf"

## pheatmap to pdf + png
save_pheatmap <- function(fun, cfg, name, width = 8, height = 6) {
  grDevices::pdf(file.path(cfg$figures, paste0(name, ".pdf")), width = width, height = height)
  fun(); grDevices::dev.off()
  grDevices::png(file.path(cfg$figures, paste0(name, ".png")), width = width, height = height,
                 units = "in", res = 150)
  fun(); grDevices::dev.off()
  msg("figure ", name)
}

theme_x <- function(base = 10) {
  theme_minimal(base_size = base) +
    theme(panel.grid.minor = element_blank(), strip.text = element_text(face = "bold"),
          legend.position = "bottom")
}

samples_dt <- function(cfg) {
  s <- rd(file.path(cfg$work, "samples.tsv"), colClasses = "character")
  if (is.null(s)) stop("run 00_setup.py first")
  for (v in unlist(cfg$numeric_covariates)) if (v %in% names(s)) s[[v]] <- suppressWarnings(as.numeric(s[[v]]))
  if (!is.null(cfg$time_var) && cfg$time_var %in% names(s)) s[[cfg$time_var]] <- suppressWarnings(as.numeric(s[[cfg$time_var]]))
  s
}

## annotation data.frame for pheatmap (rows = sample ids)
sample_annotation <- function(cfg, s, ids) {
  vars <- unique(c(unlist(cfg$categorical_covariates), unlist(cfg$numeric_covariates)))  # run/batch ID deliberately excluded
  vars <- vars[vars %in% names(s)]
  a <- as.data.frame(s[match(ids, s$sample_id), ..vars])
  rownames(a) <- ids
  for (v in vars) if (!is.numeric(a[[v]])) a[[v]] <- factor(ifelse(is.na(a[[v]]) | a[[v]] == "", "NA", a[[v]]))
  a
}

bh <- function(p) p.adjust(p, method = "BH")

## short sample label for plots
short_id <- function(x) sub("_REP[0-9]+$", "", x)

## Mean of a per-sample value over the replicates of each condition, where a condition is sample_id without its
## _REP<n> suffix (short_id). For a figure with one mark per condition this is what the mark must show: plotting
## per-sample rows against short_id() instead makes ggplot stack or overplot the replicates silently.
##   x        one row per sample_id and group, the value in column `value`
##   samples  every sample_id belonging in the denominator, including any with no row in x (a sample whose value
##            is zero everywhere contributes zeros, and dropping it would overstate its condition)
## A (sample, group) pair with no row counts as zero: the denominator is the condition's replicate count, not the
## number of rows present. Summing would weight a condition by how many replicates it has; mean() over the rows
## present would divide by too few.
## Returns condition, the group column, the averaged value, and n = replicates averaged.
replicate_mean <- function(x, samples, value = "pct", group = "lab") {
  stopifnot(is.data.table(x), all(c("sample_id", value, group) %in% names(x)))
  nrep <- data.table(sample_id = unique(samples))[, .(n = .N), by = .(condition = short_id(sample_id))]
  tot <- copy(x)[, condition := short_id(sample_id)][, .(v = sum(get(value))), by = c("condition", group)]
  out <- merge(tot, nrep, by = "condition", all.x = TRUE)
  if (anyNA(out$n)) stop("replicate_mean: samples is missing ", paste(unique(out[is.na(n), condition]), collapse = ", "))
  out[, (value) := v / n][, v := NULL]
  setcolorder(out, c("condition", group, value, "n"))[]
}

## QC-fail samples (manifest qc_pass) are left out of the analyses named in config qc_exclude; see the README.
## An analysis absent from the config excludes them (the default for every analysis listed there).
qc_excluded <- function(cfg, analysis) isTRUE((cfg$qc_exclude %||% list())[[analysis]] %||% TRUE)

## The rows of `s` this analysis should use, with one line saying how many went in and which were left out.
## A samples table without a qc_pass column (an older run) is returned unchanged.
qc_samples <- function(cfg, s, analysis) {
  if (!"qc_pass" %in% names(s)) return(s)
  if (!qc_excluded(cfg, analysis)) {
    msg(sprintf("%s: all %d samples (config qc_exclude.%s is false, so QC-fail samples are included)",
                analysis, nrow(s), analysis))
    return(s)
  }
  bad <- s$sample_id[s$qc_pass == "fail"]
  out <- s[s$qc_pass != "fail"]
  msg(sprintf("%s: %d of %d samples; %d QC-fail left out%s", analysis, nrow(out), nrow(s), length(bad),
              if (length(bad)) paste0(" (", paste(bad, collapse = ", "), ")") else ""))
  out
}
## rough printed width of text, inches (Helvetica/Arial: about 0.55 em per character)
text_in <- function(x, pt) {
  x <- as.character(x); x[is.na(x)] <- "NA"                # missing values print as "NA"; nchar(NA) would be NA
  if (length(x)) max(nchar(x), 0) * pt * 0.55 / 72 else 0
}
## wrap a title to a width in inches at a font size in points
wrap_title <- function(x, width_in, pt) paste(strwrap(x, width = max(20, floor(width_in * 72 / (pt * 0.55)))), collapse = "\n")

## read a pooled tomtom text output
read_tomtom <- function(path) {
  if (!file.exists(path)) return(NULL)
  l <- readLines(path)
  l <- l[!grepl("^#", l) & nzchar(l)]
  if (length(l) < 2) return(NULL)
  d <- fread(text = paste(l, collapse = "\n"), sep = "\t")
  setnames(d, tolower(gsub("[^A-Za-z0-9]+", "_", names(d))))
  setnames(d, c("query_id", "target_id"), c("query", "target"), skip_absent = TRUE)
  d[, e_value := as.numeric(e_value)][]
}

## ---------------------------------------------------------------------------------------------
## Human-readable labels
## ---------------------------------------------------------------------------------------------
## CenSat v2.0 had a primary class 'active_hor'; v2.1 dropped it and marks the live (active) array with a
## trailing 'L' on the array name in the parentheses, which is a secondary class here. So under v2.1 every HOR
## array, live or not, has primary class hor / hor_X / hor_Y, and this lookup must not call any of them inactive:
## the activity split is reported through the censat_secondary labels hor_active / hor_not_active instead.
## 'active_hor' is kept for runs against a v2.0 annotation, where it is a class of its own.
CENSAT_NAMES <- c(
  active_hor = "Alpha-satellite HOR, active (kinetochore site)",
  hor        = "Alpha-satellite HOR",
  hor_X      = "Alpha-satellite HOR, chrX",
  hor_Y      = "Alpha-satellite HOR, chrY",
  dhor       = "Alpha-satellite HOR, divergent",
  mon        = "Alpha-satellite, monomeric",
  hsat1A     = "Human satellite 1A (HSat1A)",
  hsat1B     = "Human satellite 1B (HSat1B)",
  hsat1B_Y   = "Human satellite 1B (HSat1B), chrY",
  hsat1      = "Human satellite 1 (HSat1)",
  hsat2      = "Human satellite 2 (HSat2)",
  hsat3      = "Human satellite 3 (HSat3)",
  hsat3_Y    = "Human satellite 3 (HSat3), chrY",
  bsat       = "Beta-satellite (BSat)",
  bsat_Y     = "Beta-satellite (BSat), chrY",
  gsat       = "Gamma-satellite (GSat)",
  censat     = "Other centromeric satellite",
  censat_Y   = "Other centromeric satellite, chrY",
  ct         = "Centromeric transition region",
  ct_Y       = "Centromeric transition region, chrY",
  rDNA       = "rDNA array",
  ANY        = "Any centromeric/satellite region")

## CenSat class code -> readable name (unknown codes are returned unchanged)
pretty_censat <- function(x) {
  out <- unname(CENSAT_NAMES[x])
  miss <- is.na(out)
  ci <- match(tolower(x[miss]), tolower(names(CENSAT_NAMES)))
  out[miss] <- ifelse(is.na(ci), x[miss], unname(CENSAT_NAMES[ci]))
  out
}

pretty_repeat <- function(x) ifelse(x == "ANY", "Any RepeatMasker repeat", x)

## CenSat secondary classes are the labels inside a feature name (HSat2A1, S3C1H1L, GSATII, ...): they have no
## fixed vocabulary to pretty-print, so they are shown as written, with ANY and no_secondary spelled out.
## hor_active / hor_not_active are the two aggregate labels step 01 derives from the trailing 'L' of the array
## name (bin/censat_classes.py, hor_activity). They sit beside the individual arrays in this feature set, so a
## HOR peak is counted under both its array and its activity: see the note on the censat_secondary tables.
CENSAT_SECONDARY_NAMES <- c(
  ANY            = "Any CenSat record with a secondary class",
  no_secondary   = "CenSat record without a secondary class",
  hor_active     = "Alpha-satellite HOR, active (array name ends in L; kinetochore site)",
  hor_not_active = "Alpha-satellite HOR, not active (array named, name does not end in L)")
pretty_secondary <- function(x) { y <- unname(CENSAT_SECONDARY_NAMES[x]); ifelse(is.na(y), x, y) }

pretty_label <- function(feature_set, label) {
  feature_set <- rep_len(feature_set, length(label))
  ifelse(feature_set == "censat", pretty_censat(label),
         ifelse(feature_set == "censat_secondary", pretty_secondary(label), pretty_repeat(label)))
}

HOMER_NAMES <- c(`promoter-TSS` = "promoter/TSS", TTS = "transcription termination site (TTS)",
                 exon = "exon", intron = "intron", Intergenic = "intergenic", `non-coding` = "non-coding RNA",
                 `3' UTR` = "3' UTR", `5' UTR` = "5' UTR")
pretty_homer <- function(x) { y <- unname(HOMER_NAMES[x]); ifelse(is.na(y), x, y) }

## ---------------------------------------------------------------------------------------------
## Figure notes: one line per figure explaining what subset is shown (read by the report builder)
## ---------------------------------------------------------------------------------------------
fig_note <- function(cfg, name, text) {
  f <- file.path(cfg$figures, "figure_notes.tsv")
  old <- if (file.exists(f)) fread(f, sep = "\t", quote = "") else data.table(figure = character(), note = character())
  old <- old[figure != name]
  fwrite(rbind(old, data.table(figure = name, note = gsub("[\t\n]", " ", text))), f, sep = "\t", quote = FALSE)
}

## remove figures a script produced on a previous run (e.g. per-series files that no longer apply)
clear_figures <- function(cfg, pattern) {
  unlink(list.files(cfg$figures, pattern = pattern, full.names = TRUE))
}

## wrap long axis/facet labels (vectorised, base R)
stringr_wrap <- function(x, width) vapply(x, function(z) paste(strwrap(z, width), collapse = "\n"), "", USE.NAMES = FALSE)

## q/p-values for figure labels: values below double precision print as "< 2.2e-16" rather than 0
fmt_q <- function(q) ifelse(is.na(q), "NA", ifelse(q < 2.2e-16, "< 2.2e-16", formatC(q, digits = 2, format = "g")))

## ---------------------------------------------------------------------------------------------
## Heatmap rows: for every column (effect / covariate level / sample), keep every row that is significant in that
## column, or the column's `min_n` rows with the smallest p-values when fewer are significant; show the union.
## d: long table with one row per cell; row, col, p: column names; sig: name of a logical column.
## Returns the selected row keys ordered by their best p-value.
## ---------------------------------------------------------------------------------------------
select_heatmap_rows <- function(d, row, col, p, sig, min_n = 5) {
  x <- data.frame(r = as.character(d[[row]]), k = as.character(d[[col]]), p = as.numeric(d[[p]]), s = d[[sig]] %in% TRUE,
                  stringsAsFactors = FALSE)
  x <- x[!is.na(x$p), , drop = FALSE]
  if (!nrow(x)) return(character())
  keep <- unique(unlist(lapply(split(x, x$k), function(y) {
    y <- y[order(y$p), , drop = FALSE]
    s <- unique(y$r[y$s])
    if (length(s) >= min_n) s else head(unique(y$r), min_n)
  })))
  best <- tapply(x$p[x$r %in% keep], x$r[x$r %in% keep], min)
  names(sort(best))
}

## split a vector of heatmap rows into pages of at most max_rows (one figure file per page)
paginate <- function(rows, max_rows = 60) {
  if (!length(rows)) return(list())
  unname(split(rows, ceiling(seq_along(rows) / max_rows)))
}

## file name for page i of n (no suffix when there is only one page)
page_name <- function(base, i, n) if (n > 1) sprintf("%s_p%0*d", base, nchar(n), i) else base   # zero-padded so files sort in order
