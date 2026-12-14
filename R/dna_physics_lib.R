## DNA physical-property features of sequences. Shared by R/dna_physics_features.R (pipeline, step 12) and
## extra/oligo_activation/oligo_dna_physics.R. Functions only.
##
## Features (all strand-symmetric, so the + strand is used):
##   <scale>_MGW, _ProT, _Roll, _HelT, _EP  DNAshapeR (getShape) predictions averaged over the positions DNAshapeR
##                                          predicts (it uses pentamers: the 2 positions at each end are NA)
##   nuc_occ_centre, nuc_occ_mean147        NuPoP (predNuPoP, human model, 4th-order Markov chain) nucleosome
##                                          occupancy at the centre base and averaged over the central 147 bp
##   aww_period                             10-bp A/T periodicity (custom, not an established tool): normalised
##                                          periodogram of the AA/TT/TA dinucleotide indicator at period 10.4 bp,
##                                          |sum (x_i - mean) exp(-2 pi i k / 10.4)|^2 / (n var(x)); about 1 for a
##                                          sequence without that periodicity, larger with phased A-tracts
##   gc, cpg_oe                             GC fraction and CpG observed / expected (CpG x n / (C x G))

read_fa <- function(path) {
  l <- readLines(path)
  h <- grepl("^>", l)
  if (!any(h)) return(data.table::data.table(id = character(), seq = character()))
  grp <- cumsum(h)
  s <- vapply(split(l[!h], grp[!h]), paste, "", collapse = "")
  ids <- sub("^>(\\S+).*$", "\\1", l[h])
  seqs <- rep("", length(ids)); seqs[as.integer(names(s))] <- toupper(s)
  data.table::data.table(id = ids, seq = seqs)
}

## getShape(filename, shapeType) -> list holding one matrix (rows = FASTA records in order, columns = positions).
## DNAshapeR::readShape (1.38.0) takes the length of the FIRST record as the expected length, silently drops every
## record shorter than that and rbinds the rest (a longer record would be recycled into a wrong row). So sequences of
## different lengths in one file are not safe: background sites (5-bp core) sit beside motif sites (motif width) in
## core.fa. Each sequence length therefore goes to getShape in its own file, and every returned matrix is checked:
## one row per sequence, and L or L - 1 columns (MGW/ProT/EP per position; Roll/HelT per base step).
## Checked against DNAshapeR 1.38.0 (bioconda build, its C routine and readShape run directly): getShape returns a list
## named by shape type; MGW/ProT/EP give L columns, Roll/HelT L - 1, with NA at the ends.
shape_means <- function(fa, shapes = c("MGW", "ProT", "Roll", "HelT", "EP"), prefix, get_shape = NULL) {
  if (is.null(get_shape)) get_shape <- function(f, s) DNAshapeR::getShape(f, shapeType = s)
  rec <- read_fa(fa)
  len <- nchar(rec$seq)
  out <- data.table::data.table(id = rec$id)
  for (s in shapes) data.table::set(out, j = paste0(prefix, "_", s), value = NA_real_)
  lens <- sort(unique(len))
  for (L in lens) {
    idx <- which(len == L)
    f <- if (length(lens) == 1) fa else {
      g <- paste0(fa, ".len", L, ".fa")                              # next to the input: DNAshapeR writes beside it
      writeLines(as.vector(rbind(paste0(">", rec$id[idx]), rec$seq[idx])), g)
      g
    }
    for (s in shapes) {
      r <- get_shape(f, s)
      m <- if (is.list(r)) r[[if (!is.null(names(r)) && s %in% names(r)) s else 1]] else r
      m <- as.matrix(m)
      if (nrow(m) != length(idx))
        stop(sprintf("%s for %s (%d-bp sequences): %d rows for %d sequences", s, fa, L, nrow(m), length(idx)))
      if (!ncol(m) %in% c(L, L - 1))
        stop(sprintf("%s for %s (%d-bp sequences): %d columns, expected %d or %d", s, fa, L, ncol(m), L, L - 1))
      data.table::set(out, i = idx, j = paste0(prefix, "_", s), value = rowMeans(m, na.rm = TRUE))
    }
  }
  out[]
}

## NuPoP: one sequence per input file (its documented requirement); output <file>_Prediction4.txt in the working
## directory, columns Position, P-start, Occup, N/L, Affinity, one row per base (checked with NuPoP 2.18.0, bioconda
## build, run directly). On bad input predNuPoP only prints a message and writes nothing, so reading the output
## file is what fails then.
## species 1 = human, model 4 = fourth-order Markov chain.
nupop_occupancy <- function(seq, workdir, run = NULL) {
  if (is.null(run)) run <- function(f) {
    old <- setwd(workdir); on.exit(setwd(old))
    NuPoP::predNuPoP(f, species = 1, model = 4)
    out <- file.path(workdir, paste0(basename(f), "_Prediction4.txt"))
    d <- utils::read.table(out, header = TRUE, check.names = FALSE)   # header line present (checked: NuPoP 2.18.0)
    unlink(out)
    d[[3]]                                                           # Occup
  }
  f <- file.path(workdir, "s.fa")
  writeLines(c(">s", seq), f)                                         # one line: every line the same length
  occ <- run(f)
  n <- length(occ); c0 <- (n + 1) %/% 2
  w <- max(1, c0 - 73):min(n, c0 + 73)
  c(nuc_occ_centre = occ[c0], nuc_occ_mean147 = mean(occ[w]))
}

aww_period <- function(seq, period = 10.4) {
  n <- nchar(seq)
  if (n < 3 * period) return(NA_real_)
  d <- substring(seq, 1:(n - 1), 2:n)
  x <- as.numeric(d %in% c("AA", "TT", "TA"))
  v <- stats::var(x)
  if (!is.finite(v) || v == 0) return(NA_real_)
  i <- seq_along(x) - 1
  z <- sum((x - mean(x)) * exp(-2i * pi * i / period))
  Mod(z)^2 / (length(x) * v)
}

gc_cpg <- function(seq) {
  ch <- strsplit(seq, "", fixed = TRUE)[[1]]
  n <- sum(ch %in% c("A", "C", "G", "T"))
  g <- sum(ch == "G"); cc <- sum(ch == "C")
  cg <- lengths(regmatches(seq, gregexpr("CG", seq, fixed = TRUE)))
  c(gc = if (n) (g + cc) / n else NA_real_, cpg_oe = if (g > 0 && cc > 0) cg * n / (cc * g) else NA_real_)
}
