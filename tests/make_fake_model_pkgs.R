#!/usr/bin/env Rscript
## Build and install stand-ins for fixest and ashr into a library directory, for running the binding-model tests
## where the real packages cannot be installed (no CRAN or conda access). They are NOT the real packages:
##   fixest::feols()  = stats::lm() with the fixed effects as factors, cluster-robust SEs (sandwich::vcovCL, HC0)
##   ashr::ash()      = no shrinkage at all (posterior mean = the estimate, lfsr from a normal approximation)
## A test using them checks the pipeline's wiring and whether planted effects are recovered, not the real packages'
## numerics; any result from such a run must be labelled as produced with these stand-ins.
## Usage: Rscript tests/make_fake_model_pkgs.R <libdir>
lib <- commandArgs(TRUE)[1]
dir.create(lib, showWarnings = FALSE, recursive = TRUE)
src <- file.path(tempdir(), "fakepkgs"); unlink(src, recursive = TRUE); dir.create(src, recursive = TRUE)

pkg <- function(name, deps, code) {
  d <- file.path(src, name); dir.create(file.path(d, "R"), recursive = TRUE)
  writeLines(c(sprintf("Package: %s", name), "Version: 0.0.0.9000",
               sprintf("Title: Test stand-in for %s", name), "Author: test", "Maintainer: test <test@example.org>",
               sprintf("Description: Stand-in for %s used by this repository's tests. Not the real package.", name),
               "License: MIT + file LICENSE", if (length(deps)) paste("Imports:", paste(deps, collapse = ", ")) else NULL),
             file.path(d, "DESCRIPTION"))
  writeLines(c("YEAR: 2026", "COPYRIGHT HOLDER: test"), file.path(d, "LICENSE"))
  writeLines(c("exportPattern(\"^[^.]\")", if ("sandwich" %in% deps) "importFrom(sandwich, vcovCL, vcovHC)" else NULL,
               if (name == "fixest") "S3method(predict, fixest)" else NULL), file.path(d, "NAMESPACE"))
  writeLines(code, file.path(d, "R", paste0(name, ".R")))
  d
}

fixest_code <- c(
'feols <- function(fml, data, vcov = NULL, lean = FALSE, warn = FALSE, notes = FALSE, ...) {',
'  p <- as.character(fml)[3]',
'  parts <- strsplit(p, "|", fixed = TRUE)[[1]]',
'  rhs <- trimws(parts[1])',
'  fe <- if (length(parts) > 1) trimws(unlist(strsplit(parts[2], "+", fixed = TRUE))) else character()',
'  d <- as.data.frame(data)',
'  for (f in fe) d[[f]] <- factor(d[[f]])',
'  f2 <- stats::as.formula(paste(as.character(fml)[2], "~", paste(c(rhs, fe), collapse = " + ")))',
'  fit <- stats::lm(f2, data = d)',
'  cl <- if (inherits(vcov, "formula")) all.vars(vcov) else NULL',
'  V <- if (!is.null(cl) && all(cl %in% names(d))) sandwich::vcovCL(fit, cluster = d[[cl[1]]], type = "HC0")',
'       else if (!is.null(vcov)) sandwich::vcovHC(fit, type = "HC0") else stats::vcov(fit)',
'  structure(list(fit = fit, V = V, fe = fe), class = "fixest")',
'}',
'coeftable <- function(object, ...) {',
'  b <- stats::coef(object$fit); V <- object$V',
'  keep <- intersect(names(b)[!is.na(b)], rownames(V))',
'  keep <- setdiff(keep, "(Intercept)")',
'  if (length(object$fe)) keep <- keep[!grepl(paste0("^(", paste(object$fe, collapse = "|"), ")"), keep)]',
'  est <- b[keep]; se <- sqrt(diag(V)[keep])',
'  m <- cbind(Estimate = est, `Std. Error` = se, `t value` = est / se,',
'             `Pr(>|t|)` = 2 * stats::pt(-abs(est / se), df = stats::df.residual(object$fit)))',
'  rownames(m) <- keep',
'  m',
'}',
'setFixest_nthreads <- function(...) invisible(NULL)',
'setFixest_notes <- function(...) invisible(NULL)',
'predict.fixest <- function(object, newdata, ...) {',
'  d <- as.data.frame(newdata)',
'  for (f in object$fe) d[[f]] <- factor(d[[f]], levels = levels(object$fit$model[[f]]))',
'  suppressWarnings(stats::predict(object$fit, newdata = d))',
'}')

ashr_code <- c(
'ash <- function(betahat, sebetahat, mixcompdist = "normal", ...)',
'  structure(list(pm = betahat, psd = sebetahat,',
'                 lfsr = 2 * stats::pnorm(-abs(betahat / sebetahat))), class = "ash")',
'get_pm <- function(a) a$pm',
'get_psd <- function(a) a$psd',
'get_lfsr <- function(a) a$lfsr')

d1 <- pkg("fixest", "sandwich", fixest_code)
d2 <- pkg("ashr", character(), ashr_code)
for (d in c(d1, d2)) {
  r <- system2(file.path(R.home("bin"), "R"), c("CMD", "INSTALL", "--no-docs", "--no-byte-compile",
                                                paste0("--library=", lib), shQuote(d)), stdout = TRUE, stderr = TRUE)
  if (!any(grepl("DONE", r))) { cat(r, sep = "\n"); stop("installing the stand-in for ", basename(d), " failed") }
}
cat("installed stand-ins for fixest and ashr into", lib, "\n")
