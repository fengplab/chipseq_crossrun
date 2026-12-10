## Co-occupancy modules of the motif families from combined evidence (step 05; motifs.family_modules, method leiden).
## Usage: Rscript R/module_cluster.R config.yaml <evidence prefix> <out dir>
##   <evidence prefix>: bin/module_evidence.py output (.pairs.tsv, .resamples.tsv.gz, .families.tsv)
## 1. Graph: families are nodes; an edge joins two families whose combined similarity is >= min_edge, weighted by it.
## 2. Leiden (igraph::cluster_leiden, modularity objective) at every resolution in `resolutions`, on the data and on
##    every resample (genome blocks drawn with replacement; bin/module_evidence.py). Stability of a resolution = mean
##    adjusted Rand index between the data partition and each resample's partition. The resolution used is the most
##    stable one that gives at least 2 communities, not every family alone, and at least one community of >= 2
##    families (all-in-one and all-alone partitions are trivially stable); ties go to the lower resolution (fewer,
##    larger modules). `resolution` in the config fixes it instead.
## 3. Modules = communities of >= 2 families (M01, M02, ... by size); a family alone has no module.
##    Family stability = mean share of resamples in which it is in the same community as each other member of its
##    module (alone: share of resamples in which it is alone).
## 4. Secondary membership: a family in a module also joins another module when its mean combined similarity to that
##    module's members is >= secondary_frac x its mean similarity to its own module's other members and >= min_edge.
##    Families alone get no secondary membership.
## Writes in <out dir>: family_modules.tsv (one row per membership), family_module_pairs.tsv, family_module_sweep.tsv,
##   family_module_layout.tsv, family_module_overlap.tsv (temporary names, renamed on success).
suppressPackageStartupMessages({library(data.table); library(yaml); library(igraph)})
a <- commandArgs(TRUE)
if (length(a) < 3) stop("usage: Rscript R/module_cluster.R config.yaml <evidence prefix> <out dir>")
cfg <- yaml::read_yaml(a[1]); pre <- a[2]; od <- a[3]
`%||%` <- function(x, y) if (is.null(x) || length(x) == 0) y else x
msg <- function(...) message(sprintf("[%s] [module_cluster] ", format(Sys.time(), "%H:%M:%S")), ...)
fm <- cfg[["motifs"]][["family_modules"]] %||% list()
min_edge <- as.numeric(fm[["min_edge"]] %||% 0.1)
sec_frac <- as.numeric(fm[["secondary_frac"]] %||% 0.8)
res_grid <- as.numeric(unlist(fm[["resolutions"]] %||% seq(0.2, 2, by = 0.2)))
res_fix <- fm[["resolution"]]
seed <- as.integer(fm[["seed"]] %||% 7)

P <- fread(paste0(pre, ".pairs.tsv"), na.strings = "NA")
RS <- fread(cmd = sprintf("gzip -dc '%s'", paste0(pre, ".resamples.tsv.gz")), na.strings = "NA")   # gzip -dc: fread needs R.utils to read .gz directly
FA <- fread(paste0(pre, ".families.tsv"))
fams <- sort(FA$family_id)
if (length(fams) < 2) stop("fewer than 2 families")

## Leiden with the resolution argument of the installed igraph (renamed from resolution_parameter in igraph 2.x)
res_arg <- if ("resolution" %in% names(formals(igraph::cluster_leiden))) "resolution" else "resolution_parameter"
leiden <- function(edges, gamma) {
  g <- make_empty_graph(n = length(fams), directed = FALSE)
  V(g)$name <- fams
  e <- edges[!is.na(combined) & combined >= min_edge]
  if (nrow(e)) g <- add_edges(g, as.vector(t(cbind(match(e$family_a, fams), match(e$family_b, fams)))), weight = e$combined)
  if (!ecount(g)) return(list(m = seq_along(fams), g = g))      # no pair reaches min_edge: every family alone
  set.seed(seed)
  args <- list(g, objective_function = "modularity", weights = E(g)$weight, n_iterations = -1)
  args[[res_arg]] <- gamma
  m <- membership(do.call(cluster_leiden, args))
  list(m = as.integer(m), g = g)
}
## adjusted Rand index (Hubert & Arabie 1985); when the expected and maximum index coincide (e.g. both partitions put
## every family alone) it is 1 for identical partitions and 0 otherwise
ari <- function(x, y) {
  tab <- table(x, y); c2 <- function(n) n * (n - 1) / 2
  sij <- sum(c2(tab)); sa <- sum(c2(rowSums(tab))); sb <- sum(c2(colSums(tab))); n2 <- c2(length(x))
  e <- sa * sb / n2; mx <- (sa + sb) / 2
  same <- length(unique(paste(x, y))) == length(unique(x)) && length(unique(x)) == length(unique(y))
  if (abs(mx - e) < 1e-12) return(as.numeric(same))
  (sij - e) / (mx - e)
}
valid <- function(m) { tb <- table(m); length(tb) >= 2 && length(tb) < length(m) && any(tb >= 2) }

rs_ids <- sort(setdiff(unique(RS$resample), 0L))
RSl <- split(RS[resample != 0], by = "resample", keep.by = FALSE)
grid <- if (!is.null(res_fix)) as.numeric(res_fix) else res_grid
sweep <- rbindlist(lapply(grid, function(gm) {
  m0 <- leiden(P, gm)$m
  ar <- vapply(RSl, function(x) ari(m0, leiden(x, gm)$m), 0)
  tb <- table(m0)
  data.table(resolution = gm, n_communities = length(tb), n_modules = sum(tb >= 2), n_families_in_modules = sum(tb[tb >= 2]),
             mean_ari = mean(ar), sd_ari = sd(ar), valid = valid(m0))
}))
if (!is.null(res_fix)) {
  gamma_used <- as.numeric(res_fix); why <- "fixed (motifs.family_modules.resolution)"
} else if (sweep[valid == TRUE, .N]) {
  best <- sweep[valid == TRUE][order(-round(mean_ari, 9), resolution)][1]
  gamma_used <- best$resolution; why <- sprintf("most stable (mean ARI %.3f over %d resamples)", best$mean_ari, length(rs_ids))
} else {
  gamma_used <- NA_real_; why <- "no resolution gives modules: every family stays alone"
  msg("WARNING: ", why, " (combined similarities below min_edge, or one community at every resolution)")
}
sweep[, chosen := !is.na(gamma_used) & abs(resolution - gamma_used) < 1e-12]
msg("resolution ", if (is.na(gamma_used)) "none" else gamma_used, ": ", why)

m0 <- if (is.na(gamma_used)) seq_along(fams) else leiden(P, gamma_used)$m
tb <- table(m0)
big <- as.integer(names(tb)[tb >= 2])
ord <- big[order(-tb[as.character(big)], vapply(big, function(k) min(fams[m0 == k]), ""))]
mod_of <- setNames(rep(NA_character_, length(fams)), fams)
for (i in seq_along(ord)) mod_of[fams[m0 == ord[i]]] <- sprintf("M%02d", i)

## co-clustering over resamples at the gamma_used resolution -> family stability
co <- matrix(0, length(fams), length(fams), dimnames = list(fams, fams))
alone <- setNames(numeric(length(fams)), fams)
if (!is.na(gamma_used) && length(RSl)) {
  for (x in RSl) {
    mr <- leiden(x, gamma_used)$m; co <- co + outer(mr, mr, "==")
    alone <- alone + as.numeric(as.vector(table(mr)[as.character(mr)]) == 1)   # unnamed: keep the family names
  }
  co <- co / length(RSl); alone <- alone / length(RSl)
}
stab <- vapply(fams, function(f) {
  if (!length(RSl) || is.na(gamma_used)) return(NA_real_)
  if (is.na(mod_of[f])) return(unname(alone[f]))
  mem <- setdiff(names(mod_of)[!is.na(mod_of) & mod_of == mod_of[f]], f)
  mean(co[f, mem])
}, 0)

## secondary memberships
S <- matrix(NA_real_, length(fams), length(fams), dimnames = list(fams, fams))
S[cbind(P$family_a, P$family_b)] <- P$combined; S[cbind(P$family_b, P$family_a)] <- P$combined
mods <- sort(unique(na.omit(mod_of)))
memb <- lapply(setNames(mods, mods), function(m) names(mod_of)[!is.na(mod_of) & mod_of == m])
aff <- function(f, m) { x <- S[f, setdiff(memb[[m]], f)]; if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE) }
rows <- list()
for (f in fams) {
  own <- mod_of[f]
  rows[[length(rows) + 1]] <- data.table(family_id = f, module_id = own, membership = if (is.na(own)) "none" else "primary",
                                         affinity = if (is.na(own)) NA_real_ else aff(f, own))
  if (is.na(own)) next
  a_own <- aff(f, own)
  for (m in setdiff(mods, own)) {
    am <- aff(f, m)
    if (!is.na(am) && !is.na(a_own) && am >= sec_frac * a_own && am >= min_edge)
      rows[[length(rows) + 1]] <- data.table(family_id = f, module_id = m, membership = "secondary", affinity = am)
  }
}
FM <- rbindlist(rows)
FM[, module_size := vapply(module_id, function(m) if (is.na(m)) NA_integer_ else length(memb[[m]]), 0L)]
FM[, module_families := vapply(module_id, function(m) if (is.na(m)) NA_character_ else paste(sort(memb[[m]]), collapse = "+"), "")]
FM[, stability := stab[family_id]]
FM <- merge(FM, FA[, .(family_id, n_sites = n_genome_sites)], by = "family_id")
FM[, compared := TRUE]
setorder(FM, module_id, membership, family_id, na.last = TRUE)
setcolorder(FM, c("family_id", "module_id", "membership", "module_size", "module_families", "affinity", "stability", "n_sites", "compared"))

## pairs (table02h) and module x module overlap
P[, same_module := !is.na(mod_of[family_a]) & !is.na(mod_of[family_b]) & mod_of[family_a] == mod_of[family_b]]   # a lone family: FALSE, not NA
OV <- if (length(mods) >= 1) rbindlist(lapply(mods, function(x) rbindlist(lapply(mods, function(y) {
  a_ <- memb[[x]]; b_ <- memb[[y]]
  sim <- if (x == y) { v <- S[a_, a_]; mean(v[upper.tri(v)], na.rm = TRUE) } else mean(S[a_, b_], na.rm = TRUE)
  sh <- FM[membership == "secondary" & ((module_id == y & family_id %in% a_) | (module_id == x & family_id %in% b_)), uniqueN(family_id)]
  data.table(module_a = x, module_b = y, mean_combined = sim, shared_families = if (x == y) length(a_) else sh)
})))) else data.table(module_a = character(), module_b = character(), mean_combined = numeric(), shared_families = integer())

## layout for the network figure (Fruchterman-Reingold on the data graph, seeded)
g0 <- leiden(P, if (is.na(gamma_used)) 1 else gamma_used)$g
set.seed(seed)
xy <- if (ecount(g0)) layout_with_fr(g0, weights = E(g0)$weight) else layout_in_circle(g0)
LY <- data.table(family_id = fams, x = xy[, 1], y = xy[, 2], module_id = mod_of[fams])

dir.create(od, showWarnings = FALSE, recursive = TRUE)
outs <- list(family_modules = FM, family_module_pairs = P, family_module_sweep = sweep, family_module_layout = LY,
             family_module_overlap = OV)
for (n in names(outs)) fwrite(outs[[n]], file.path(od, paste0(n, ".tsv.tmp")), sep = "\t", na = "NA", quote = FALSE)
for (n in names(outs)) file.rename(file.path(od, paste0(n, ".tsv.tmp")), file.path(od, paste0(n, ".tsv")))
msg(length(fams), " families -> ", length(mods), " modules (", sum(!is.na(mod_of)), " families; ",
    FM[membership == "secondary", .N], " secondary memberships); igraph ", as.character(packageVersion("igraph")))
