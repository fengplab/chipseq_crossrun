## Term enrichment of the TFs whose known motifs (JASPAR or other databases) the motif families match (Tomtom).
## Functions only; used by R/31_known_tf_terms.R and tests/test_tf_terms.R.
##
## Per module (primary members; a family without a module is its own set, named after the family):
##   module TFs  = TF genes of the known motifs matched by the module's family representatives at Tomtom E <= known_evalue
##   universe    = TF genes of all motifs in the known-motif databases (known_motif_index.tsv), restricted per source
##                 to the genes that source annotates (a gene no term can contain cannot be counted against any term)
##   each TF gene counts once, however many of its motifs were matched (paralogous motifs are reported in the gene
##   table, not counted twice)
##   test        = one-sided Fisher exact (hypergeometric upper tail) per module x term, for terms with
##                 min_set..max_set universe genes and >= 1 module gene; BH within each source over all module x term
##                 tests of that source
## Sources: JASPAR TF class and TF family (tf_class_table; per motif, given to each of its genes), and any gene-set
## table (source, term_id, term_name, gene) such as the one bin/fetch_tf_gene_sets.py builds (GO BP, Reactome).

## TF gene symbols of a known motif from its name (alt_id):
##   JASPAR  'FOS::JUN(var.2)' -> FOS, JUN ; 'Ahr::Arnt' -> AHR, ARNT (upper case: mouse names match human symbols)
##   HOCOMOCO 'SP1.H12CORE.0.P.B' -> SP1 ; 'ANDR_HUMAN.H11MO.0.A' -> ANDR (HOCOMOCO v11 names are UniProt-like and
##   may not be gene symbols; they then stay outside the annotated universe and are counted as unannotated)
tf_genes <- function(alt_id) {
  x <- sub("\\(var\\.[0-9]+\\)$", "", alt_id)                  # JASPAR variant suffix (contains a dot: remove first)
  x <- sub("\\.H1[0-9].*$", "", x)                              # HOCOMOCO v11/v12 suffix
  x <- sub("_[A-Z]+$", "", x)                                   # HOCOMOCO v11 species tag (_HUMAN, _MOUSE)
  lapply(strsplit(toupper(x), "::", fixed = TRUE), function(g) unique(trimws(g[nzchar(trimws(g))])))
}

## long table motif_id -> gene
motif_gene_table <- function(kidx) {
  g <- tf_genes(kidx$alt_id)
  data.table(motif_id = rep(kidx$motif_id, lengths(g)), gene = unlist(g))
}

## gene sets from the tf_class_table: one term per class and per family, holding every gene of a motif with that class
class_sets <- function(kidx, mg) {
  if (!all(c("tf_class", "tf_family") %in% names(kidx))) return(NULL)
  out <- list()
  for (col in c("tf_class", "tf_family")) {
    d <- kidx[!is.na(get(col)) & get(col) != "NA", .(motif_id, term = get(col))]
    d <- d[, .(term = unlist(strsplit(term, ";", fixed = TRUE))), by = motif_id]   # dimers: 'A;B'
    d <- unique(merge(d, mg, by = "motif_id", allow.cartesian = TRUE)[, .(term, gene)])
    if (nrow(d)) out[[col]] <- d[, .(source = if (col == "tf_class") "JASPAR TF class" else "JASPAR TF family",
                                     term_id = term, term_name = term, gene)]
  }
  if (length(out)) rbindlist(out) else NULL
}

## matches: data.table family_id, motif_id, e_value (already filtered at known_evalue)
## sets:    named list module_id -> family ids
## gs:      data.table source, term_id, term_name, gene
## universe_genes: character, all TF genes of the databases
tf_term_enrichment <- function(matches, sets, mg, gs, universe_genes, min_set = 10, max_set = 500) {
  fam_genes <- unique(merge(matches[, .(family_id, motif_id)], mg, by = "motif_id", allow.cartesian = TRUE)[, .(family_id, gene)])
  res <- list()
  for (src in unique(gs$source)) {
    g <- unique(gs[source == src & gene %in% universe_genes, .(term_id, term_name, gene)])
    U <- unique(g$gene); N <- length(U)
    if (!N) next
    sz <- g[, .(K = uniqueN(gene)), by = .(term_id, term_name)][K >= min_set & K <= max_set]
    if (!nrow(sz)) next
    g <- g[term_id %in% sz$term_id]
    for (m in names(sets)) {
      mod <- unique(fam_genes[family_id %in% sets[[m]], gene])
      mod_u <- intersect(mod, U); n <- length(mod_u)
      if (!n) next
      ov <- g[gene %in% mod_u, .(k = uniqueN(gene), genes = paste(sort(unique(gene)), collapse = ",")), by = term_id]
      if (!nrow(ov)) next
      x <- merge(sz, ov, by = "term_id")
      x[, `:=`(module_id = m, families = paste(sort(sets[[m]]), collapse = "+"), n_families = length(sets[[m]]),
               source = src, n_module_tfs = length(mod), n_module_tfs_annotated = n, n_universe = N,
               expected = n * K / N)]
      x[, fold := k / expected]
      x[, p := phyper(k - 1, K, N - K, n, lower.tail = FALSE)]
      res[[length(res) + 1]] <- x
    }
  }
  if (!length(res)) return(data.table())
  r <- rbindlist(res)
  r[, q := p.adjust(p, "BH"), by = source]
  setcolorder(r, c("module_id", "n_families", "families", "source", "term_id", "term_name", "n_module_tfs",
                   "n_module_tfs_annotated", "n_universe", "K", "k", "expected", "fold", "p", "q", "genes"))
  setnames(r, c("K", "k"), c("n_term_tfs", "n_overlap"))
  r[order(source, p, module_id)]
}
