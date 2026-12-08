# =============================================================================
# preprocess.R
#
# One-off build step. Reads four DepMap Public release files (CSV, from Broad's
# portal or figshare), then writes compact Parquet files to data/ so the app
# never has to load them again. Run with:
#
#   Rscript preprocess.R <raw_dir>
#
# <raw_dir> holds CRISPRGeneEffect.csv, OmicsCNGene.csv,
# OmicsSomaticMutations.csv and Model.csv from one release (24Q4 or newer;
# the layout is the same in later releases). The Bioconductor depmap package
# is no longer used because it stops at 22Q2.
#
# Other modes, which skip the slow raw DepMap tables:
#   Rscript preprocess.R effects   rebuild the effect tables and all GO outputs
#                                  from the existing crispr.parquet + meta.parquet
#   Rscript preprocess.R go        redo only the GO outputs from the existing
#                                  lineage_effects.parquet + pan_effects.parquet
#
# Outputs (all in data/, all gitignored):
#   crispr.parquet          depmap_id, gene_name, dependency   (sorted by gene)
#   meta.parquet            depmap_id, cell_line_name, primary_disease, lineage
#   copy_number.parquet     depmap_id, gene_name, log_copy_number (sorted by gene)
#   mutations.parquet       depmap_id, gene_name              (distinct, sorted)
#   lineage_effects.parquet gene_name, lineage, n_lineage, n_other, cohen_d, p, q,
#                           mean_effect, median_effect, frac_dependent
#   pan_effects.parquet     gene_name, n, mean_effect, median_effect, frac_dependent
#   gene_go.parquet         gene_name, ontology, ID   (GOALL, BP + CC, sorted by gene)
#   go_terms.parquet        ontology, ID, term, depth, x, y, n_genes, in_cell_death
#   go_edges.parquet        ontology, child, parent, relation   (is_a + part_of)
#   go_ora.parquet          lineage, metric, ontology, ID, count, term_size, k,
#                           fold_enrichment, p, p.adjust, genes
#   go_gsea.parquet         lineage, metric, ontology, ID, size, NES, p, p.adjust,
#                           leading_edge
#
# Sorting by gene_name and using small row groups lets arrow skip most of a
# file when the app filters to one gene.
#
# lineage_effects: Cohen's d is (lineage mean - other-lineage mean) / pooled SD,
# so a negative d means the lineage is MORE dependent than the rest. The p-value
# is a Welch t-test computed from summary statistics (fast for ~500k tests); it
# is not the Wilcoxon test used for the WT-vs-altered comparison in app.R. q is
# Benjamini-Hochberg across all genes within a lineage. mean_effect /
# median_effect are the lineage's own CRISPR scores (the "dependency score");
# frac_dependent is the share of its lines with a score <= DEP_CUT.
#
# GO enrichment runs for every lineage x metric x ontology (BP, CC). There are
# two ways to rank genes ("metric"):
#   specificity  Cohen's d of the lineage vs the rest (lineage-selective genes)
#   dependency   the lineage's mean CRISPR score (essential genes)
# lineage "__all__" (All Cancer Types) exists only for the dependency metric and
# uses pan_effects.
# ORA (hypergeometric = one-sided Fisher's exact test; universe = all screened
# genes; BH across all tested terms of one ontology). Hit lists:
#   specificity  d <= GO_D_CUT and q < GO_Q_CUT
#   dependency   mean_effect <= DEP_CUT
# GSEA (fgsea multilevel) on all genes ranked by cohen_d or mean_effect, GO sets
# of size GSEA_MIN..GSEA_MAX. Negative NES = the term is enriched among genes
# that are more dependent (dependency) or more lineage-selective (specificity).
# Both keep rows with p.adjust < KEEP_P; the app filters further.
#
# go_terms holds a radial layout of the whole ontology (is_a + part_of DAG):
# radius = depth (longest path from the root; neighbours alternate between three
# sub-rings at +-0.3 to spread crowded rings), angle from a spanning tree in
# which each term hangs under one parent at depth - 1 and gets an angular
# wedge proportional to its number of leaves, so subtrees stay together.
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(arrow)
})

OUT_DIR <- "data"
MIN_LINEAGE_N <- 5
GO_D_CUT <- -0.5
GO_Q_CUT <- 0.05
GO_MIN_HITS <- 2
GO_MIN_TERM <- 5
GO_MAX_TERM <- 2000
CELL_DEATH_ROOT <- "GO:0008219"
DEP_CUT <- -0.5
GSEA_MIN <- 10
GSEA_MAX <- 500
KEEP_P <- 0.25
ONTOLOGIES <- c("BP", "CC")
GO_ROOTS <- c(BP = "GO:0008150", CC = "GO:0005575")
ALL_KEY <- "__all__"  # same as ALL_CANCER in app.R
CHUNK <- 100000

ARGS <- commandArgs(trailingOnly = TRUE)
GO_ONLY <- "go" %in% ARGS
EFFECTS_ONLY <- "effects" %in% ARGS
RAW_DIR <- setdiff(ARGS, c("go", "effects"))[1]
if (!GO_ONLY && !EFFECTS_ONLY && (is.na(RAW_DIR) || !dir.exists(RAW_DIR))) {
  stop("Usage: Rscript preprocess.R <raw_dir>   (or: Rscript preprocess.R effects | go)", call. = FALSE)
}
raw <- function(f) {
  p <- file.path(RAW_DIR, f)
  if (!file.exists(p)) stop("Missing ", p, call. = FALSE)
  p
}

# Wide release matrix (models in rows, "SYMBOL (EntrezID)" in columns) to a long
# depmap_id, gene_name, <value> Parquet file sorted by gene. The CSV is read in
# chunks of GENE_CHUNK genes, taken in alphabetical order, so memory stays small
# (the copy number CSV is 1.4 GB) and the file is globally sorted by gene without
# a full sort. Drops NA values and duplicate symbols (the first column wins).
GENE_CHUNK <- 2000

write_wide_sorted <- function(file, value, parquet) {
  path <- raw(file)
  hdr <- names(data.table::fread(path, nrows = 0, check.names = FALSE))
  genes <- data.frame(col = hdr[-1], gene_name = sub(" \\(.*$", "", hdr[-1]))
  genes <- genes[!duplicated(genes$gene_name), ]
  genes <- genes[order(genes$gene_name, method = "radix"), ]
  groups <- split(genes, ceiling(seq_len(nrow(genes)) / GENE_CHUNK))
  writer <- NULL
  n_rows <- 0
  for (g in groups) {
    dt <- data.table::fread(path, select = c(hdr[1], g$col), check.names = FALSE)
    data.table::setnames(dt, c("depmap_id", g$gene_name))
    long <- data.table::melt(dt, id.vars = "depmap_id", variable.name = "gene_name",
                             value.name = value, na.rm = TRUE, variable.factor = FALSE)
    rm(dt)
    long <- long[order(long$gene_name, method = "radix"), ]
    tab <- arrow::arrow_table(long)
    if (is.null(writer)) {
      writer <- arrow::ParquetFileWriter$create(
        tab$schema, arrow::FileOutputStream$create(out(parquet)),
        properties = arrow::ParquetWriterProperties$create(names(tab), compression = "zstd"))
    }
    writer$WriteTable(tab, chunk_size = CHUNK)
    n_rows <- n_rows + nrow(long)
    rm(long, tab)
    invisible(gc())
  }
  writer$Close()
  message(sprintf("  %s: %s rows, %.1f MB", parquet,
                  format(n_rows, big.mark = ","), file.size(out(parquet)) / 1e6))
}

dir.create(OUT_DIR, showWarnings = FALSE)
out <- function(f) file.path(OUT_DIR, f)

write_sorted <- function(df, file) {
  df <- arrange(df, gene_name)
  write_parquet(df, out(file), compression = "zstd", chunk_size = CHUNK)
  message(sprintf("  %s: %s rows, %.1f MB", file,
                  format(nrow(df), big.mark = ","), file.size(out(file)) / 1e6))
}

if (!GO_ONLY && !EFFECTS_ONLY) {
  # -- Raw tables ---------------------------------------------------------------
  message("CRISPR gene effects")
  write_wide_sorted("CRISPRGeneEffect.csv", "dependency", "crispr.parquet")

  message("Cell line metadata")
  meta <- data.table::fread(raw("Model.csv"),
                            select = c("ModelID", "CellLineName", "OncotreePrimaryDisease", "OncotreeLineage")) %>%
    as_tibble() %>%
    transmute(depmap_id = ModelID, cell_line_name = CellLineName,
              primary_disease = OncotreePrimaryDisease, lineage = OncotreeLineage) %>%
    distinct(depmap_id, .keep_all = TRUE)
  write_parquet(meta, out("meta.parquet"), compression = "zstd")
  message(sprintf("  meta.parquet: %d rows", nrow(meta)))

  message("Mutation calls")
  # The release file lists coding variants only (moderate and high impact), so
  # any row counts as a mutation call.
  mut <- data.table::fread(raw("OmicsSomaticMutations.csv"), select = c("ModelID", "HugoSymbol")) %>%
    as_tibble() %>%
    transmute(depmap_id = ModelID, gene_name = HugoSymbol) %>%
    filter(!is.na(gene_name), gene_name != "") %>%
    distinct()
  write_sorted(mut, "mutations.parquet")
  rm(mut)

  message("Copy number (large table)")
  # OmicsCNGene is log2(relative copy number + 1), diploid about 1.0, the same
  # scale as before, so CN_LOSS_CUT in app.R still applies.
  write_wide_sorted("OmicsCNGene.csv", "log_copy_number", "copy_number.parquet")
  invisible(gc())
}

# -- Gene scores and lineage vs rest effect sizes ---------------------------------
# data.table keeps the ~20M-row CRISPR table well inside the memory cap.
if (!GO_ONLY) {
  message("Gene scores and lineage effect sizes")
  meta_lin <- data.table::as.data.table(
    read_parquet(out("meta.parquet"), col_select = c("depmap_id", "lineage"))
  )[!is.na(lineage)]
  d <- data.table::as.data.table(read_parquet(out("crispr.parquet")))

  # Pan-cancer dependency scores over every line with CRISPR data (as the app's
  # All Cancer Types view).
  pan <- d[, .(n = .N, mean_effect = mean(dependency), median_effect = median(dependency),
               frac_dependent = mean(dependency <= DEP_CUT)), by = gene_name]
  pan <- arrange(as_tibble(pan), gene_name)
  write_parquet(pan, out("pan_effects.parquet"), compression = "zstd")
  message(sprintf("  pan_effects.parquet: %s rows", format(nrow(pan), big.mark = ",")))

  d <- d[meta_lin, on = "depmap_id", nomatch = NULL]
  totals <- d[, .(n_all = .N, s_all = sum(dependency), ss_all = sum(dependency^2)), by = gene_name]
  by_lin <- d[, .(n_lineage = .N, s1 = sum(dependency), ss1 = sum(dependency^2),
                  median_effect = median(dependency),
                  frac_dependent = mean(dependency <= DEP_CUT)),
              by = .(gene_name, lineage)]
  rm(d)
  invisible(gc())

  eff <- as_tibble(by_lin) %>%
    filter(n_lineage >= MIN_LINEAGE_N) %>%
    inner_join(as_tibble(totals), by = "gene_name") %>%
    mutate(
      n_other = n_all - n_lineage,
      m1 = s1 / n_lineage,
      m2 = (s_all - s1) / n_other,
      v1 = pmax((ss1 - n_lineage * m1^2) / (n_lineage - 1), 0),
      v2 = pmax(((ss_all - ss1) - n_other * m2^2) / (n_other - 1), 0),
      pooled = sqrt(((n_lineage - 1) * v1 + (n_other - 1) * v2) / (n_lineage + n_other - 2)),
      cohen_d = (m1 - m2) / pooled,
      se = sqrt(v1 / n_lineage + v2 / n_other),
      tstat = (m1 - m2) / se,
      df = se^4 / ((v1 / n_lineage)^2 / (n_lineage - 1) + (v2 / n_other)^2 / (n_other - 1)),
      p = 2 * pt(-abs(tstat), df),
      mean_effect = m1
    ) %>%
    filter(is.finite(cohen_d), is.finite(p)) %>%
    group_by(lineage) %>%
    mutate(q = p.adjust(p, method = "BH")) %>%
    ungroup() %>%
    select(gene_name, lineage, n_lineage, n_other, cohen_d, p, q,
           mean_effect, median_effect, frac_dependent) %>%
    arrange(lineage, gene_name)
  rm(by_lin, totals)
  write_parquet(eff, out("lineage_effects.parquet"), compression = "zstd")
  message(sprintf("  lineage_effects.parquet: %s rows", format(nrow(eff), big.mark = ",")))

  # Spot check against the reference figure (kidney: VHL ~ 1.7, TP53 ~ 1.3).
  message("Kidney spot check (Cohen's d, q, mean score):")
  print(as.data.frame(
    eff %>% filter(lineage == "Kidney", gene_name %in% c("VHL", "TP53", "MCL1", "PTEN", "GPX4", "BCL2L1")) %>%
      mutate(cohen_d = round(cohen_d, 2), q = signif(q, 2), mean_effect = round(mean_effect, 2)) %>%
      select(gene_name, n_lineage, n_other, cohen_d, q, mean_effect)
  ))
} else {
  eff <- read_parquet(out("lineage_effects.parquet"))
  pan <- read_parquet(out("pan_effects.parquet"))
}

# -- GO annotation, hierarchy and layout -----------------------------------------
message("GO annotation (BP + CC)")
suppressPackageStartupMessages({
  library(org.Hs.eg.db)  # masks dplyr::select; use dplyr::select below
  library(GO.db)
})

universe <- sort(unique(eff$gene_name))
N <- length(universe)
# GOALL returns one row per gene x term x evidence code, so query in gene
# chunks and drop duplicates as we go to keep peak memory low.
go_map <- lapply(split(universe, ceiling(seq_along(universe) / 1000)), function(keys) {
  suppressMessages(AnnotationDbi::select(
    org.Hs.eg.db, keys = keys, keytype = "SYMBOL", columns = c("GOALL", "ONTOLOGYALL")
  )) %>%
    filter(ONTOLOGYALL %in% ONTOLOGIES, !is.na(GOALL)) %>%
    distinct(gene_name = SYMBOL, ontology = ONTOLOGYALL, ID = GOALL)
}) %>%
  bind_rows() %>%
  arrange(gene_name, ontology, ID)
invisible(gc())
write_parquet(go_map, out("gene_go.parquet"), compression = "zstd", chunk_size = CHUNK)
message(sprintf("  gene_go.parquet: %s rows", format(nrow(go_map), big.mark = ",")))

# Genes per term, by ontology (all sizes; filtered per method below).
term_sets <- lapply(setNames(ONTOLOGIES, ONTOLOGIES), function(o) {
  m <- go_map[go_map$ontology == o, ]
  split(m$gene_name, m$ID)
})
death_terms <- c(CELL_DEATH_ROOT, GOBPOFFSPRING[[CELL_DEATH_ROOT]])

# Radial layout of one ontology. See the header for the method.
build_layout <- function(onto) {
  pmap <- as.list(if (onto == "BP") GOBPPARENTS else GOCCPARENTS)
  edges <- tibble(
    child = rep(names(pmap), lengths(pmap)),
    parent = unlist(pmap, use.names = FALSE),
    relation = unlist(lapply(pmap, names), use.names = FALSE)
  ) %>%
    filter(relation %in% c("isa", "part of"), parent != "all") %>%
    distinct()
  root <- GO_ROOTS[[onto]]

  # Longest path from the root, by relaxation (values only grow; stops on a DAG).
  ids <- unique(c(root, edges$child, edges$parent))
  depth <- setNames(rep(NA_integer_, length(ids)), ids)
  depth[root] <- 0L
  repeat {
    pd <- depth[edges$parent] + 1L
    ok <- !is.na(pd)
    nd <- tapply(pd[ok], edges$child[ok], max)
    cur <- depth[names(nd)]
    upd <- is.na(cur) | nd > cur
    if (!any(upd)) break
    depth[names(nd)[upd]] <- as.integer(nd[upd])
  }
  depth <- depth[!is.na(depth)]
  edges <- filter(edges, child %in% names(depth), parent %in% names(depth))

  # Spanning tree: one parent at depth - 1 per term (is_a preferred).
  span <- edges %>%
    filter(depth[parent] == depth[child] - 1L) %>%
    arrange(child, relation != "isa", parent) %>%
    distinct(child, .keep_all = TRUE)
  nodes <- tibble(ID = names(depth), depth = unname(depth)) %>%
    left_join(dplyr::select(span, ID = child, parent), by = "ID") %>%
    arrange(depth, parent, ID)

  # Leaves under each term in the spanning tree (bottom up).
  leaves <- setNames(numeric(nrow(nodes)), nodes$ID)
  for (dd in sort(unique(nodes$depth), decreasing = TRUE)) {
    at <- nodes[nodes$depth == dd, ]
    lv <- leaves[at$ID]
    lv[lv == 0] <- 1
    leaves[at$ID] <- lv
    has <- !is.na(at$parent)
    if (any(has)) {
      s <- tapply(lv[has], at$parent[has], sum)
      leaves[names(s)] <- leaves[names(s)] + s
    }
  }

  # Angular wedges (top down), proportional to leaves.
  start <- setNames(rep(NA_real_, nrow(nodes)), nodes$ID)
  width <- start
  start[root] <- 0
  width[root] <- 2 * pi
  for (dd in sort(unique(nodes$depth))[-1]) {
    at <- nodes[nodes$depth == dd, ]
    lv <- leaves[at$ID]
    offset <- ave(lv, at$parent, FUN = function(v) cumsum(v) - v)
    pw <- width[at$parent] / leaves[at$parent]
    start[at$ID] <- start[at$parent] + offset * pw
    width[at$ID] <- lv * pw
  }
  theta <- start + width / 2

  # Middle rings hold ~4000 terms each, so neighbours along a ring alternate
  # between three sub-rings (depth -0.3, 0, +0.3) to spread them out.
  nodes$theta <- unname(theta[nodes$ID])
  nodes <- nodes %>%
    group_by(depth) %>%
    mutate(radius = depth + 0.3 * ((rank(theta, ties.method = "first") %% 3) - 1) * (depth > 1)) %>%
    ungroup()

  n_genes <- lengths(term_sets[[onto]])
  terms <- nodes %>%
    mutate(
      ontology = onto,
      term = unname(AnnotationDbi::Term(ID)),
      x = radius * cos(theta),
      y = radius * sin(theta),
      n_genes = as.integer(coalesce(unname(n_genes[ID]), 0L)),
      in_cell_death = onto == "BP" & ID %in% death_terms
    ) %>%
    dplyr::select(ontology, ID, term, depth, x, y, n_genes, in_cell_death)
  edges <- edges %>%
    mutate(ontology = onto, relation = ifelse(relation == "isa", "is_a", "part_of")) %>%
    dplyr::select(ontology, child, parent, relation)
  list(terms = terms, edges = edges)
}

message("GO hierarchy layout")
layouts <- lapply(ONTOLOGIES, build_layout)
go_terms <- bind_rows(lapply(layouts, `[[`, "terms"))
go_edges <- bind_rows(lapply(layouts, `[[`, "edges"))
write_parquet(go_terms, out("go_terms.parquet"), compression = "zstd")
write_parquet(go_edges, out("go_edges.parquet"), compression = "zstd")
message(sprintf("  go_terms.parquet: %s terms (%s)", format(nrow(go_terms), big.mark = ","),
                paste(names(table(go_terms$ontology)), table(go_terms$ontology), collapse = ", ")))
message(sprintf("  go_edges.parquet: %s edges", format(nrow(go_edges), big.mark = ",")))

# -- GO enrichment: ORA and GSEA ---------------------------------------------------
suppressPackageStartupMessages(library(fgsea))
GSEA_NPROC <- 4

ora_sets <- lapply(term_sets, function(s) {
  n <- lengths(s)
  s[n >= GO_MIN_TERM & n <= GO_MAX_TERM]
})
gsea_sets <- lapply(term_sets, function(s) {
  n <- lengths(s)
  s[n >= GSEA_MIN & n <= GSEA_MAX]
})

ora_one <- function(hits, sets) {
  hits <- intersect(hits, universe)
  k <- length(hits)
  if (k < GO_MIN_HITS) return(NULL)
  ov <- lapply(sets, function(g) g[g %in% hits])
  x <- lengths(ov)
  keep <- x >= GO_MIN_HITS
  if (!any(keep)) return(NULL)
  ts <- lengths(sets)[keep]
  x <- x[keep]
  tibble(
    ID = names(x), count = as.integer(x), term_size = as.integer(ts), k = k,
    fold_enrichment = (x / k) / (ts / N),
    p = phyper(x - 1, ts, N - ts, k, lower.tail = FALSE),
    genes = vapply(ov[keep], paste, character(1), collapse = "/")
  ) %>%
    mutate(p.adjust = p.adjust(p, method = "BH")) %>%
    filter(p.adjust < KEEP_P)
}

gsea_one <- function(stats, sets) {
  set.seed(42)
  r <- suppressWarnings(fgsea::fgseaMultilevel(
    sets, stats, minSize = GSEA_MIN, maxSize = GSEA_MAX,
    BPPARAM = BiocParallel::MulticoreParam(GSEA_NPROC, progressbar = FALSE)
  ))
  r <- r[!is.na(r$padj) & r$padj < KEEP_P, ]
  tibble(
    ID = r$pathway, size = as.integer(r$size), NES = r$NES, p = r$pval, p.adjust = r$padj,
    leading_edge = vapply(r$leadingEdge, paste, character(1), collapse = "/")
  )
}

# Ranking statistic and ORA hit list for one lineage and metric.
gene_ranking <- function(lin, metric) {
  if (lin == ALL_KEY) {
    return(list(stats = setNames(pan$mean_effect, pan$gene_name),
                hits = pan$gene_name[pan$mean_effect <= DEP_CUT]))
  }
  e <- eff[eff$lineage == lin, ]
  if (metric == "specificity") {
    list(stats = setNames(e$cohen_d, e$gene_name),
         hits = e$gene_name[e$cohen_d <= GO_D_CUT & e$q < GO_Q_CUT])
  } else {
    list(stats = setNames(e$mean_effect, e$gene_name),
         hits = e$gene_name[e$mean_effect <= DEP_CUT])
  }
}

lineages <- sort(unique(eff$lineage))
jobs <- bind_rows(
  expand.grid(lineage = lineages, metric = c("specificity", "dependency"), stringsAsFactors = FALSE),
  tibble(lineage = ALL_KEY, metric = "dependency")
)

message(sprintf("GO enrichment: %d lineage x metric jobs, ontologies %s",
                nrow(jobs), paste(ONTOLOGIES, collapse = "/")))
ora_all <- list()
gsea_all <- list()
t0 <- Sys.time()
for (i in seq_len(nrow(jobs))) {
  lin <- jobs$lineage[i]
  metric <- jobs$metric[i]
  rk <- gene_ranking(lin, metric)
  for (o in ONTOLOGIES) {
    key <- paste(lin, metric, o)
    ora <- ora_one(rk$hits, ora_sets[[o]])
    if (!is.null(ora)) ora_all[[key]] <- mutate(ora, lineage = lin, metric = metric, ontology = o)
    gs <- gsea_one(rk$stats, gsea_sets[[o]])
    if (nrow(gs) > 0) gsea_all[[key]] <- mutate(gs, lineage = lin, metric = metric, ontology = o)
  }
  message(sprintf("  [%d/%d] %s / %s: %d hits, %.0f s elapsed", i, nrow(jobs), lin, metric,
                  length(rk$hits), as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}

go_ora <- bind_rows(ora_all) %>%
  dplyr::select(lineage, metric, ontology, ID, count, term_size, k, fold_enrichment, p, p.adjust, genes)
go_gsea <- bind_rows(gsea_all) %>%
  dplyr::select(lineage, metric, ontology, ID, size, NES, p, p.adjust, leading_edge)
write_parquet(go_ora, out("go_ora.parquet"), compression = "zstd")
write_parquet(go_gsea, out("go_gsea.parquet"), compression = "zstd")
message(sprintf("  go_ora.parquet: %s rows, %.1f MB", format(nrow(go_ora), big.mark = ","),
                file.size(out("go_ora.parquet")) / 1e6))
message(sprintf("  go_gsea.parquet: %s rows, %.1f MB", format(nrow(go_gsea), big.mark = ","),
                file.size(out("go_gsea.parquet")) / 1e6))

# Regression check: the old go_enrichment.parquet held the specificity / BP /
# cell-death terms with p.adjust < 0.05 (61 terms in 9 lineages on 24Q4).
old <- go_ora %>%
  filter(metric == "specificity", ontology == "BP", ID %in% death_terms, p.adjust < 0.05)
message(sprintf("  Regression: %d specificity BP cell-death terms (p.adjust < 0.05) in %d lineages",
                nrow(old), n_distinct(old$lineage)))
message("Done.")
