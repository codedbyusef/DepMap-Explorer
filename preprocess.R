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
# go_terms holds a radial layout of the whole ontology:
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
MIN_GROUP_N <- 5
HIST_COL <- "histology"
KIDNEY_LINEAGE <- "Kidney"
CC_COLS <- c("OncotreeSubtype", "PatientSubtypeFeatures", "ModelSubtypeFeatures", "CellosaurusNCItDisease")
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

PANEL_FILE <- "cell_death_panel.csv"
PANEL_EVIDENCE <- c("EXP", "IDA", "IMP", "IGI", "IEP")
PANEL_EXCLUDE <- c("VHL", "TP53", "PTEN")
PANEL_PATHWAYS <- c(
  "Intrinsic apoptosis" = "GO:0097193",
  "Extrinsic apoptosis" = "GO:0097191",
  "Anoikis" = "GO:0043276",
  "MOMP" = "GO:1902686",
  "Necroptosis" = "GO:0070266",
  "Ferroptosis" = "GO:0097707",
  "Pyroptosis" = "GO:0141201",
  "Autophagic cell death" = "GO:0048102"
)

build_panel <- function() {
  suppressPackageStartupMessages({
    library(GO.db)
    library(org.Hs.eg.db)
  })
  ce_file <- file.path(OUT_DIR, "common_essentials.parquet")
  if (!file.exists(ce_file)) {
    stop("Missing ", ce_file, ". Run `Rscript get_data.R` or `Rscript preprocess.R histology <raw_dir>` first.", call. = FALSE)
  }
  common_essentials <- read_parquet(ce_file)$gene_name
  death <- read_parquet(file.path(OUT_DIR, "go_terms.parquet")) %>%
    filter(ontology == "BP", in_cell_death) %>%
    pull(ID)
  offspring <- function(ids) unique(c(ids, unlist(AnnotationDbi::mget(ids, GOBPOFFSPRING, ifnotfound = NA), use.names = FALSE)))
  ann_all <- AnnotationDbi::select(
    org.Hs.eg.db, keys = AnnotationDbi::keys(org.Hs.eg.db, "SYMBOL"), keytype = "SYMBOL",
    columns = c("GO", "EVIDENCE", "ONTOLOGY")
  ) %>%
    filter(ONTOLOGY == "BP", EVIDENCE %in% PANEL_EVIDENCE, GO %in% death, !SYMBOL %in% PANEL_EXCLUDE) %>%
    distinct(gene_name = SYMBOL, GO, EVIDENCE)
  ann <- filter(ann_all, !gene_name %in% common_essentials)
  reg_children <- function(ids, rel) {
    ch <- AnnotationDbi::mget(ids, GOBPCHILDREN, ifnotfound = NA)
    unique(unlist(lapply(ch, function(x) x[!is.na(x) & names(x) == rel]), use.names = FALSE))
  }
  term_sets <- lapply(setNames(names(PANEL_PATHWAYS), names(PANEL_PATHWAYS)), function(pw) {
    terms <- intersect(offspring(PANEL_PATHWAYS[[pw]]), death)
    pos_kids <- reg_children(terms, "positively regulates")
    neg_kids <- reg_children(terms, "negatively regulates")
    any_kids <- c(pos_kids, neg_kids, reg_children(terms, "regulates"))
    list(
      terms = terms,
      pos = intersect(offspring(pos_kids), death),
      neg = intersect(offspring(neg_kids), death),
      core = setdiff(terms, intersect(offspring(any_kids), death))
    )
  })
  panel_for <- function(ann) {
    rows <- lapply(names(PANEL_PATHWAYS), function(pw) {
      ts <- term_sets[[pw]]
      ann %>%
        filter(GO %in% ts$terms) %>%
        group_by(gene_name, GO) %>%
        summarise(codes = list(sort(unique(EVIDENCE))), .groups = "drop") %>%
        mutate(kind = case_when(GO %in% ts$pos ~ "promotes", GO %in% ts$neg ~ "suppresses", GO %in% ts$core ~ "promotes", TRUE ~ "other")) %>%
        group_by(gene_name) %>%
        summarise(
          n_promotes = sum(kind == "promotes"), n_suppresses = sum(kind == "suppresses"),
          go_term = paste(sort(unique(GO)), collapse = ";"),
          evidence_code = paste(sort(unique(unlist(codes))), collapse = ";"),
          .groups = "drop"
        ) %>%
        mutate(
          pathway = pw,
          effect = case_when(
            n_promotes > n_suppresses ~ "promotes",
            n_suppresses > n_promotes ~ "suppresses",
            n_promotes > 0 ~ "mixed",
            TRUE ~ "regulates"
          )
        ) %>%
        dplyr::select(gene_name, pathway, effect, go_term, evidence_code, n_promotes, n_suppresses)
    })
    bind_rows(rows) %>% arrange(match(pathway, names(PANEL_PATHWAYS)), gene_name)
  }
  panel <- panel_for(ann)
  before <- panel_for(ann_all)
  meta <- AnnotationDbi::metadata(org.Hs.eg.db)
  mv <- function(n) meta$value[meta$name == n]
  header <- c(
    sprintf("# source: org.Hs.eg.db %s, direct GO BP annotations", as.character(packageVersion("org.Hs.eg.db"))),
    sprintf("# GO release: %s (%s)", mv("GOSOURCEDATE"), mv("GOSOURCEURL")),
    sprintf("# gene2go release: %s", mv("GOEGSOURCEDATE")),
    sprintf("# evidence codes: %s", paste(PANEL_EVIDENCE, collapse = ",")),
    sprintf("# terms: in_cell_death subtree of %s only", CELL_DEATH_ROOT),
    sprintf("# pathways: %s", paste(sprintf("%s=%s", names(PANEL_PATHWAYS), PANEL_PATHWAYS), collapse = ", ")),
    sprintf("# excluded genes: %s", paste(PANEL_EXCLUDE, collapse = ",")),
    sprintf("# excluded: %d common-essential genes from common_essentials.parquet", length(common_essentials)),
    "# direction: n_promotes counts distinct GO terms that are core-process or positive-regulation terms, n_suppresses counts negative-regulation terms; more promotes = promotes, more suppresses = suppresses, equal and non-zero = mixed, only undirected regulation terms = regulates"
  )
  writeLines(header, PANEL_FILE)
  suppressWarnings(write.table(panel, PANEL_FILE, sep = ",", row.names = FALSE, append = TRUE, quote = TRUE))
  screened <- unique(read_parquet(file.path(OUT_DIR, "lineage_effects.parquet"), col_select = "gene_name")$gene_name)
  removed <- before %>%
    filter(gene_name %in% common_essentials) %>%
    count(pathway, name = "common_essential_removed")
  counts <- panel %>%
    mutate(screened = gene_name %in% screened) %>%
    group_by(pathway) %>%
    summarise(
      genes = n(), screened = sum(screened),
      promotes = sum(screened & effect == "promotes"),
      suppresses = sum(screened & effect == "suppresses"),
      mixed = sum(screened & effect == "mixed"),
      regulates = sum(screened & effect == "regulates"),
      .groups = "drop"
    ) %>%
    left_join(removed, by = "pathway") %>%
    mutate(common_essential_removed = coalesce(common_essential_removed, 0L)) %>%
    arrange(match(pathway, names(PANEL_PATHWAYS)))
  message(sprintf("%s: %d rows, %d genes", PANEL_FILE, nrow(panel), n_distinct(panel$gene_name)))
  print(as.data.frame(counts))
  if (any(counts$screened < 10)) message("WARNING: a pathway has fewer than 10 screened genes")
}

if ("panel" %in% ARGS) {
  build_panel()
  quit(save = "no")
}

GO_ONLY <- "go" %in% ARGS
EFFECTS_ONLY <- "effects" %in% ARGS
HIST_ONLY <- "histology" %in% ARGS
RAW_DIR <- setdiff(ARGS, c("go", "effects", "histology"))[1]
if (!GO_ONLY && !EFFECTS_ONLY && (is.na(RAW_DIR) || !dir.exists(RAW_DIR))) {
  stop("Usage: Rscript preprocess.R <raw_dir>   (or: Rscript preprocess.R effects | go | panel | histology <raw_dir>)", call. = FALSE)
}
RUN_RAW <- !GO_ONLY && !EFFECTS_ONLY && !HIST_ONLY
RUN_LINEAGE <- !GO_ONLY && !HIST_ONLY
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

histology_labels <- function(model_csv, crispr_ids) {
  hdr <- names(data.table::fread(model_csv, nrows = 0))
  cc_cols <- intersect(CC_COLS, hdr)
  m <- data.table::fread(model_csv, select = c("ModelID", "OncotreeLineage", "OncotreePrimaryDisease", cc_cols))
  m <- as_tibble(m)
  clear_cell <- Reduce(`|`, lapply(cc_cols, function(col) {
    grepl("clear[ _]cell", m[[col]], ignore.case = TRUE)
  }))
  other_kidney <- m$OncotreeLineage == KIDNEY_LINEAGE &
    !m$OncotreePrimaryDisease %in% c("Rhabdoid Cancer", "Wilms' Tumor", "Non-Cancerous")
  m %>%
    transmute(
      depmap_id = ModelID,
      histology = case_when(
        !depmap_id %in% crispr_ids ~ NA_character_,
        OncotreePrimaryDisease == "Non-Cancerous" ~ NA_character_,
        other_kidney & clear_cell ~ "Kidney ccRCC",
        other_kidney ~ "Kidney non-ccRCC",
        TRUE ~ OncotreePrimaryDisease
      )
    ) %>%
    distinct(depmap_id, .keep_all = TRUE)
}

add_histology <- function(meta) {
  ids <- open_dataset(out("crispr.parquet")) %>% select(depmap_id) %>% distinct() %>% collect() %>% pull(depmap_id)
  lab <- histology_labels(raw("Model.csv"), ids)
  meta %>%
    select(-any_of(HIST_COL)) %>%
    left_join(lab, by = "depmap_id")
}

write_common_essentials <- function() {
  f <- file.path(RAW_DIR, "CRISPRInferredCommonEssentials.csv")
  if (!file.exists(f)) {
    message("  CRISPRInferredCommonEssentials.csv not found, skipping common_essentials.parquet")
    return(invisible(NULL))
  }
  ce <- data.table::fread(f, header = TRUE)
  genes <- sort(unique(sub(" \\(.*$", "", trimws(ce[[1]]))))
  write_parquet(tibble(gene_name = genes), out("common_essentials.parquet"), compression = "zstd")
  message(sprintf("  common_essentials.parquet: %d genes", length(genes)))
}

if (RUN_RAW) {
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
  meta <- add_histology(meta)
  write_parquet(meta, out("meta.parquet"), compression = "zstd")
  message(sprintf("  meta.parquet: %d rows", nrow(meta)))
  write_common_essentials()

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

if (HIST_ONLY) {
  message("Histology labels")
  meta <- read_parquet(out("meta.parquet"))
  meta <- add_histology(meta)
  write_parquet(meta, out("meta.parquet"), compression = "zstd")
  write_common_essentials()
}

# -- Gene scores and group vs rest effect sizes ----------------------------------
# data.table keeps the ~20M-row CRISPR table well inside the memory cap.
group_effects <- function(d, key) {
  d <- d[key, on = "depmap_id", nomatch = NULL]
  totals <- d[, .(n_all = .N, s_all = sum(dependency), ss_all = sum(dependency^2)), by = gene_name]
  by_grp <- d[, .(n_lineage = .N, s1 = sum(dependency), ss1 = sum(dependency^2),
                  median_effect = median(dependency),
                  frac_dependent = mean(dependency <= DEP_CUT)),
              by = .(gene_name, grp)]
  rm(d)
  invisible(gc())
  as_tibble(by_grp) %>%
    filter(n_lineage >= MIN_GROUP_N) %>%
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
    group_by(grp) %>%
    mutate(q = p.adjust(p, method = "BH")) %>%
    ungroup() %>%
    select(gene_name, grp, n_lineage, n_other, cohen_d, p, q,
           mean_effect, median_effect, frac_dependent) %>%
    arrange(grp, gene_name)
}

meta_cols <- names(read_parquet(out("meta.parquet"), as_data_frame = FALSE))
HAS_HIST <- HIST_COL %in% meta_cols
RUN_HIST <- !GO_ONLY && HAS_HIST

if (RUN_LINEAGE || RUN_HIST) {
  message("Gene scores and group effect sizes")
  meta_all <- data.table::as.data.table(
    read_parquet(out("meta.parquet"), col_select = c("depmap_id", "lineage", if (HAS_HIST) HIST_COL))
  )
  d <- data.table::as.data.table(read_parquet(out("crispr.parquet")))

  if (RUN_LINEAGE) {
    pan <- d[, .(n = .N, mean_effect = mean(dependency), median_effect = median(dependency),
                 frac_dependent = mean(dependency <= DEP_CUT)), by = gene_name]
    pan <- arrange(as_tibble(pan), gene_name)
    write_parquet(pan, out("pan_effects.parquet"), compression = "zstd")
    message(sprintf("  pan_effects.parquet: %s rows", format(nrow(pan), big.mark = ",")))

    key <- meta_all[!is.na(lineage), .(depmap_id, grp = lineage)]
    eff <- group_effects(d, key) %>% rename(lineage = grp)
    write_parquet(eff, out("lineage_effects.parquet"), compression = "zstd")
    message(sprintf("  lineage_effects.parquet: %s rows", format(nrow(eff), big.mark = ",")))

    message("Kidney spot check (Cohen's d, q, mean score):")
    print(as.data.frame(
      eff %>% filter(lineage == "Kidney", gene_name %in% c("VHL", "TP53", "MCL1", "PTEN", "GPX4", "BCL2L1")) %>%
        mutate(cohen_d = round(cohen_d, 2), q = signif(q, 2), mean_effect = round(mean_effect, 2)) %>%
        select(gene_name, n_lineage, n_other, cohen_d, q, mean_effect)
    ))
  }

  if (RUN_HIST) {
    key <- meta_all[!is.na(get(HIST_COL)), .(depmap_id, grp = get(HIST_COL))]
    heff <- group_effects(d, key) %>% rename(histology = grp)
    write_parquet(heff, out("histology_effects.parquet"), compression = "zstd")
    message(sprintf("  histology_effects.parquet: %s rows", format(nrow(heff), big.mark = ",")))
    counts <- key[, .N, by = grp][order(grp)]
    message("Histology group sizes (lines with CRISPR data):")
    print(as.data.frame(counts), row.names = FALSE)
  }
  rm(d)
  invisible(gc())
}
if (!RUN_LINEAGE) {
  eff <- read_parquet(out("lineage_effects.parquet"))
  pan <- read_parquet(out("pan_effects.parquet"))
}
if (file.exists(out("histology_effects.parquet"))) {
  heff <- read_parquet(out("histology_effects.parquet"))
} else {
  heff <- NULL
}

# -- GO annotation, hierarchy and layout -----------------------------------------
universe <- sort(unique(eff$gene_name))
N <- length(universe)
if (HIST_ONLY) {
  message("GO annotation from gene_go.parquet")
  go_map <- read_parquet(out("gene_go.parquet"))
} else {
  message("GO annotation (BP + CC)")
  suppressPackageStartupMessages({
    library(org.Hs.eg.db)  # masks dplyr::select; use dplyr::select below
    library(GO.db)
  })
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
}

# Genes per term, by ontology (all sizes; filtered per method below).
term_sets <- lapply(setNames(ONTOLOGIES, ONTOLOGIES), function(o) {
  m <- go_map[go_map$ontology == o, ]
  split(m$gene_name, m$ID)
})
if (!HIST_ONLY) death_terms <- c(CELL_DEATH_ROOT, GOBPOFFSPRING[[CELL_DEATH_ROOT]])

in_death <- function(x, onto) onto == "BP" & x %in% death_terms

if (!HIST_ONLY) {
  # Radial layout of one ontology. See the header for the method.
  build_layout <- function(onto) {
    pmap <- as.list(if (onto == "BP") GOBPPARENTS else GOCCPARENTS)
    edges <- tibble(
      child = rep(names(pmap), lengths(pmap)),
      parent = unlist(pmap, use.names = FALSE),
      relation = unlist(lapply(pmap, names), use.names = FALSE)
    ) %>%
      filter(
        parent != "all",
        relation %in% c("isa", "part of") |
          (relation %in% c("regulates", "positively regulates", "negatively regulates") &
             in_death(child, onto) & in_death(parent, onto))
      ) %>%
      distinct()
    lay <- edges %>%
      group_by(child) %>%
      filter(!(in_death(child, onto) & child != CELL_DEATH_ROOT & any(in_death(parent, onto)) & !in_death(parent, onto))) %>%
      ungroup()
    root <- GO_ROOTS[[onto]]

    # Longest path from the root, by relaxation (values only grow; stops on a DAG).
    ids <- unique(c(root, lay$child, lay$parent))
    depth <- setNames(rep(NA_integer_, length(ids)), ids)
    depth[root] <- 0L
    iter <- 0L
    repeat {
      iter <- iter + 1L
      if (iter > 500L) stop("Layout depth did not converge: the edge set has a cycle", call. = FALSE)
      pd <- depth[lay$parent] + 1L
      ok <- !is.na(pd)
      nd <- tapply(pd[ok], lay$child[ok], max)
      cur <- depth[names(nd)]
      upd <- is.na(cur) | nd > cur
      if (!any(upd)) break
      depth[names(nd)[upd]] <- as.integer(nd[upd])
    }
    depth <- depth[!is.na(depth)]
    edges <- filter(edges, child %in% names(depth), parent %in% names(depth))

    # Spanning tree: one parent at depth - 1 per term (is_a preferred).
    span <- lay %>%
      filter(child %in% names(depth), parent %in% names(depth)) %>%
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
      mutate(ontology = onto, relation = ifelse(relation == "isa", "is_a", gsub(" ", "_", relation))) %>%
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
}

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

# Ranking statistic and ORA hit list for one group and metric.
gene_ranking <- function(tab, grp, metric) {
  if (grp == ALL_KEY) {
    return(list(stats = setNames(pan$mean_effect, pan$gene_name),
                hits = pan$gene_name[pan$mean_effect <= DEP_CUT]))
  }
  e <- tab[tab$group == grp, ]
  if (metric == "specificity") {
    list(stats = setNames(e$cohen_d, e$gene_name),
         hits = e$gene_name[e$cohen_d <= GO_D_CUT & e$q < GO_Q_CUT])
  } else {
    list(stats = setNames(e$mean_effect, e$gene_name),
         hits = e$gene_name[e$mean_effect <= DEP_CUT])
  }
}

run_go <- function(tab, with_all) {
  groups <- sort(unique(tab$group))
  jobs <- expand.grid(group = groups, metric = c("specificity", "dependency"), stringsAsFactors = FALSE)
  if (with_all) jobs <- bind_rows(jobs, tibble(group = ALL_KEY, metric = "dependency"))
  message(sprintf("GO enrichment: %d group x metric jobs, ontologies %s",
                  nrow(jobs), paste(ONTOLOGIES, collapse = "/")))
  ora_all <- list()
  gsea_all <- list()
  t0 <- Sys.time()
  for (i in seq_len(nrow(jobs))) {
    grp <- jobs$group[i]
    metric <- jobs$metric[i]
    rk <- gene_ranking(tab, grp, metric)
    for (o in ONTOLOGIES) {
      key <- paste(grp, metric, o)
      ora <- ora_one(rk$hits, ora_sets[[o]])
      if (!is.null(ora)) ora_all[[key]] <- mutate(ora, group = grp, metric = metric, ontology = o)
      gs <- gsea_one(rk$stats, gsea_sets[[o]])
      if (nrow(gs) > 0) gsea_all[[key]] <- mutate(gs, group = grp, metric = metric, ontology = o)
    }
    message(sprintf("  [%d/%d] %s / %s: %d hits, %.0f s elapsed", i, nrow(jobs), grp, metric,
                    length(rk$hits), as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  }
  list(
    ora = bind_rows(ora_all) %>%
      dplyr::select(group, metric, ontology, ID, count, term_size, k, fold_enrichment, p, p.adjust, genes),
    gsea = bind_rows(gsea_all) %>%
      dplyr::select(group, metric, ontology, ID, size, NES, p, p.adjust, leading_edge)
  )
}

write_go <- function(res, col, suffix) {
  ora_file <- paste0("go_ora", suffix, ".parquet")
  gsea_file <- paste0("go_gsea", suffix, ".parquet")
  go_ora <- dplyr::rename(res$ora, !!col := group)
  go_gsea <- dplyr::rename(res$gsea, !!col := group)
  write_parquet(go_ora, out(ora_file), compression = "zstd")
  write_parquet(go_gsea, out(gsea_file), compression = "zstd")
  message(sprintf("  %s: %s rows, %.1f MB", ora_file, format(nrow(go_ora), big.mark = ","),
                  file.size(out(ora_file)) / 1e6))
  message(sprintf("  %s: %s rows, %.1f MB", gsea_file, format(nrow(go_gsea), big.mark = ","),
                  file.size(out(gsea_file)) / 1e6))
  go_ora
}

if (!HIST_ONLY) {
  res <- run_go(dplyr::rename(eff, group = lineage), with_all = TRUE)
  go_ora <- write_go(res, "lineage", "")
  old <- go_ora %>%
    filter(metric == "specificity", ontology == "BP", ID %in% death_terms, p.adjust < 0.05)
  message(sprintf("  Regression: %d specificity BP cell-death terms (p.adjust < 0.05) in %d lineages",
                  nrow(old), n_distinct(old$lineage)))
}
if (!is.null(heff)) {
  res <- run_go(dplyr::rename(heff, group = histology), with_all = FALSE)
  invisible(write_go(res, "histology", "_histology"))
}
message("Done.")
