# =============================================================================
# DepMap Explorer
#
# Project context
# ---------------
# This app explores DepMap CRISPR gene dependency data to identify cancer cell
# lines that depend on death regulators. The focus is on separating death
# suppressors (BCL2L1, GPX4, MCL1), whose loss makes cells die, from death
# executioners (CASP3, BAX, MLKL), which drive apoptosis when active.
#
# "Altered" means a mutation call is present OR log2 copy number is at or below
# DepMap's loss threshold (0.731).
#
# Data: preprocess.R converts the DepMap 24Q4 CSV files to Parquet files in data/ once.
# The app reads them lazily with arrow and never touches the raw files
# at runtime. See data/README.md.
#
# Gene effect convention: CRISPR scores are DepMap Chronos gene effects.
# Below -0.5 = essential (dependency). Above 0 = growth benefit.
# Cohen's d is computed as (altered - WT) / pooled SD, so a positive d means
# WT lines are more dependent (lower scores) than altered lines.
#
# Gene ranking ("Rank genes by" in the sidebar): either the dependency score
# (mean CRISPR effect in the cohort) or cancer-type specificity (Cohen's d of
# the lineage vs all other lineages, negative = lineage more dependent). The
# GO Hierarchy tab reads ORA and GSEA results precomputed for both rankings,
# GO BP and CC (see preprocess.R). No Bioconductor package is needed at runtime.
# =============================================================================

library(shiny)
library(bslib)
library(dplyr)
library(ggplot2)
library(DT)
library(shinycssloaders)
library(effsize)
library(arrow)

ALL_CANCER <- "__all__"
DEFAULT_CANCER <- "Kidney"
DEFAULT_GENE <- "BCL2L1"
GROUPINGS <- c("Lineage" = "lineage", "Histology" = "histology")
DEFAULT_GROUPING <- "lineage"
MIN_GROUP_N <- 5
LOW_POWER_N <- 15
OTHER_TEXT <- c(lineage = "other lineages", histology = "other histology groups")
ESSENTIAL_CUT <- -0.5
FRAC_GROUP_COL <- sprintf("Fraction of group lines with score below %s", ESSENTIAL_CUT)
FRAC_OTHER_COL <- sprintf("Fraction of other lines with score below %s", ESSENTIAL_CUT)
AGG_CACHE <- new.env()
# DepMap's discretized copy-number calls (log2(CN ratio + 1) scale, diploid ~ 1):
# heterozygous loss is (0.521, 0.731], deep deletion is <= 0.521. Any loss call
# is therefore <= 0.7311832. Source: DepMap forum, "Defining deep deletions and
# amplifications" and "Classifying copy number alterations".
CN_LOSS_CUT <- 0.7311832
# Colours. Deep blue and sky are sampled from the Moffitt logo; the rest are
# neutrals plus amber and red where a chart needs a second meaning. The matching
# interface colours are in www/app.css.
COL_ACCENT <- "#005B9E"
COL_SKY <- "#5EB0D9"
COL_ESSENTIAL <- COL_ACCENT
COL_NEUTRAL <- "#9a9aa0"
COL_GROWTH <- "#c9780f"
COL_BG <- "#ffffff"
COL_FG <- "#171717"
COL_FG2 <- "#525252"
COL_GRID <- "#ececee"
COL_VIOLIN <- "#e8f1f8"
COL_CELL_DEATH <- "#c9780f"

DATA_DIR <- "data"

# How genes are ranked in the Gene Rankings, Dependency Plot and GO Hierarchy
# tabs. Lower is "more" in both: a more negative mean CRISPR score means a
# stronger dependency, a more negative Cohen's d means the lineage depends on
# the gene more than other lineages do. Specificity needs a single lineage.
RANK_CHOICES <- c(
  "Dependency score (mean CRISPR effect)" = "dependency",
  "Cancer-type specificity (d, group − others)" = "specificity"
)
DEFAULT_RANK <- "dependency"
MSG_SPECIFICITY_ALL <- paste(
  "Cancer-type specificity compares one group against all others.",
  "Choose a cancer type in the sidebar, or rank by dependency score."
)

GO_ONTOLOGIES <- c("Biological Process" = "BP", "Cellular Component" = "CC")
CELL_DEATH_ROOT <- "GO:0008219"

LABEL_NO_ANNOTATION <- "Not in cell-death panel (no annotation)"
LABEL_COMMON_ESSENTIAL <- "Not in cell-death panel (common essential)"

EFFECT_COLOURS <- c(
  "promotes" = "#c0392f",
  "suppresses" = COL_ACCENT,
  "regulates" = "#2a8c82",
  "mixed" = "#c9780f",
  setNames("#9a9aa0", LABEL_NO_ANNOTATION),
  setNames("#4a4a50", LABEL_COMMON_ESSENTIAL)
)
PANEL_EFFECTS <- c("promotes", "suppresses", "mixed", "regulates")
PANEL_FILE <- "cell_death_panel.csv"
PANEL <- read.csv(PANEL_FILE, comment.char = "#", stringsAsFactors = FALSE)
PANEL_INFO <- sub("^# ", "", grep("^#", readLines(PANEL_FILE, n = 20), value = TRUE))
PATHWAYS <- unique(PANEL$pathway)
PATHWAY_ABBR <- c(
  "Intrinsic apoptosis" = "intr", "Extrinsic apoptosis" = "extr", "Anoikis" = "anoik",
  "MOMP" = "MOMP", "Necroptosis" = "necr", "Ferroptosis" = "ferr",
  "Pyroptosis" = "pyro", "Autophagic cell death" = "autoph"
)
CANONICAL_GENES <- c("BAX", "BAK1", "CASP8", "FADD", "CFLAR", "RIPK1", "RIPK3", "MLKL", "AIFM2", "SLC7A11", "GSDMD")
PATHWAY_LOW_N <- 8
DEFAULT_TOP_N <- 10

panel_top_genes <- function(panel, pathways, effects, scores, n) {
  genes <- unique(panel$gene_name[panel$pathway %in% pathways & panel$effect %in% effects])
  p <- scores[scores$gene_name %in% genes, ]
  p <- p[order(is.na(p$q), p$q, p$score), ]
  head(p$gene_name, n)
}

pathway_screened_counts <- function(panel, genes) {
  vapply(unique(panel$pathway), function(p) sum(unique(panel$gene_name[panel$pathway == p]) %in% genes), integer(1))
}

split_canonical <- function(genes, available) {
  list(keep = genes[genes %in% available], dropped = genes[!genes %in% available])
}

wrap_text <- function(x, width = 95) {
  if (is.null(x)) return(NULL)
  paste(unlist(lapply(strsplit(x, "\n", fixed = TRUE)[[1]], strwrap, width = width)), collapse = "\n")
}

unannotated_label <- function(genes, common_essentials) {
  ifelse(genes %in% common_essentials, LABEL_COMMON_ESSENTIAL, LABEL_NO_ANNOTATION)
}

panel_gene_info <- function(panel, genes, pathways, common_essentials = character()) {
  bind_rows(lapply(genes, function(g) {
    rows <- panel[panel$gene_name == g, ]
    if (any(rows$pathway %in% pathways)) rows <- rows[rows$pathway %in% pathways, ]
    eff <- unique(rows$effect)
    abbr <- PATHWAY_ABBR[rows$pathway]
    abbr[is.na(abbr)] <- rows$pathway[is.na(abbr)]
    tibble(
      gene_name = g,
      effect = if (length(eff) == 0) unannotated_label(g, common_essentials) else if (length(eff) == 1) eff else "mixed",
      pathways = paste(abbr, collapse = ", ")
    )
  }))
}

panel_annotation <- function(panel, genes) {
  collapsed <- panel[panel$gene_name %in% genes, ] %>%
    group_by(gene_name) %>%
    summarise(Pathway = paste(pathway, collapse = ", "), Direction = paste(effect, collapse = ", "), .groups = "drop")
  out <- left_join(tibble(gene_name = genes), collapsed, by = "gene_name")
  out$Pathway[is.na(out$Pathway)] <- ""
  out$Direction[is.na(out$Direction)] <- ""
  out
}

Q_FILTER_CUT <- 0.05

filter_ranking <- function(df, panel_only, panel_genes, dep_only, cut, excl_ce, common_essentials,
                           neg_d = FALSE, q_only = FALSE, all_types = FALSE) {
  removed <- c(panel = NA_integer_, dependency = NA_integer_, d = NA_integer_, q = NA_integer_, essential = NA_integer_)
  step <- function(df, name, keep) {
    removed[[name]] <<- sum(!keep)
    df[keep, ]
  }
  if (panel_only) df <- step(df, "panel", df$gene_name %in% panel_genes)
  if (dep_only) df <- step(df, "dependency", !is.na(df$mean_effect) & df$mean_effect < cut)
  if (neg_d && !all_types) df <- step(df, "d", !is.na(df$cohen_d) & df$cohen_d < 0)
  if (q_only && !all_types) df <- step(df, "q", !is.na(df$q) & df$q < Q_FILTER_CUT)
  if (excl_ce) df <- step(df, "essential", !df$gene_name %in% common_essentials)
  attr(df, "removed") <- removed
  df
}

filter_removed_text <- function(removed) {
  labels <- c(panel = "panel only", dependency = "dependency requirement", d = "d below 0",
              q = "q below 0.05", essential = "common-essential exclusion")
  on <- !is.na(removed)
  if (!any(on)) return("No filters are on.")
  paste0("Rows removed, in the order applied: ",
         paste(sprintf("%s %s", labels[names(removed)[on]], format(removed[on], big.mark = ",", trim = TRUE)), collapse = "; "), ".")
}

score_aggregate <- function(x, cut) {
  x %>%
    group_by(gene_name) %>%
    summarise(n = n(), n_below = sum(as.integer(dependency < cut)), total = sum(dependency)) %>%
    collect()
}

group_vs_other_stats <- function(all_agg, grp_agg) {
  m <- left_join(grp_agg, all_agg, by = "gene_name", suffix = c("_g", "_a"))
  n_o <- m$n_a - m$n_g
  has_other <- n_o > 0
  tibble(
    gene_name = m$gene_name,
    frac_group = m$n_below_g / m$n_g,
    frac_other = ifelse(has_other, (m$n_below_a - m$n_below_g) / n_o, NA_real_),
    mean_diff = m$total_g / m$n_g - ifelse(has_other, (m$total_a - m$total_g) / n_o, NA_real_)
  )
}

PATHWAY_EFFECTS <- c("promotes", "suppresses")
PATHWAY_BOOT_B <- 200

panel_scores <- function(crispr, panel) {
  sets <- distinct(panel[panel$effect %in% PATHWAY_EFFECTS, c("gene_name", "pathway", "effect")])
  raw <- crispr %>%
    filter(gene_name %in% !!unique(sets$gene_name)) %>%
    select(depmap_id, gene_name, dependency) %>%
    collect()
  inner_join(raw, sets, by = "gene_name", relationship = "many-to-many") %>%
    group_by(depmap_id, pathway, effect) %>%
    summarise(score = mean(dependency), n_genes = n(), .groups = "drop")
}

group_vs_others_d <- function(x, grp, levels) {
  f <- factor(grp, levels)
  n <- length(x)
  ng <- tabulate(f, length(levels))
  sg <- vapply(split(x, f), sum, numeric(1))
  s2g <- vapply(split(x^2, f), sum, numeric(1))
  no <- n - ng
  m1 <- sg / ng
  m2 <- (sum(x) - sg) / no
  v1 <- (s2g - ng * m1^2) / (ng - 1)
  v2 <- ((sum(x^2) - s2g) - no * m2^2) / (no - 1)
  (m1 - m2) / sqrt(((ng - 1) * v1 + (no - 1) * v2) / (n - 2))
}

pathway_rank_boot <- function(scores, groups, B = PATHWAY_BOOT_B, seed = 1, min_n = MIN_GROUP_N, level = 0.95) {
  scores$group <- unname(groups[scores$depmap_id])
  scores <- scores[!is.na(scores$group), ]
  alpha <- (1 - level) / 2
  set.seed(seed)
  sets <- split(scores, list(scores$pathway, scores$effect), drop = TRUE)
  bind_rows(lapply(sets, function(s) {
    n_by <- table(s$group)
    s <- s[s$group %in% names(n_by)[n_by >= min_n], ]
    lv <- sort(unique(s$group))
    if (length(lv) < 2) return(NULL)
    d_obs <- group_vs_others_d(s$score, s$group, lv)
    idx_by <- split(seq_len(nrow(s)), factor(s$group, lv))
    ranks <- matrix(NA_real_, length(lv), B)
    dmat <- matrix(NA_real_, length(lv), B)
    for (b in seq_len(B)) {
      idx <- unlist(lapply(idx_by, function(i) i[sample.int(length(i), replace = TRUE)]), use.names = FALSE)
      d <- group_vs_others_d(s$score[idx], s$group[idx], lv)
      dmat[, b] <- d
      ranks[, b] <- rank(d, ties.method = "average", na.last = "keep")
    }
    q <- function(m, p) apply(m, 1, quantile, probs = p, na.rm = TRUE, names = FALSE)
    tibble(
      group = lv, pathway = s$pathway[1], effect = s$effect[1],
      n_lines = as.integer(tabulate(factor(s$group, lv), length(lv))),
      n_genes = max(s$n_genes),
      mean_score = unname(vapply(split(s$score, factor(s$group, lv)), mean, numeric(1))),
      d = unname(d_obs), d_lo = q(dmat, alpha), d_hi = q(dmat, 1 - alpha),
      rank_lo = q(ranks, alpha), rank_med = q(ranks, 0.5), rank_hi = q(ranks, 1 - alpha)
    )
  }))
}

pathway_loo <- function(raw, groups, group, min_n = MIN_GROUP_N) {
  raw$group <- unname(groups[raw$depmap_id])
  raw <- raw[!is.na(raw$group), ]
  lines <- sort(unique(raw$depmap_id))
  genes <- sort(unique(raw$gene_name))
  X <- matrix(NA_real_, length(lines), length(genes), dimnames = list(lines, genes))
  X[cbind(match(raw$depmap_id, lines), match(raw$gene_name, genes))] <- raw$dependency
  grp <- unname(groups[lines])
  have <- !is.na(X)
  S <- rowSums(X, na.rm = TRUE)
  N <- rowSums(have)
  kept_of <- function(keep) {
    n_by <- table(grp[keep])
    names(n_by)[n_by >= min_n]
  }
  d_of <- function(score, keep) {
    keep <- keep & is.finite(score)
    kept <- kept_of(keep)
    if (!(group %in% kept) || length(kept) < 2) return(NA_real_)
    use <- keep & grp %in% kept
    unname(group_vs_others_d(score[use], grp[use], sort(kept))[group])
  }
  d_all <- d_of(S / N, N > 0)
  kept_all <- kept_of(N > 0)
  per_gene <- lapply(seq_along(genes), function(j) {
    xj <- X[, j]
    hj <- have[, j]
    Nj <- N - hj
    Sj <- S - ifelse(hj, xj, 0)
    use <- hj & grp %in% kept_all
    in_g <- use & grp == group
    in_o <- use & grp != group
    d_gene <- if (sum(in_g) >= 2 && sum(in_o) >= 2) {
      unname(group_vs_others_d(xj[use], grp[use], sort(kept_all))[group])
    } else {
      NA_real_
    }
    tibble(
      gene_name = genes[j], mean_group = mean(xj[in_g]), mean_other = mean(xj[in_o]),
      d_gene = d_gene, d_without = d_of(Sj / Nj, Nj > 0)
    )
  })
  list(d_all = d_all, genes = mutate(bind_rows(per_gene), change = d_without - d_all))
}

loo_flag <- function(d_all, d_without, genes, frac = 0.5) {
  if (!is.finite(d_all)) return(character())
  ok <- is.finite(d_without)
  big <- ok & abs(d_without - d_all) > frac * abs(d_all)
  flip <- ok & sign(d_without) * sign(d_all) < 0
  genes[big | flip]
}

path_height <- function(n, per = 22, base = 170, lo = 480, hi = 1800) min(hi, max(lo, base + per * n))

format_rank <- function(med, lo, hi) sprintf("%s (%s–%s)", round(med, 1), round(lo, 1), round(hi, 1))

pretty_label <- function(x) tools::toTitleCase(gsub("_", " ", x))

format_p <- function(p) formatC(p, format = "e", digits = 1)

Q_TEST_LABEL <- "Welch t-test, group vs all others, Benjamini-Hochberg across all screened genes (precomputed)"
P_ALT_LABEL <- "Wilcoxon rank-sum p (altered vs WT, unadjusted)"

# -- GO tree -------------------------------------------------------------------
# GO is a graph: most terms have several parents. The hierarchy tab draws it as a
# radial dendrogram, which needs exactly one parent per term.

# The one parent each term hangs under. This must stay the rule that build_layout()
# in preprocess.R uses to set the angles (parent one ring up, is_a first, then
# lowest ID; cell-death terms stay under cell-death parents), or the lines cross.
go_spanning_tree <- function(terms, edges) {
  i <- match(edges$child, terms$ID)
  j <- match(edges$parent, terms$ID)
  death <- terms$in_cell_death
  keep <- terms$depth[j] == terms$depth[i] - 1L &
    (!death[i] | death[j] | edges$child == CELL_DEATH_ROOT)
  edges[keep, ] %>%
    arrange(child, relation != "is_a", parent) %>%
    distinct(child, .keep_all = TRUE)
}

# Put every term exactly on its ring. Data files up to data-24Q4-v3 shift
# neighbours by 0.3 of a ring, which makes tree lines cross.
go_on_rings <- function(terms) {
  theta <- atan2(terms$y, terms$x)
  mutate(terms, x = depth * cos(theta), y = depth * sin(theta))
}

# The tree below `root` as Newick text (every branch has length 1, one ring).
go_newick <- function(terms, tree, root) {
  kids <- split(tree$child, tree$parent)
  label <- setNames(paste0("'", gsub("'", "''", paste(terms$ID, terms$term)), "'"), terms$ID)
  node <- function(id) {
    k <- kids[[id]]
    paste0(if (length(k)) paste0("(", paste0(vapply(k, node, ""), ":1", collapse = ","), ")"), label[[id]])
  }
  paste0(node(root), ";")
}

# The same tree as nested JSON (id, name, n_genes, children), as d3.hierarchy reads it.
go_tree_json <- function(terms, tree, root) {
  kids <- split(tree$child, tree$parent)
  ix <- setNames(seq_len(nrow(terms)), terms$ID)
  node <- function(id) {
    i <- ix[[id]]
    out <- list(id = id, name = terms$term[i], n_genes = terms$n_genes[i])
    if (length(kids[[id]])) out$children <- lapply(kids[[id]], node)
    out
  }
  as.character(jsonlite::toJSON(node(root), auto_unbox = TRUE))
}

# Open the preprocessed Parquet files. The big tables (crispr, copy number,
# mutations) stay on disk and are filtered through arrow per gene; the small
# ones are read into memory once when the app starts and shared by all sessions.
open_data <- function(dir = DATA_DIR) {
  path <- function(f) {
    p <- file.path(dir, f)
    if (!file.exists(p)) {
      stop("Missing ", p, ". Run `Rscript get_data.R` to download the data files, or `Rscript preprocess.R` to build them.", call. = FALSE)
    }
    p
  }
  read_group <- function(file, col) read_parquet(path(file)) %>% rename(group = all_of(col))
  meta <- read_parquet(path("meta.parquet"))
  has_hist <- "histology" %in% names(meta) &&
    all(file.exists(file.path(dir, c("histology_effects.parquet", "go_ora_histology.parquet", "go_gsea_histology.parquet"))))
  groupings <- if (has_hist) c("lineage", "histology") else "lineage"
  effects_by <- setNames(lapply(groupings, function(g) read_group(paste0(g, "_effects.parquet"), g)), groupings)
  ora_by <- setNames(lapply(groupings, function(g) {
    read_group(if (g == "lineage") "go_ora.parquet" else paste0("go_ora_", g, ".parquet"), g)
  }), groupings)
  gsea_by <- setNames(lapply(groupings, function(g) {
    read_group(if (g == "lineage") "go_gsea.parquet" else paste0("go_gsea_", g, ".parquet"), g)
  }), groupings)
  crispr <- open_dataset(path("crispr.parquet"))
  with_data <- crispr %>% select(depmap_id) %>% distinct() %>% collect() %>% pull(depmap_id)
  group_n <- setNames(lapply(groupings, function(g) {
    v <- meta[[g]][meta$depmap_id %in% with_data]
    table(v[!is.na(v)])
  }), groupings)
  ce_file <- file.path(dir, "common_essentials.parquet")
  common_essentials <- if (file.exists(ce_file)) read_parquet(ce_file)$gene_name else NULL
  # Coordinates rounded to 3 decimals: plenty for the screen, and it roughly
  # halves the graph payload sent to the browser.
  go_terms <- read_parquet(path("go_terms.parquet")) %>% go_on_rings() %>% mutate(x = round(x, 3), y = round(y, 3))
  go_terms <- split(go_terms, go_terms$ontology)
  go_edges <- read_parquet(path("go_edges.parquet"))
  go_edges <- split(go_edges, go_edges$ontology)
  list(
    crispr = crispr,
    panel_scores = panel_scores(crispr, PANEL),
    cn = open_dataset(path("copy_number.parquet")),
    mut = open_dataset(path("mutations.parquet")),
    gene_go = open_dataset(path("gene_go.parquet")),
    meta = meta,
    effects = effects_by,
    pan = read_parquet(path("pan_effects.parquet")),
    go_ora = ora_by,
    go_gsea = gsea_by,
    group_n = group_n,
    common_essentials = common_essentials,
    # Per-ontology hierarchy, split once so each session reuses it.
    go_terms = go_terms,
    go_edges = go_edges,
    go_tree = Map(go_spanning_tree, go_terms, go_edges[names(go_terms)]),
    genes = sort(unique(effects_by$lineage$gene_name))
  )
}

DATA <- open_data()
GROUP_CHOICES <- GROUPINGS[GROUPINGS %in% names(DATA$effects)]
PATHWAY_SCREENED <- pathway_screened_counts(PANEL, DATA$genes)
PATHWAY_LOW_POWER <- names(PATHWAY_SCREENED)[PATHWAY_SCREENED < PATHWAY_LOW_N]
PATHWAY_CHOICES <- setNames(
  PATHWAYS,
  ifelse(PATHWAYS %in% PATHWAY_LOW_POWER,
         sprintf("%s (low power: %d screened genes)", PATHWAYS, PATHWAY_SCREENED[PATHWAYS]), PATHWAYS)
)

group_label <- function(x, grouping) if (grouping == "lineage") pretty_label(x) else x

theme_academic <- function() {
  theme_minimal(base_size = 13) +
    theme(
      plot.background = element_rect(fill = COL_BG, colour = NA),
      panel.background = element_rect(fill = COL_BG, colour = NA),
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      panel.grid.major.y = element_line(colour = COL_GRID),
      text = element_text(colour = COL_FG),
      axis.text = element_text(colour = COL_FG2),
      plot.title.position = "plot",
      plot.title = element_text(size = 16, margin = margin(b = 4)),
      plot.subtitle = element_text(colour = COL_FG2),
      plot.caption = element_text(colour = COL_FG2, hjust = 0, size = 10),
      plot.caption.position = "plot",
      legend.background = element_rect(fill = COL_BG, colour = NA),
      legend.key = element_rect(fill = COL_BG, colour = NA)
    )
}

# The essential cutoff, drawn the same way on every plot of CRISPR scores.
cutoff_line <- function(axis = c("y", "x")) {
  axis <- match.arg(axis)
  text <- sprintf("Essential cutoff \u2212%s", abs(ESSENTIAL_CUT))
  if (axis == "y") {
    list(
      geom_hline(yintercept = ESSENTIAL_CUT, linetype = "dashed", colour = COL_ACCENT, linewidth = 0.5),
      annotate("text", x = Inf, y = ESSENTIAL_CUT, label = text, hjust = 1, vjust = -0.6, colour = COL_ACCENT, size = 3.4)
    )
  } else {
    list(
      geom_vline(xintercept = ESSENTIAL_CUT, linetype = "dashed", colour = COL_ACCENT, linewidth = 0.5),
      annotate("text", x = ESSENTIAL_CUT, y = Inf, label = text, vjust = -0.6, colour = COL_ACCENT, size = 3.4),
      coord_cartesian(clip = "off")
    )
  }
}

# Pick a position for each GO map label so that no two overlap at the default
# zoom. Labels come in priority order; one that fits nowhere is left out (its
# point keeps the hover text). `per_px` is data units per screen pixel.
place_labels <- function(x, y, text, per_px, char_px = 6.4, height_px = 17, side_px = 14) {
  boxes <- matrix(numeric(), 0, 4)
  pos <- rep(NA_character_, length(x))
  for (i in seq_along(x)) {
    w <- nchar(text[i]) * char_px * per_px
    h <- height_px * per_px
    o <- side_px * per_px
    try_boxes <- list(
      "top center" = c(x[i] - w / 2, x[i] + w / 2, y[i], y[i] + h),
      "bottom center" = c(x[i] - w / 2, x[i] + w / 2, y[i] - h, y[i]),
      "middle right" = c(x[i] + o, x[i] + o + w, y[i] - h / 2, y[i] + h / 2),
      "middle left" = c(x[i] - o - w, x[i] - o, y[i] - h / 2, y[i] + h / 2)
    )
    for (p in names(try_boxes)) {
      b <- try_boxes[[p]]
      if (!any(boxes[, 1] < b[2] & boxes[, 2] > b[1] & boxes[, 3] < b[4] & boxes[, 4] > b[3])) {
        pos[i] <- p
        boxes <- rbind(boxes, b)
        break
      }
    }
  }
  pos
}

# Two-group comparison of WT vs altered lines. Returns NULL when either group
# has fewer than two lines, since neither test is meaningful then.
compare_groups <- function(df) {
  wt <- df$dependency[df$group == "WT"]
  alt <- df$dependency[df$group == "Altered"]
  if (length(wt) < 2 || length(alt) < 2) return(NULL)
  list(
    n_wt = length(wt),
    n_alt = length(alt),
    p = suppressWarnings(wilcox.test(alt, wt)$p.value),
    d = effsize::cohen.d(alt, wt)$estimate
  )
}

lookup_effects <- function(effects, group, genes) {
  tab <- effects[effects$group == group & effects$gene_name %in% genes,
                 c("gene_name", "n_lineage", "n_other", "cohen_d", "p", "q", "mean_effect")]
  out <- left_join(tibble(gene_name = unique(genes)), tab, by = "gene_name")
  out$tested <- !is.na(out$q)
  out
}

group_stats <- function(df, label) {
  x <- df$dependency
  if (length(x) == 0) {
    return(tibble(Group = label, n = 0L, Median = NA_real_, Mean = NA_real_, Min = NA_real_, Max = NA_real_))
  }
  tibble(
    Group = label,
    n = length(x),
    Median = round(median(x), 3),
    Mean = round(mean(x), 3),
    Min = round(min(x), 3),
    Max = round(max(x), 3)
  )
}

# -----------------------------------------------------------------------------
# UI
# -----------------------------------------------------------------------------

app_theme <- bs_theme(
  version = 5,
  bg = COL_BG,
  fg = COL_FG,
  primary = COL_ACCENT,
  secondary = COL_FG2,
  warning = "#8a5200",
  base_font = bslib::font_collection("IBM Plex Sans", "Helvetica Neue", "Arial", "sans-serif"),
  heading_font = bslib::font_collection("IBM Plex Sans", "Helvetica Neue", "Arial", "sans-serif")
)

spin <- function(x) withSpinner(x, color = COL_ACCENT)

# Method notes, closed by default so results come first.
method_note <- function(...) {
  tags$details(class = "method", tags$summary("How this is calculated"), tags$p(...))
}

ui <- page_sidebar(
  title = tags$div(class = "app-title", "DepMap Explorer", tags$span("DepMap Public 24Q4")),
  window_title = "DepMap Explorer",
  theme = app_theme,
  fillable = FALSE,
  sidebar = sidebar(
    width = 280,
    tags$div(
      class = "side-group",
      selectInput("group_by", "Group by", choices = GROUP_CHOICES, selected = DEFAULT_GROUPING),
      selectInput(
        "cancer", "Group",
        choices = c("Loading..." = ""),
        selected = ""
      ),
      uiOutput("group_note")
    ),
    tags$div(
      class = "side-group",
      selectizeInput(
        "gene", "Gene",
        choices = NULL,
        selected = DEFAULT_GENE,
        options = list(
          placeholder = "Type to search gene symbol",
          openOnFocus = FALSE,
          maxOptions = 50
        )
      ),
      checkboxInput("overlay", "Split by WT vs Altered", value = TRUE)
    ),
    tags$div(
      class = "side-group",
      radioButtons("rank_by", "Rank genes by", choices = RANK_CHOICES, selected = DEFAULT_RANK)
    ),
    actionButton("reset", "Reset to defaults", class = "btn-sm btn-outline-secondary w-100")
  ),
  tags$head(tags$link(rel = "stylesheet", href = "app.css")),
  navset_card_underline(
    id = "tabs",

    nav_panel(
      "Dependency Plot",
      tags$div(
        class = "controls",
        checkboxGroupInput("dep_pathways", "Pathways", choices = PATHWAY_CHOICES, selected = PATHWAYS, inline = TRUE),
        tags$div(
          class = "controls-split",
          checkboxGroupInput(
            "dep_effect", "Effect on cell death (from GO positive / negative regulation terms)",
            choices = PANEL_EFFECTS, selected = PANEL_EFFECTS, inline = TRUE
          ),
          sliderInput("dep_top_n", "Genes shown (lowest q first)", min = 5, max = 100,
                      value = DEFAULT_TOP_N, step = 5, ticks = FALSE)
        ),
        tags$div(
          class = "controls-genes",
          selectizeInput(
            "dep_genes", "Genes on the plot",
            choices = NULL, multiple = TRUE, width = "100%",
            options = list(placeholder = "Type to add any gene", maxOptions = 50)
          ),
          actionButton("dep_canonical", "Canonical cell-death genes", class = "btn-sm btn-outline-secondary")
        )
      ),
      spin(plotOutput("dep_plot", height = "auto")),
      tags$div(class = "actions", downloadButton("dl_dep_png", "Download PNG", class = "btn-sm")),
      method_note(
        "The panel holds genes with experimental GO annotations (EXP, IDA, IMP, IGI, IEP) to the cell death pathways above.",
        "Changing the pathways, effects, number of genes or group reselects the panel genes with the lowest q (the highest mean effect rank with All Cancer Types) and keeps any extra genes you added.",
        paste0("q-values: ", Q_TEST_LABEL, ", the same values as Gene Rankings. The sidebar's \"Rank genes by\""),
        "switches between Cohen's d, group − others (specificity) and the mean CRISPR score (dependency).",
        "Genes marked not tested are absent from the precomputed table for this group.",
        paste0("Panel ", paste(PANEL_INFO[1:4], collapse = "; "), ".")
      )
    ),

    nav_panel(
      "Pathway Dependency",
      tags$div(class = "controls", selectInput("path_pathway", "Pathway", choices = PATHWAY_CHOICES, selected = PATHWAYS[1])),
      spin(plotOutput("path_plot", height = "auto")),
      tags$div(class = "actions", downloadButton("dl_path_png", "Download PNG", class = "btn-sm")),
      method_note(
        "Baseline dependency per group: for each cell line the mean CRISPR score of this pathway's",
        "experimentally annotated panel genes, split into death-promoting and death-suppressing genes.",
        "Each group is compared against all others (Cohen's d, group − others; negative = group more dependent).",
        "Rank 1 is the most dependent group; bars show the 95% interval.",
        sprintf("Ranks come from %d bootstrap resamples of the cell lines within each group (95%% percentile interval).", PATHWAY_BOOT_B),
        sprintf("Pathways with fewer than %d screened panel genes are marked low power.", PATHWAY_LOW_N)
      ),
      tags$div(class = "actions", downloadButton("dl_path_csv", "Download CSV (all pathways)", class = "btn-sm")),
      spin(DTOutput("path_table")),
      tags$h5(class = "mt-4", "Per-gene breakdown for the selected group"),
      radioButtons("path_effect", "Direction", choices = PATHWAY_EFFECTS, selected = PATHWAY_EFFECTS[1], inline = TRUE),
      spin(DTOutput("path_gene_table")),
      method_note(
        "One row per screened gene of the selected pathway and direction. The pathway score is the mean CRISPR score of the",
        "pathway's genes per cell line; \"Pathway d without this gene\" recomputes the same Cohen's d (group − others) after",
        "dropping that gene. Sorted by the size of that change, largest first.",
        uiOutput("path_loo_flag", inline = TRUE)
      )
    ),

    nav_panel(
      "Distribution",
      spin(plotOutput("dist_plot", height = "480px")),
      conditionalPanel(
        condition = "input.gene && input.gene !== ''",
        tags$div(
          class = "actions",
          downloadButton("dl_png", "Download PNG", class = "btn-sm"),
          downloadButton("dl_csv", "Download cell line CSV", class = "btn-sm")
        )
      ),
      layout_columns(
        col_widths = c(6, 6),
        class = "mt-2",
        tags$div(
          tags$h6("Summary statistics"),
          spin(tableOutput("stats_table")),
          uiOutput("stats_text")
        ),
        spin(uiOutput("gene_summary"))
      ),
      method_note(
        paste0("A line counts as altered if it has a mutation call, or a log2 copy number <= ", CN_LOSS_CUT, "."),
        "Scores below −0.5 are essential, above 0 a growth benefit.",
        paste0(P_ALT_LABEL, "; Cohen's d is altered − WT, so a positive d means WT lines are more dependent."),
        "The strongest-dependency list covers groups with at least 3 cell lines."
      )
    ),

    nav_panel(
      "Gene Rankings",
      tags$div(
        class = "controls",
        tags$div(
          class = "rank-filters",
          checkboxInput("rank_panel_only", "Cell-death panel genes only", value = FALSE),
          checkboxInput("rank_dep_only", sprintf("Only genes the group depends on (mean below %s)", ESSENTIAL_CUT), value = TRUE),
          checkboxInput("rank_excl_ce", "Exclude common-essential genes", value = TRUE),
          conditionalPanel(
            condition = sprintf("input.cancer !== '%s'", ALL_CANCER),
            checkboxInput("rank_neg_d", "Only genes more dependent in this group (Cohen's d below 0)", value = TRUE)
          ),
          conditionalPanel(
            condition = sprintf("input.cancer !== '%s'", ALL_CANCER),
            checkboxInput("rank_q_only", sprintf("Only genes with q below %s", Q_FILTER_CUT), value = FALSE)
          )
        ),
        sliderInput("rank_label_n", "Label the top genes", min = 0, max = 50, value = 15, step = 5, ticks = FALSE)
      ),
      spin(plotOutput("rank_plot", height = "420px")),
      tags$div(
        class = "actions",
        downloadButton("dl_rank_png", "Download PNG", class = "btn-sm"),
        downloadButton("dl_rank_csv", "Download CSV", class = "btn-sm")
      ),
      spin(DTOutput("rank_table")),
      method_note(
        "Every screened gene in the selected group, most dependent first. Click a table row to make it the selected gene.",
        paste0("q: ", Q_TEST_LABEL, "."),
        textOutput("rank_removed", inline = TRUE)
      ),
      tags$div(
        tags$h6("Group-mean downloads"),
        tags$div(
          class = "actions",
          downloadButton("dl_group_mean", "Group mean CRISPR scores (all groups)", class = "btn-sm"),
          downloadButton("dl_group_diff", "Group minus other groups (all groups)", class = "btn-sm")
        ),
        if (!is.null(DATA$common_essentials)) {
          tags$div(
            class = "mt-2",
            checkboxInput("excl_ce", "Exclude common-essential genes from these two files", value = FALSE)
          )
        }
      )
    ),

    nav_panel(
      "GO Hierarchy",
      layout_columns(
        col_widths = c(3, 9),
        tags$div(
          class = "side-controls",
          radioButtons("go_onto", "Ontology", choices = GO_ONTOLOGIES, selected = "BP"),
          radioButtons(
            "go_method", "Enrichment test",
            choices = c("Over-representation (Fisher's exact)" = "ora", "GSEA (fgsea)" = "gsea"),
            selected = "ora"
          ),
          conditionalPanel(
            condition = "input.go_method === 'gsea'",
            radioButtons(
              "go_dir", "GSEA direction",
              choices = c("Toward dependent genes (NES < 0)" = "neg",
                          "Toward non-dependent genes (NES > 0)" = "pos",
                          "Both" = "both"),
              selected = "neg"
            )
          ),
          selectInput("go_p", "Adjusted p cutoff", choices = c(0.001, 0.01, 0.05, 0.1, 0.25), selected = 0.05),
          selectInput(
            "go_order", "Rank terms by",
            choices = c("Adjusted p-value" = "p", "Effect (fold enrichment or |NES|)" = "effect",
                        "Number of genes" = "hits")
          ),
          sliderInput("go_max", "Maximum highlighted terms", min = 10, max = 500, value = 100, step = 10, ticks = FALSE),
          conditionalPanel(
            condition = "input.go_onto === 'BP'",
            checkboxInput("go_death", "Only cell-death subtree (GO:0008219)", value = TRUE)
          ),
          checkboxInput("go_gene", "Mark terms annotated to the selected gene", value = FALSE),
          textInput("go_search", "Find a term (name or GO ID)", placeholder = "e.g. apoptotic or GO:0006915"),
          checkboxInput("go_paths", "Draw paths to the root", value = FALSE),
          checkboxInput("go_labels", "Label the top 20 terms where they fit", value = TRUE)
        ),
        tags$div(
          uiOutput("go_summary"),
          navset_underline(
            id = "go_view",
            nav_panel(
              "Hierarchy",
              spin(plotly::plotlyOutput("go_graph", height = "720px")),
              tags$p(
                class = "small text-muted mt-2 mb-1",
                "Scroll to zoom, drag to pan, click a point for details."
              ),
              tags$div(
                class = "actions my-3",
                downloadButton("dl_go_newick", "Download tree (Newick)", class = "btn-sm"),
                downloadButton("dl_go_json", "Download tree (JSON)", class = "btn-sm")
              ),
              method_note(
                textOutput("go_test", inline = TRUE),
                "The whole ontology (is_a and part_of, plus regulates edges inside the cell-death subtree) laid out",
                "radially: the root is in the centre and each ring is one level deeper. Grey points are all GO terms.",
                "Many GO terms have several parents. To draw a tree, each term hangs under one of them, on the ring just inside",
                "(is_a before other relations, then the lowest GO ID). Click a term to see all its parents.",
                "The cell-death subtree, including its \"regulation of ...\" terms, is tinted amber and kept in one wedge.",
                "Coloured points are the enriched terms for the current settings, sized by gene count, with an amber ring if they sit under cell death.",
                "With GSEA they run from blue (toward dependent genes) to amber (toward non-dependent genes).",
                "Labels that would overlap at the default zoom are left out; hover a point to read its name.",
                "Paths to the root are off by default; tick the box on the left to draw them.",
                "The tree downloads hold the cell-death subtree when \"Only cell-death subtree\" is ticked, otherwise the whole ontology."
              )
            ),
            nav_panel(
              "Enrichment table",
              tags$div(class = "actions my-3", downloadButton("dl_go_csv", "Download CSV", class = "btn-sm")),
              spin(DTOutput("go_table"))
            )
          ),
          uiOutput("go_term_detail")
        )
      )
    )
  )
)

# -----------------------------------------------------------------------------
# Server
# -----------------------------------------------------------------------------

server <- function(input, output, session) {

  # Fill the dropdown and gene search once the data is available.
  observe({
    genes <- DATA$genes
    updateSelectizeInput(session, "gene", choices = genes, selected = DEFAULT_GENE, server = FALSE)
  })

  gcol <- reactive(req(input$group_by))

  observeEvent(input$group_by, {
    g <- input$group_by
    n <- DATA$group_n[[g]]
    groups <- sort(names(n))
    labels <- sprintf(
      "%s (n = %d%s)", group_label(groups, g), as.integer(n[groups]),
      ifelse(n[groups] < MIN_GROUP_N, ", too few", "")
    )
    cur <- isolate(input$cancer)
    updateSelectInput(
      session, "cancer",
      choices = c(setNames(ALL_CANCER, "All Cancer Types"), setNames(groups, labels)),
      selected = if (!is.null(cur) && cur %in% c(ALL_CANCER, groups)) cur else if (DEFAULT_CANCER %in% groups) DEFAULT_CANCER else ALL_CANCER
    )
  })

  output$group_note <- renderUI({
    cancer <- input$cancer
    if (is.null(cancer) || cancer %in% c("", ALL_CANCER)) return(NULL)
    n <- DATA$group_n[[gcol()]][cancer]
    if (is.na(n) || n >= LOW_POWER_N) return(NULL)
    tags$p(
      class = "small text-warning",
      sprintf("Only %d cell lines in this group: results are low-powered.", n),
      if (n < MIN_GROUP_N) sprintf("Groups under %d lines are left out of rankings and enrichment.", MIN_GROUP_N)
    )
  })

  ce_genes <- reactive(if (isTRUE(input$excl_ce)) DATA$common_essentials else character())

  # One row per cell line with CRISPR data for the selected gene, joined with
  # metadata, copy number and mutation status. Depends only on the gene, so
  # changing the cancer type does not recompute it.
  gene_frame <- reactive({
    d <- DATA
    gene <- req(input$gene)

    # Each filter runs inside arrow, so only this gene's rows are read from disk.
    cn <- d$cn %>%
      filter(gene_name == !!gene) %>%
      select(depmap_id, log_copy_number) %>%
      collect() %>%
      distinct(depmap_id, .keep_all = TRUE)

    mut_ids <- d$mut %>%
      filter(gene_name == !!gene) %>%
      select(depmap_id) %>%
      collect() %>%
      pull(depmap_id) %>%
      unique()

    d$crispr %>%
      filter(gene_name == !!gene) %>%
      select(depmap_id, gene_name, dependency) %>%
      collect() %>%
      left_join(d$meta, by = "depmap_id") %>%
      left_join(cn, by = "depmap_id") %>%
      mutate(
        mutated = depmap_id %in% mut_ids,
        cn_loss = !is.na(log_copy_number) & log_copy_number <= CN_LOSS_CUT,
        altered = mutated | cn_loss,
        group = if_else(altered, "Altered", "WT"),
        status = case_when(
          mutated & cn_loss ~ "Mutated + CN loss",
          mutated ~ "Mutated",
          cn_loss ~ "CN loss",
          TRUE ~ "WT"
        )
      )
  })

  # Gene data restricted to the selected cancer type.
  cohort <- reactive({
    df <- gene_frame()
    cancer <- req(input$cancer)
    if (cancer != ALL_CANCER) {
      col <- gcol()
      df <- df[!is.na(df[[col]]) & df[[col]] == cancer, ]
    }
    df
  })

  cohort_label <- reactive({
    if (input$cancer == ALL_CANCER) "All Cancer Types" else group_label(input$cancer, gcol())
  })

  # -- Tab 1: distribution -----------------------------------------------------

  dist_plot <- reactive({
    df <- cohort()
    gene <- input$gene
    validate(need(nrow(df) > 0, "No cell lines with CRISPR data for this gene and cancer type."))

    df <- df %>%
      mutate(band = case_when(
        dependency < ESSENTIAL_CUT ~ "Essential (< −0.5)",
        dependency > 0 ~ "Growth benefit (> 0)",
        TRUE ~ "Neutral"
      ))

    band_colours <- setNames(
      c(COL_ESSENTIAL, COL_NEUTRAL, COL_GROWTH),
      c("Essential (< −0.5)", "Neutral", "Growth benefit (> 0)")
    )

    if (input$overlay) {
      df$group <- factor(df$group, levels = c("WT", "Altered"))
      cmp <- compare_groups(df)
      subtitle <- if (is.null(cmp)) {
        NULL
      } else {
        sprintf("p = %s, Cohen's d = %.2f", format_p(cmp$p), cmp$d)
      }

      p <- ggplot(df, aes(x = group, y = dependency)) +
        geom_violin(fill = COL_VIOLIN, colour = NA, trim = TRUE, width = 0.7) +
        geom_jitter(aes(colour = band, shape = group), width = 0.15, size = 2, alpha = 0.85) +
        scale_shape_discrete(guide = "none") +
        labs(x = NULL)
    } else {
      df$cancer_label <- cohort_label()
      subtitle <- NULL
      p <- ggplot(df, aes(x = cancer_label, y = dependency)) +
        geom_violin(fill = COL_VIOLIN, colour = NA, trim = TRUE, width = 0.7) +
        geom_jitter(aes(colour = band), width = 0.15, size = 1.9, alpha = 0.85) +
        labs(x = NULL)
    }

    p +
      geom_hline(yintercept = 0, colour = COL_NEUTRAL) +
      cutoff_line("y") +
      scale_colour_manual(values = band_colours, name = NULL) +
      labs(
        title = paste(gene, "CRISPR gene effect in", cohort_label()),
        subtitle = wrap_text(subtitle),
        y = "Gene effect score"
      ) +
      theme_academic() +
      theme(legend.position = "bottom")
  })

  output$dist_plot <- renderPlot({
    dist_plot()
  }, bg = COL_BG)

  output$dl_png <- downloadHandler(
    filename = function() paste0(input$gene, "_", input$cancer, "_distribution.png"),
    content = function(file) {
      ggsave(file, plot = dist_plot(), width = 9, height = 6, dpi = 200, bg = COL_BG)
    }
  )

  table_df <- reactive({
    cohort() %>%
      transmute(
        `Cell Line Name` = cell_line_name,
        `Cancer Type` = primary_disease,
        `CRISPR Gene Effect` = round(dependency, 3),
        `Mutation Status` = status,
        `Copy Number (log2)` = round(log_copy_number, 2),
        Lineage = lineage,
        Histology = histology
      ) %>%
      arrange(`CRISPR Gene Effect`)
  })

  output$dl_csv <- downloadHandler(
    filename = function() paste0(input$gene, "_", input$cancer, "_cell_lines.csv"),
    content = function(file) {
      write.csv(table_df(), file, row.names = FALSE)
    }
  )

  # -- Tab 3: summary statistics -----------------------------------------------

  output$stats_table <- renderTable({
    df <- cohort()
    validate(need(nrow(df) > 0, "No cell lines with CRISPR data for this gene and cancer type."))

    if (input$overlay) {
      bind_rows(
        group_stats(df, "All lines"),
        group_stats(filter(df, group == "WT"), "WT"),
        group_stats(filter(df, group == "Altered"), "Altered")
      )
    } else {
      group_stats(df, "All lines")
    }
  }, striped = TRUE, digits = 3)

  output$stats_text <- renderUI({
    df <- cohort()
    if (!input$overlay || nrow(df) == 0) return(NULL)

    cmp <- compare_groups(df)
    if (is.null(cmp)) {
      return(tags$p(class = "mt-3", "Not enough WT or altered lines for a statistical comparison."))
    }

    tags$dl(
      class = "facts mt-3",
      tags$dt("Wilcoxon p"), tags$dd(format_p(cmp$p)),
      tags$dt("Cohen's d (altered − WT)"), tags$dd(sprintf("%.2f", cmp$d)),
      tags$dt("WT lines"), tags$dd(cmp$n_wt),
      tags$dt("Altered lines"), tags$dd(cmp$n_alt)
    )
  })

  # -- Tab 4: gene summary -----------------------------------------------------

  output$gene_summary <- renderUI({
    df <- gene_frame()
    validate(need(nrow(df) > 0, "No CRISPR data for this gene."))

    n <- nrow(df)
    pct_essential <- mean(df$dependency < ESSENTIAL_CUT) * 100
    pct_growth <- mean(df$dependency > 0) * 100

    grouping <- gcol()
    top <- df %>%
      filter(!is.na(.data[[grouping]])) %>%
      group_by(group = .data[[grouping]]) %>%
      summarise(n = n(), median = median(dependency), .groups = "drop") %>%
      filter(n >= 3) %>%
      arrange(median) %>%
      slice_head(n = 5)

    tags$div(
      class = "panel",
      tags$h5(paste(input$gene, "across all cell lines")),
      tags$dl(
        class = "facts",
        tags$dt("Cell lines with data"), tags$dd(format(n, big.mark = ",")),
        tags$dt("Essential (score < −0.5)"), tags$dd(sprintf("%.1f%%", pct_essential)),
        tags$dt("Growth benefit (score > 0)"), tags$dd(sprintf("%.1f%%", pct_growth))
      ),
      tags$h6("Strongest median dependency by cancer type (top 5)"),
      tags$dl(
        class = "facts",
        lapply(seq_len(nrow(top)), function(i) {
          tagList(
            tags$dt(sprintf("%s (n = %d)", group_label(top$group[i], grouping), top$n[i])),
            tags$dd(sprintf("%.2f", top$median[i]))
          )
        })
      )
    )
  })

  # -- Gene rankings -------------------------------------------------------------

  # Every gene in the cohort with its dependency score and (per lineage) its
  # specificity, ordered by the sidebar's ranking. Lower ranks first in both.
  ranking_df <- reactive({
    cancer <- req(input$cancer)
    metric <- req(input$rank_by)
    if (cancer == ALL_CANCER) {
      validate(need(metric == "dependency", MSG_SPECIFICITY_ALL))
      df <- DATA$pan %>%
        transmute(gene_name, n, mean_effect, median_effect, frac_dependent,
                  cohen_d = NA_real_, q = NA_real_)
    } else {
      df <- DATA$effects[[gcol()]] %>%
        filter(group == cancer) %>%
        transmute(gene_name, n = n_lineage, mean_effect, median_effect, frac_dependent, cohen_d, q)
    }
    validate(need(nrow(df) > 0, "No genes for this group (groups need at least 5 cell lines)."))
    df <- filter_ranking(df, isTRUE(input$rank_panel_only), PANEL$gene_name, isTRUE(input$rank_dep_only),
                         ESSENTIAL_CUT, isTRUE(input$rank_excl_ce), DATA$common_essentials,
                         neg_d = isTRUE(input$rank_neg_d), q_only = isTRUE(input$rank_q_only),
                         all_types = cancer == ALL_CANCER)
    removed <- attr(df, "removed")
    validate(need(nrow(df) > 0, "No genes pass the current filters."))
    df$score <- if (metric == "dependency") df$mean_effect else df$cohen_d
    df <- df %>% arrange(score) %>% mutate(rank = row_number())
    attr(df, "removed") <- removed
    df
  })

  output$rank_removed <- renderText(filter_removed_text(attr(ranking_df(), "removed")))

  split_stats <- reactive({
    cancer <- req(input$cancer)
    grouping <- gcol()
    all_ids <- if (cancer == ALL_CANCER) DATA$meta$depmap_id else DATA$meta$depmap_id[!is.na(DATA$meta[[grouping]])]
    key <- if (cancer == ALL_CANCER) "all" else grouping
    if (is.null(AGG_CACHE[[key]])) {
      AGG_CACHE[[key]] <- score_aggregate(filter(DATA$crispr, depmap_id %in% !!all_ids), ESSENTIAL_CUT)
    }
    all_agg <- AGG_CACHE[[key]]
    if (cancer == ALL_CANCER) return(group_vs_other_stats(all_agg, all_agg))
    grp_ids <- DATA$meta$depmap_id[!is.na(DATA$meta[[grouping]]) & DATA$meta[[grouping]] == cancer]
    group_vs_other_stats(all_agg, score_aggregate(filter(DATA$crispr, depmap_id %in% !!grp_ids), ESSENTIAL_CUT))
  })

  rank_table_df <- reactive({
    df <- ranking_df()
    ann <- panel_annotation(PANEL, df$gene_name)
    sp <- split_stats()[match(df$gene_name, split_stats()$gene_name), ]
    out <- tibble(
      Rank = df$rank,
      Gene = df$gene_name,
      Pathway = ann$Pathway,
      Direction = ann$Direction,
      `Common essential` = ifelse(df$gene_name %in% DATA$common_essentials, "yes", "no"),
      `Mean effect` = round(df$mean_effect, 3),
      `Median effect` = round(df$median_effect, 3),
      `% lines dependent` = round(100 * df$frac_dependent, 1),
      !!FRAC_GROUP_COL := round(sp$frac_group, 3),
      !!FRAC_OTHER_COL := round(sp$frac_other, 3),
      `Mean effect, group minus others` = round(sp$mean_diff, 3),
      `Cohen's d (group − others; negative = group more dependent)` = round(df$cohen_d, 3),
      `q (Welch, BH)` = signif(df$q, 3),
      `Cell lines` = df$n
    )
    if (input$cancer == ALL_CANCER) {
      out <- select(out, -starts_with("Cohen's d"), -`q (Welch, BH)`, -all_of(FRAC_OTHER_COL), -`Mean effect, group minus others`)
    }
    out
  })

  rank_plot <- reactive({
    df <- ranking_df()
    metric <- input$rank_by
    top <- head(df, input$rank_label_n)
    sel <- df[df$gene_name %in% input$gene, ]
    y_lab <- if (metric == "dependency") "Mean CRISPR gene effect" else paste("Cohen's d, group −", OTHER_TEXT[[gcol()]], "(negative = group more dependent)")
    p <- ggplot(df, aes(x = rank, y = score)) +
      geom_hline(yintercept = 0, colour = COL_NEUTRAL) +
      (if (metric == "dependency") cutoff_line("y")) +
      geom_point(colour = COL_NEUTRAL, size = 0.8, alpha = 0.7) +
      geom_point(data = top, colour = COL_SKY, size = 2.2)
    if (nrow(top) > 0) {
      p <- p + geom_text(data = top, aes(label = gene_name), colour = COL_FG, size = 3.2,
                         hjust = -0.15, vjust = 1.1, check_overlap = TRUE)
    }
    if (nrow(sel) > 0) {
      p <- p +
        geom_point(data = sel, colour = COL_ACCENT, size = 3.5) +
        geom_label(data = sel, aes(label = sprintf("%s (#%d)", gene_name, rank)),
                   fill = COL_BG, colour = COL_ACCENT, size = 3.5, vjust = -0.6)
    }
    p +
      scale_x_continuous(labels = scales::label_comma()) +
      labs(
        title = paste("Gene ranking:", cohort_label()),
        subtitle = sprintf("%s genes, ranked by %s",
                           format(nrow(df), big.mark = ","), sub("^(.)", "\\L\\1", names(RANK_CHOICES)[RANK_CHOICES == metric], perl = TRUE)),
        x = "Rank", y = y_lab
      ) +
      theme_academic()
  })

  output$rank_plot <- renderPlot(rank_plot(), bg = COL_BG)

  output$dl_rank_png <- downloadHandler(
    filename = function() paste0(input$cancer, "_gene_ranking_", input$rank_by, ".png"),
    content = function(file) ggsave(file, plot = rank_plot(), width = 10, height = 5, dpi = 200, bg = COL_BG)
  )

  output$rank_table <- renderDT({
    datatable(
      rank_table_df(),
      rownames = FALSE,
      selection = "single",
      filter = "top",
      options = list(pageLength = 15, scrollX = TRUE)
    )
  })

  # Clicking a row selects that gene in the sidebar. Row indices refer to the
  # unsorted data, so they hold under DT's sorting and filtering.
  observeEvent(input$rank_table_rows_selected, {
    g <- rank_table_df()$Gene[input$rank_table_rows_selected]
    if (length(g) == 1) updateSelectizeInput(session, "gene", selected = g)
  })

  output$dl_rank_csv <- downloadHandler(
    filename = function() paste0(input$cancer, "_gene_ranking_", input$rank_by, ".csv"),
    content = function(file) write.csv(rank_table_df(), file, row.names = FALSE)
  )

  group_means_long <- reactive({
    grouping <- gcol()
    DATA$effects[[grouping]] %>%
      filter(!gene_name %in% ce_genes()) %>%
      transmute(Gene = gene_name, Mean_CRISPR_score = mean_effect,
                Cancer_type = group_label(group, grouping))
  })

  output$dl_group_mean <- downloadHandler(
    filename = function() paste0("gene_mean_effect_by_", gcol(), ".csv"),
    content = function(file) write.csv(group_means_long(), file, row.names = FALSE)
  )

  output$dl_group_diff <- downloadHandler(
    filename = function() paste0("gene_mean_effect_minus_other_", gcol(), "s.csv"),
    content = function(file) {
      out <- group_means_long() %>%
        group_by(Gene) %>%
        mutate(k = n(), Mean_CRISPR_score = Mean_CRISPR_score - (sum(Mean_CRISPR_score) - Mean_CRISPR_score) / (k - 1)) %>%
        filter(k > 1) %>%
        ungroup() %>%
        select(Gene, Mean_CRISPR_score, Cancer_type)
      write.csv(out, file, row.names = FALSE)
    }
  )

  # -- Dependency plot (cell death panel, lineage vs all others) ----------------

  observe({
    updateSelectizeInput(session, "dep_genes", choices = DATA$genes, server = FALSE)
  })

  rank_scores <- reactive({
    cancer <- req(input$cancer)
    metric <- req(input$rank_by)
    if (cancer == ALL_CANCER) {
      if (metric != "dependency") return(tibble(gene_name = character(), q = numeric(), score = numeric()))
      return(transmute(DATA$pan, gene_name, q = NA_real_, score = mean_effect))
    }
    tab <- DATA$effects[[gcol()]]
    tab <- tab[tab$group == cancer, ]
    tibble(gene_name = tab$gene_name, q = tab$q, score = if (metric == "dependency") tab$mean_effect else tab$cohen_d)
  })

  observeEvent(input$dep_canonical, {
    r <- split_canonical(CANONICAL_GENES, DATA$genes)
    updateSelectizeInput(session, "dep_genes", selected = r$keep)
    showNotification(
      if (length(r$dropped) == 0) {
        sprintf("Selected %d canonical cell-death genes.", length(r$keep))
      } else {
        sprintf("Selected %d canonical cell-death genes. Not in the data, dropped: %s.", length(r$keep), paste(r$dropped, collapse = ", "))
      },
      type = if (length(r$dropped) == 0) "message" else "warning"
    )
  })

  observeEvent(list(input$dep_pathways, input$dep_effect, input$dep_top_n, rank_scores()), ignoreNULL = FALSE, {
    extra <- setdiff(isolate(input$dep_genes), PANEL$gene_name)
    top <- panel_top_genes(PANEL, input$dep_pathways, input$dep_effect, rank_scores(),
                           if (is.null(input$dep_top_n)) DEFAULT_TOP_N else input$dep_top_n)
    updateSelectizeInput(session, "dep_genes", selected = c(top, extra))
  })

  panel_effects <- reactive({
    cancer <- req(input$cancer)
    metric <- req(input$rank_by)
    all_types <- cancer == ALL_CANCER
    if (all_types) validate(need(metric == "dependency", MSG_SPECIFICITY_ALL))
    genes <- req(input$dep_genes)
    pc <- DATA$crispr %>%
      filter(gene_name %in% !!genes) %>%
      select(depmap_id, gene_name, dependency) %>%
      collect() %>%
      left_join(select(DATA$meta, depmap_id, group = all_of(gcol())), by = "depmap_id")
    if (all_types) {
      df <- pc %>%
        group_by(gene_name) %>%
        summarise(n_lineage = n(), n_other = 0L, mean_lineage = mean(dependency),
                  mean_other = NA_real_, .groups = "drop") %>%
        mutate(cohen_d = NA_real_, q = NA_real_, tested = FALSE)
    } else {
      df <- pc %>%
        filter(!is.na(group)) %>%
        group_by(gene_name) %>%
        summarise(n_lineage = sum(group == cancer), n_other = sum(group != cancer),
                  mean_lineage = mean(dependency[group == cancer]),
                  mean_other = mean(dependency[group != cancer]), .groups = "drop") %>%
        filter(n_lineage > 0)
      validate(need(nrow(df) > 0, "No cell lines with CRISPR data for these genes in this group."))
      df <- left_join(df, select(lookup_effects(DATA$effects[[gcol()]], cancer, df$gene_name),
                                 gene_name, cohen_d, q, tested), by = "gene_name")
      if (metric == "specificity") {
        validate(need(any(df$tested), "No precomputed test for this group (groups need at least 5 cell lines)."))
      }
    }
    left_join(df, panel_gene_info(PANEL, df$gene_name, input$dep_pathways, DATA$common_essentials), by = "gene_name")
  })

  dep_plot <- reactive({
    df <- panel_effects()
    by_dependency <- input$rank_by == "dependency"
    all_types <- input$cancer == ALL_CANCER
    df$value <- if (by_dependency) df$mean_lineage else df$cohen_d
    df$value[is.na(df$value)] <- 0
    df <- df[order(!df$tested & !all_types, is.na(df$q), df$q, df$value), ]
    df <- df[rev(seq_len(nrow(df))), ]
    df$label <- ifelse(nzchar(df$pathways), sprintf("%s [%s]", df$gene_name, df$pathways), df$gene_name)
    df$label <- ifelse(df$tested | all_types, df$label, paste(df$label, "(not tested)"))
    df$gene_name <- factor(df$label, levels = df$label)
    df$sig <- !is.na(df$q) & df$q < 0.05
    df$role <- droplevels(factor(df$effect, levels = names(EFFECT_COLOURS)))

    if (by_dependency) {
      subtitle <- if (all_types) {
        NULL
      } else {
        sprintf("Hollow diamond: mean in all %s. Outlined: q < 0.05.", OTHER_TEXT[[gcol()]])
      }
      x_lab <- if (all_types) {
        sprintf("Mean CRISPR gene effect, all cell lines (n=%s)", format(max(df$n_lineage), big.mark = ","))
      } else {
        sprintf("Mean CRISPR gene effect, %s (n=%d)", cohort_label(), max(df$n_lineage))
      }
      x_scale <- scale_x_continuous(breaks = seq(-4, 2, by = 0.5))
    } else {
      subtitle <- "Outlined: q < 0.05."
      x_lab <- sprintf(
        "Cohen's d, %s (n=%d) − all %s (n=%s); negative = group more dependent",
        cohort_label(), max(df$n_lineage), OTHER_TEXT[[gcol()]], format(max(df$n_other), big.mark = ",")
      )
      x_scale <- scale_x_continuous(breaks = seq(-2, 3, by = 0.5))
    }

    p <- ggplot(df, aes(x = value, y = gene_name)) +
      geom_vline(xintercept = 0, colour = COL_NEUTRAL)
    if (by_dependency) {
      p <- p + cutoff_line("x")
      if (!all_types) {
        p <- p + geom_point(aes(x = mean_other), shape = 5, colour = COL_NEUTRAL, size = 2.4)
      }
    }
    p +
      geom_segment(aes(x = 0, xend = value, yend = gene_name, colour = role), alpha = 0.55, linewidth = 0.7) +
      geom_point(data = df[!df$sig & (df$tested | all_types), ], aes(colour = role), size = 2.6) +
      geom_point(data = df[!df$tested & !all_types, ], colour = COL_NEUTRAL, shape = 1, size = 2.6) +
      geom_point(data = df[df$sig, ], aes(fill = role), shape = 21, colour = COL_FG, size = 4, stroke = 1) +
      scale_colour_manual(values = EFFECT_COLOURS, name = NULL) +
      scale_fill_manual(values = EFFECT_COLOURS, guide = "none") +
      x_scale +
      labs(
        title = paste("Dependency by gene:", cohort_label()),
        subtitle = wrap_text(subtitle),
        x = x_lab,
        y = NULL
      ) +
      theme_academic() +
      theme(
        panel.grid.major.x = element_line(colour = COL_GRID),
        panel.grid.major.y = element_blank(),
        axis.text.y = element_text(
          colour = ifelse(df$sig, COL_FG, COL_FG2),
          face = ifelse(df$sig, "bold", "plain")
        ),
        plot.subtitle = element_text(margin = margin(b = if (by_dependency) 24 else 8)),
        legend.position = "bottom"
      )
  })

  # Plot height grows with the number of genes.
  dep_height <- function(n, per = 26, base = 150) max(380, base + per * n)

  output$dep_plot <- renderPlot({
    dep_plot()
  }, bg = COL_BG, height = function() {
    n <- tryCatch(nrow(panel_effects()), error = function(e) 10)
    dep_height(n)
  })

  output$dl_dep_png <- downloadHandler(
    filename = function() paste0(input$cancer, "_gene_dependency_", input$rank_by, ".png"),
    content = function(file) {
      ggsave(file, plot = dep_plot(), width = 9, height = dep_height(nrow(panel_effects())) / 100,
             dpi = 200, bg = COL_BG)
    }
  )

  # -- Pathway dependency ------------------------------------------------------

  pathway_ranks <- reactive({
    grouping <- gcol()
    groups <- setNames(DATA$meta[[grouping]], DATA$meta$depmap_id)
    df <- pathway_rank_boot(DATA$panel_scores, groups)
    validate(need(nrow(df) > 0, "No group has enough cell lines for a pathway comparison."))
    df$effect <- factor(df$effect, levels = PATHWAY_EFFECTS)
    df
  })

  path_plot <- reactive({
    df <- pathway_ranks()
    df <- df[df$pathway == req(input$path_pathway), ]
    validate(need(nrow(df) > 0, "This pathway has no promoting or suppressing panel genes with enough cell lines."))
    grouping <- gcol()
    shorten <- function(x) ifelse(nchar(x) > 40, paste0(substr(x, 1, 38), "…"), x)
    df$label <- shorten(group_label(df$group, grouping))
    sel <- if (input$cancer != ALL_CANCER) shorten(group_label(input$cancer, grouping)) else NA
    df$is_sel <- !is.na(sel) & df$label == sel
    df$label <- factor(df$label, levels = unique(df$label[order(df$rank_med)]))
    eff_label <- c(promotes = "Promotes", suppresses = "Suppresses")
    ng <- tapply(df$n_genes, df$effect, max)
    facet_label <- function(eff, n) sprintf("%s (%d %s)", eff_label[eff], n, ifelse(n == 1, "gene", "genes"))
    df$facet <- factor(
      facet_label(as.character(df$effect), ng[as.character(df$effect)]),
      levels = facet_label(PATHWAY_EFFECTS, ng[PATHWAY_EFFECTS])
    )
    low <- input$path_pathway %in% PATHWAY_LOW_POWER
    ggplot(df, aes(x = rank_med, y = label)) +
      geom_segment(aes(x = rank_lo, xend = rank_hi, yend = label, colour = is_sel), linewidth = 1) +
      geom_point(aes(colour = is_sel), size = 2.8) +
      facet_wrap(~ facet, nrow = 1) +
      scale_colour_manual(values = c(`TRUE` = COL_ACCENT, `FALSE` = COL_NEUTRAL), guide = "none") +
      scale_x_continuous(breaks = scales::breaks_pretty(4)) +
      labs(
        title = paste0("Baseline dependency by pathway: ", input$path_pathway, if (low) " [low power]", " (", pretty_label(grouping), ")"),
        x = "Rank among groups (1 = most dependent)", y = NULL
      ) +
      theme_academic() +
      theme(panel.grid.major.y = element_blank(), panel.grid.major.x = element_line(colour = COL_GRID),
            strip.text = element_text(colour = COL_FG, size = 12))
  })

  path_plot_height <- function() {
    n <- tryCatch({
      d <- pathway_ranks()
      length(unique(d$group[d$pathway == input$path_pathway]))
    }, error = function(e) 25)
    path_height(n)
  }

  output$path_plot <- renderPlot(path_plot(), bg = COL_BG, height = path_plot_height)

  output$dl_path_png <- downloadHandler(
    filename = function() paste0("pathway_dependency_", gsub(" ", "_", input$path_pathway), "_", gcol(), ".png"),
    content = function(file) {
      ggsave(file, plot = path_plot(), width = 10, height = path_plot_height() / 100, dpi = 200, bg = COL_BG)
    }
  )

  path_table_df <- reactive({
    df <- pathway_ranks()
    grouping <- gcol()
    tibble(
      Pathway = df$pathway,
      Effect = as.character(df$effect),
      Group = group_label(df$group, grouping),
      `Cell lines` = df$n_lines,
      `Panel genes` = df$n_genes,
      `Low power` = ifelse(df$pathway %in% PATHWAY_LOW_POWER, "yes", ""),
      `Mean score` = round(df$mean_score, 3),
      `Cohen's d (group − others)` = round(df$d, 3),
      `Rank (median, 95% interval)` = format_rank(df$rank_med, df$rank_lo, df$rank_hi)
    ) %>%
      arrange(Pathway, Effect, df$rank_med)
  })

  output$path_table <- renderDT({
    datatable(path_table_df(), rownames = FALSE, filter = "top",
              options = list(pageLength = 15, scrollX = TRUE))
  })

  output$dl_path_csv <- downloadHandler(
    filename = function() paste0("pathway_dependency_", gcol(), ".csv"),
    content = function(file) write.csv(path_table_df(), file, row.names = FALSE)
  )

  path_loo_result <- reactive({
    cancer <- req(input$cancer)
    validate(need(cancer != ALL_CANCER, "Choose a group in the sidebar to see the per-gene breakdown."))
    genes <- unique(PANEL$gene_name[PANEL$pathway == req(input$path_pathway) & PANEL$effect == req(input$path_effect)])
    raw <- DATA$crispr %>%
      filter(gene_name %in% !!genes) %>%
      select(depmap_id, gene_name, dependency) %>%
      collect()
    validate(need(nrow(raw) > 0, "No screened genes for this pathway and direction."))
    res <- pathway_loo(raw, setNames(DATA$meta[[gcol()]], DATA$meta$depmap_id), cancer)
    validate(need(is.finite(res$d_all), "This group has too few cell lines for a pathway comparison."))
    res
  })

  output$path_loo_flag <- renderUI({
    res <- path_loo_result()
    n <- nrow(res$genes)
    if (n < 2) {
      return(tags$span("Leave-one-out needs at least two screened genes."))
    }
    hit <- loo_flag(res$d_all, res$genes$d_without, res$genes$gene_name)
    if (length(hit) > 0) {
      tags$span(sprintf(
        "Removing %s moves the pathway d by more than 50%% of its absolute value or flips its sign (pathway d with all %d genes = %.2f).",
        paste(hit, collapse = ", "), n, res$d_all
      ))
    } else {
      tags$span(sprintf(
        "No single gene drives the result: removing any one of the %d genes keeps the pathway d (%.2f) within 50%% of its absolute value and never flips its sign.",
        n, res$d_all
      ))
    }
  })

  path_gene_table_df <- reactive({
    g <- path_loo_result()$genes
    g <- g[order(-abs(g$change)), ]
    out <- tibble(
      Gene = g$gene_name,
      `Group mean effect` = round(g$mean_group, 3),
      `Mean effect, others` = round(g$mean_other, 3),
      `Cohen's d (group − others)` = round(g$d_gene, 3),
      `Pathway d without this gene` = round(g$d_without, 3),
      `Change in pathway d` = round(g$change, 3)
    )
    names(out)[3] <- paste("Mean effect,", OTHER_TEXT[[gcol()]])
    out
  })

  output$path_gene_table <- renderDT({
    datatable(path_gene_table_df(), rownames = FALSE, options = list(pageLength = 15, scrollX = TRUE))
  })

  # -- GO hierarchy ----------------------------------------------------------------
  #
  # The whole ontology is one WebGL scatter (layout precomputed in
  # preprocess.R). It is drawn once per ontology; the enriched terms, their
  # paths to the root, the gene's terms, search matches and labels are five
  # overlay traces that are swapped through plotlyProxy, so changing a setting
  # does not resend the ~26k background points.

  go_valid <- reactive(req(input$cancer) != ALL_CANCER || req(input$rank_by) == "dependency")
  go_onto_terms <- reactive(DATA$go_terms[[req(input$go_onto)]])
  go_onto_edges <- reactive(DATA$go_edges[[req(input$go_onto)]])
  go_onto_tree <- reactive(DATA$go_tree[[req(input$go_onto)]])

  # All significant terms for the lineage, ranking metric, ontology and test,
  # sorted by the chosen term ranking. The plot takes the first go_max rows.
  go_results <- reactive({
    validate(need(go_valid(), MSG_SPECIFICITY_ALL))
    cancer <- input$cancer
    metric <- input$rank_by
    onto <- req(input$go_onto)
    method <- req(input$go_method)
    cut <- as.numeric(req(input$go_p))
    tables <- if (method == "ora") DATA$go_ora else DATA$go_gsea
    src <- tables[[if (cancer == ALL_CANCER) "lineage" else gcol()]]
    df <- src[src$group == cancer & src$metric == metric & src$ontology == onto & src$p.adjust < cut, ]
    if (method == "gsea") {
      if (input$go_dir == "neg") df <- df[df$NES < 0, ]
      if (input$go_dir == "pos") df <- df[df$NES > 0, ]
      df <- mutate(df, score = NES, hits = size, effect = abs(NES), genes = leading_edge)
    } else {
      df <- mutate(df, score = -log10(p.adjust), hits = count, effect = fold_enrichment)
    }
    df <- inner_join(df, select(go_onto_terms(), ID, term, depth, in_cell_death), by = "ID")
    if (onto == "BP" && isTRUE(input$go_death)) df <- df[df$in_cell_death, ]
    ord <- switch(
      input$go_order,
      p = order(df$p.adjust, -df$effect),
      effect = order(-df$effect, df$p.adjust),
      hits = order(-df$hits, df$p.adjust)
    )
    df[ord, ]
  })

  go_highlight <- reactive(head(go_results(), input$go_max))

  go_gene_terms <- reactive({
    gene <- input$gene
    if (!isTRUE(input$go_gene) || is.null(gene) || gene == "") return(character())
    DATA$gene_go %>%
      filter(gene_name == !!gene, ontology == !!input$go_onto) %>%
      select(ID) %>%
      collect() %>%
      pull(ID)
  })

  go_search_text <- debounce(reactive(trimws(if (is.null(input$go_search)) "" else input$go_search)), 500)

  go_search_terms <- reactive({
    s <- go_search_text()
    if (!nzchar(s)) return(character())
    terms <- go_onto_terms()
    hit <- if (grepl("^GO:[0-9]{7}$", s, ignore.case = TRUE)) {
      terms$ID == toupper(s)
    } else {
      grepl(tolower(s), tolower(terms$term), fixed = TRUE)
    }
    head(terms$ID[hit], 200)
  })

  # Tree edges on the paths from the highlighted terms up to the root. Only the
  # parent each term hangs under: lines to its other parents would cross the plot.
  go_path_edges <- reactive({
    edges <- go_onto_tree()
    ids <- go_highlight()$ID
    if (!isTRUE(input$go_paths) || length(ids) == 0) return(edges[0, ])
    seen <- ids
    frontier <- ids
    while (length(frontier) > 0) {
      parents <- edges$parent[edges$child %in% frontier]
      frontier <- setdiff(parents, seen)
      seen <- c(seen, frontier)
    }
    edges[edges$child %in% seen, ]
  })

  # Selected term (from a click on the graph, the table or a single search hit).
  go_selected <- reactiveVal(NULL)

  observeEvent(plotly::event_data("plotly_click", source = "go"), {
    id <- plotly::event_data("plotly_click", source = "go")$customdata
    if (length(id) == 1 && !is.na(id)) go_selected(id[[1]])
  })

  observeEvent(go_search_terms(), {
    if (length(go_search_terms()) == 1) go_selected(go_search_terms())
  })

  # Overlay traces, always five so the proxy can replace them by index.
  go_layer_traces <- reactive({
    terms <- go_onto_terms()
    ix <- setNames(seq_len(nrow(terms)), terms$ID)
    hl <- go_highlight()
    # Named vectors would be sent through plotlyProxy as JSON objects instead of
    # arrays, and plotly.js then ignores the marker colours (points turn red).
    hl[] <- lapply(hl, unname)
    method <- input$go_method
    blank <- function(type = "scattergl", mode = "markers", name = "") {
      list(type = type, mode = mode, x = I(NA_real_), y = I(NA_real_), name = name,
           hoverinfo = "skip", showlegend = FALSE)
    }

    # 1. paths to the root
    e <- go_path_edges()
    edges_tr <- if (nrow(e) == 0) blank(mode = "lines") else list(
      type = "scattergl", mode = "lines",
      x = I(as.vector(rbind(terms$x[ix[e$parent]], terms$x[ix[e$child]], NA))),
      y = I(as.vector(rbind(terms$y[ix[e$parent]], terms$y[ix[e$child]], NA))),
      line = list(color = "rgba(0,91,158,0.25)", width = 1),
      hoverinfo = "skip", name = "Path to root", showlegend = FALSE
    )

    # 2. enriched terms
    hl_tr <- if (nrow(hl) == 0) blank() else {
      if (method == "ora") {
        colorscale <- list(list(0, "#a9d5ec"), list(0.4, COL_SKY), list(1, COL_ACCENT))
        cmin <- min(hl$score)
        cmax <- max(hl$score, cmin + 1e-6)
        cb_title <- "-log10 adj. p"
        hover <- sprintf("<b>%s</b><br>%s<br>adj. p = %s<br>genes: %d of %d, fold = %.2f",
                         hl$term, hl$ID, format_p(hl$p.adjust), hl$count, hl$term_size, hl$fold_enrichment)
      } else {
        colorscale <- list(list(0, COL_ESSENTIAL), list(0.5, "#d9d9d9"), list(1, COL_GROWTH))
        m <- max(abs(hl$score))
        cmin <- -m
        cmax <- m
        cb_title <- "NES"
        hover <- sprintf("<b>%s</b><br>%s<br>NES = %.2f, adj. p = %s<br>set size: %d",
                         hl$term, hl$ID, hl$NES, format_p(hl$p.adjust), hl$size)
      }
      list(
        type = "scattergl", mode = "markers",
        x = I(terms$x[ix[hl$ID]]), y = I(terms$y[ix[hl$ID]]),
        customdata = I(hl$ID), text = I(hover), hoverinfo = "text",
        marker = list(
          size = I(7 + 13 * sqrt(hl$hits / max(hl$hits))),
          color = I(hl$score), colorscale = colorscale, cmin = cmin, cmax = cmax,
          colorbar = list(title = list(text = cb_title, font = list(color = COL_FG)),
                          tickfont = list(color = COL_FG), len = 0.5, thickness = 12),
          line = list(color = I(ifelse(hl$in_cell_death, COL_CELL_DEATH, COL_BG)),
                      width = I(ifelse(hl$in_cell_death, 2.5, 0.5)))
        ),
        name = "Enriched terms", showlegend = FALSE
      )
    }

    # 3. terms annotated to the selected gene
    gt <- intersect(go_gene_terms(), terms$ID)
    gene_tr <- if (length(gt) == 0) blank() else list(
      type = "scattergl", mode = "markers",
      x = I(terms$x[ix[gt]]), y = I(terms$y[ix[gt]]),
      customdata = I(gt), text = I(paste0(terms$term[ix[gt]], "<br>", gt, "<br>annotated to ", input$gene)),
      hoverinfo = "text",
      marker = list(symbol = "circle-open", size = 10, color = COL_ACCENT, line = list(width = 1.5)),
      name = paste(input$gene, "terms"), showlegend = FALSE
    )

    # 4. search matches and the selected term
    st <- unique(c(go_search_terms(), intersect(go_selected(), terms$ID)))
    search_tr <- if (length(st) == 0) blank() else list(
      type = "scattergl", mode = "markers",
      x = I(terms$x[ix[st]]), y = I(terms$y[ix[st]]),
      customdata = I(st), text = I(paste0(terms$term[ix[st]], "<br>", st)), hoverinfo = "text",
      marker = list(symbol = "diamond-open", size = 14, color = COL_FG, line = list(width = 2)),
      name = "Search matches", showlegend = FALSE
    )

    # 5. labels: top 20 enriched terms, plus search matches when there are few
    # The selected term and search matches come first, so they keep their label.
    lab_ids <- unique(c(if (length(st) <= 10) st, if (isTRUE(input$go_labels)) head(hl$ID, 20)))
    lab_text <- terms$term[ix[lab_ids]]
    lab_text <- ifelse(nchar(lab_text) > 44, paste0(substr(lab_text, 1, 42), "…"), lab_text)
    lab_pos <- place_labels(terms$x[ix[lab_ids]], terms$y[ix[lab_ids]], lab_text, per_px = diff(range(terms$y)) / 630)
    # Text beside a point needs a gap to clear the marker.
    gap <- strrep("\u00a0", 4)
    lab_text <- paste0(ifelse(lab_pos %in% "middle right", gap, ""), lab_text, ifelse(lab_pos %in% "middle left", gap, ""))
    lab_ids <- lab_ids[!is.na(lab_pos)]
    label_tr <- if (length(lab_ids) == 0) blank(type = "scattergl", mode = "text") else list(
      type = "scattergl", mode = "text",
      x = I(terms$x[ix[lab_ids]]), y = I(terms$y[ix[lab_ids]]),
      text = I(lab_text[!is.na(lab_pos)]), textposition = I(lab_pos[!is.na(lab_pos)]),
      textfont = list(color = COL_FG, size = 12),
      hoverinfo = "skip", showlegend = FALSE
    )

    list(edges_tr, hl_tr, gene_tr, search_tr, label_tr)
  })

  output$go_graph <- plotly::renderPlotly({
    validate(need(go_valid(), MSG_SPECIFICITY_ALL))
    terms <- go_onto_terms()
    axis <- list(visible = FALSE, showgrid = FALSE, zeroline = FALSE)
    # Two background traces (other terms, cell-death subtree) with one colour
    # each, which keeps the payload far smaller than a per-point colour array.
    base_trace <- function(t, colour) {
      list(type = "scattergl", mode = "markers", x = I(t$x), y = I(t$y),
           customdata = I(t$ID), text = I(t$term),
           hovertemplate = "%{text}<br>%{customdata}<extra></extra>",
           marker = list(size = 4, color = colour), showlegend = FALSE)
    }
    base <- list(
      base_trace(terms[!terms$in_cell_death, ], "#d3d3d8"),
      base_trace(terms[terms$in_cell_death, ], "#e6bd84")
    )
    p <- plotly::plot_ly(source = "go") %>%
      plotly::layout(
        paper_bgcolor = COL_BG, plot_bgcolor = COL_BG,
        xaxis = axis, yaxis = c(axis, list(scaleanchor = "x")),
        margin = list(l = 0, r = 0, t = 10, b = 0),
        hoverlabel = list(bgcolor = COL_BG, bordercolor = COL_GRID, font = list(color = COL_FG)),
        dragmode = "pan"
      ) %>%
      plotly::config(scrollZoom = TRUE, displaylogo = FALSE) %>%
      plotly::event_register("plotly_click")
    p <- plotly::plotly_build(p)
    # Seed the overlays with the current settings; later changes go through
    # the proxy below.
    p$x$data <- c(base, isolate(go_layer_traces()))
    p
  })

  # Overlays sit after the two background traces, at indices 2 to 6.
  observe({
    traces <- go_layer_traces()
    proxy <- plotly::plotlyProxy("go_graph", session)
    plotly::plotlyProxyInvoke(proxy, "deleteTraces", as.list(2:6))
    plotly::plotlyProxyInvoke(proxy, "addTraces", traces)
  })

  # The test behind the current GO results, shown in the method note.
  output$go_test <- renderText({
    metric <- req(input$rank_by)
    test <- if (input$go_method == "ora") {
      hits <- if (metric == "specificity") {
        "genes with Cohen's d (group − others) <= -0.5 and q < 0.05"
      } else {
        "genes with mean CRISPR score <= -0.5"
      }
      paste("Over-representation (one-sided Fisher's exact / hypergeometric) of", hits,
            "against all screened genes.")
    } else {
      paste("GSEA (fgsea) of all genes ranked by",
            if (metric == "specificity") "Cohen's d (group − others; negative = group more dependent)." else "mean CRISPR score.")
    }
    paste(test, "p-values are BH-adjusted.")
  })

  output$go_summary <- renderUI({
    res <- go_results()
    hl <- go_highlight()
    n_conn <- length(setdiff(unique(c(go_path_edges()$parent, go_path_edges()$child)), hl$ID))
    tags$div(
      class = "mb-2",
      tags$div(
        class = "d-flex gap-4 flex-wrap",
        tags$span(tags$strong(nrow(res)), " significant terms"),
        tags$span(tags$strong(nrow(hl)), " highlighted"),
        if (isTRUE(input$go_paths)) tags$span(tags$strong(n_conn), " ancestor terms on the paths"),
        if (length(go_search_terms()) > 0) tags$span(tags$strong(length(go_search_terms())), " search matches")
      )
    )
  })

  output$go_term_detail <- renderUI({
    id <- go_selected()
    if (is.null(id)) return(NULL)
    terms <- go_onto_terms()
    t <- terms[terms$ID == id, ]
    if (nrow(t) == 0) return(NULL)
    edges <- go_onto_edges()
    parents <- terms$term[match(edges$parent[edges$child == id], terms$ID)]
    res <- tryCatch(go_results(), error = function(e) NULL)
    r <- if (is.null(res)) NULL else res[res$ID == id, ]
    stats <- if (is.null(r) || nrow(r) == 0) {
      tags$p("Not significant for the current settings.")
    } else if (input$go_method == "ora") {
      tags$p(sprintf("Adj. p = %s, %d of %d term genes in the list, fold enrichment %.2f.",
                     format_p(r$p.adjust), r$count, r$term_size, r$fold_enrichment))
    } else {
      tags$p(sprintf("NES = %.2f, adj. p = %s, set size %d.", r$NES, format_p(r$p.adjust), r$size))
    }
    genes <- if (!is.null(r) && nrow(r) > 0) {
      tags$p(tags$strong(if (input$go_method == "ora") "Genes in the list: " else "Leading edge: "),
             gsub("/", ", ", r$genes))
    }
    gene <- input$gene
    annotated <- if (!is.null(gene) && gene != "") {
      n <- DATA$gene_go %>% filter(gene_name == !!gene, ID == !!id) %>% select(ID) %>% collect() %>% nrow()
      tags$li(sprintf("%s %s annotated to this term (or a child term).", gene, if (n > 0) "is" else "is not"))
    }
    tags$div(
      class = "panel mt-3",
      tags$h5(t$term),
      tags$p(tags$a(href = paste0("https://www.ebi.ac.uk/QuickGO/term/", id), target = "_blank", id)),
      tags$ul(
        tags$li(sprintf("Depth %d; %d screened genes annotated.", t$depth, t$n_genes)),
        tags$li(if (t$in_cell_death) "In the cell-death subtree (GO:0008219)." else "Not under cell death."),
        tags$li("Parents: ", if (length(parents)) paste(parents, collapse = "; ") else "none (root)"),
        annotated
      ),
      stats,
      genes
    )
  })

  go_table_df <- reactive({
    df <- go_results()
    if (input$go_method == "ora") {
      transmute(df, ID, Term = term, `Genes in list` = count, `Term size` = term_size,
                `Fold enrichment` = round(fold_enrichment, 2), p = signif(p, 3),
                `Adj. p` = signif(p.adjust, 3), `Cell death` = in_cell_death,
                Genes = gsub("/", ", ", genes))
    } else {
      transmute(df, ID, Term = term, `Set size` = size, NES = round(NES, 2), p = signif(p, 3),
                `Adj. p` = signif(p.adjust, 3), `Cell death` = in_cell_death,
                `Leading edge` = gsub("/", ", ", genes))
    }
  })

  output$go_table <- renderDT({
    df <- go_table_df()
    datatable(
      df,
      rownames = FALSE,
      selection = "single",
      filter = "top",
      options = list(
        pageLength = 15, scrollX = TRUE,
        columnDefs = list(list(
          targets = ncol(df) - 1,
          render = DT::JS(
            "function(data, type) {",
            "  if (type === 'display' && data && data.length > 80) {",
            "    return '<span title=\"' + data + '\">' + data.substr(0, 80) + '...</span>';",
            "  }",
            "  return data;",
            "}"
          )
        ))
      )
    )
  })

  # A table row selects that term and shows it on the graph.
  observeEvent(input$go_table_rows_selected, {
    id <- go_table_df()$ID[input$go_table_rows_selected]
    if (length(id) == 1) {
      go_selected(id)
      nav_select("go_view", "Hierarchy")
    }
  })

  go_tree_root <- reactive({
    if (input$go_onto == "BP" && isTRUE(input$go_death)) CELL_DEATH_ROOT else {
      terms <- go_onto_terms()
      terms$ID[terms$depth == 0]
    }
  })
  go_tree_file <- function(ext) {
    paste0("GO_", input$go_onto, if (go_tree_root() == CELL_DEATH_ROOT) "_cell_death", "_tree.", ext)
  }

  output$dl_go_newick <- downloadHandler(
    filename = function() go_tree_file("nwk"),
    content = function(file) writeLines(go_newick(go_onto_terms(), go_onto_tree(), go_tree_root()), file)
  )

  output$dl_go_json <- downloadHandler(
    filename = function() go_tree_file("json"),
    content = function(file) writeLines(go_tree_json(go_onto_terms(), go_onto_tree(), go_tree_root()), file)
  )

  output$dl_go_csv <- downloadHandler(
    filename = function() {
      paste0(input$cancer, "_GO_", input$go_onto, "_", input$go_method, "_", input$rank_by, ".csv")
    },
    content = function(file) write.csv(go_table_df(), file, row.names = FALSE)
  )

  # These sit inside closed method notes, which Shiny would treat as hidden and
  # never fill in when a note is opened.
  for (id in c("path_loo_flag", "rank_removed", "go_test")) {
    outputOptions(output, id, suspendWhenHidden = FALSE)
  }

  # -- Reset -------------------------------------------------------------------

  observeEvent(input$reset, {
    updateSelectInput(session, "group_by", selected = DEFAULT_GROUPING)
    updateSelectInput(session, "cancer", selected = DEFAULT_CANCER)
    updateCheckboxInput(session, "excl_ce", value = FALSE)
    updateSelectizeInput(session, "gene", selected = DEFAULT_GENE)
    updateCheckboxInput(session, "overlay", value = TRUE)
    updateRadioButtons(session, "rank_by", selected = DEFAULT_RANK)
    updateCheckboxInput(session, "go_death", value = TRUE)
    updateCheckboxInput(session, "rank_panel_only", value = FALSE)
    updateCheckboxInput(session, "rank_dep_only", value = TRUE)
    updateCheckboxInput(session, "rank_excl_ce", value = TRUE)
    updateCheckboxInput(session, "rank_neg_d", value = TRUE)
    updateCheckboxInput(session, "rank_q_only", value = FALSE)
  })
}

shinyApp(ui, server)
