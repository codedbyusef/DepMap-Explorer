fake_ranking <- function() {
  data.frame(
    gene_name = c("A", "B", "C", "D", "E"),
    mean_effect = c(-1.2, -0.6, -0.5, -0.2, -0.9),
    stringsAsFactors = FALSE
  )
}

test_that("panel filter keeps only panel genes", {
  skip_if_not(have_app)
  f <- get_app("filter_ranking")
  out <- f(fake_ranking(), TRUE, c("B", "E", "Z"), FALSE, -0.5, FALSE, character())
  expect_equal(out$gene_name, c("B", "E"))
  expect_equal(nrow(f(fake_ranking(), FALSE, c("B"), FALSE, -0.5, FALSE, character())), 5)
})

test_that("dependency requirement is strictly below the cutoff", {
  skip_if_not(have_app)
  f <- get_app("filter_ranking")
  out <- f(fake_ranking(), FALSE, character(), TRUE, get_app("ESSENTIAL_CUT"), FALSE, character())
  expect_equal(out$gene_name, c("A", "B", "E"))
  expect_false("C" %in% out$gene_name)
  expect_equal(get_app("ESSENTIAL_CUT"), -0.5)
})

test_that("common-essential exclusion drops flagged genes only when on", {
  skip_if_not(have_app)
  f <- get_app("filter_ranking")
  expect_equal(f(fake_ranking(), FALSE, character(), FALSE, -0.5, TRUE, c("A", "D"))$gene_name, c("B", "C", "E"))
  expect_equal(nrow(f(fake_ranking(), FALSE, character(), FALSE, -0.5, FALSE, c("A", "D"))), 5)
})

test_that("filters combine", {
  skip_if_not(have_app)
  f <- get_app("filter_ranking")
  out <- f(fake_ranking(), TRUE, c("A", "B", "D", "E"), TRUE, -0.5, TRUE, "A")
  expect_equal(out$gene_name, c("B", "E"))
})

test_that("group and other fractions and mean difference on a fake dataset", {
  skip_if_not(have_app)
  agg <- get_app("score_aggregate")
  stats <- get_app("group_vs_other_stats")
  long <- rbind(
    data.frame(depmap_id = paste0("g", 1:4), gene_name = "X", dependency = c(-1, -0.6, -0.5, 0)),
    data.frame(depmap_id = paste0("o", 1:6), gene_name = "X", dependency = c(-0.7, 0.1, 0.2, -0.1, -0.5, 0.3)),
    data.frame(depmap_id = paste0("g", 1:4), gene_name = "Y", dependency = c(-2, -2, -2, -2)),
    data.frame(depmap_id = paste0("o", 1:6), gene_name = "Y", dependency = rep(0, 6))
  )
  grp <- long[grepl("^g", long$depmap_id), ]
  out <- stats(agg(long, -0.5), agg(grp, -0.5))
  x <- out[out$gene_name == "X", ]
  expect_equal(x$frac_group, 2 / 4)
  expect_equal(x$frac_other, 1 / 6)
  expect_equal(x$mean_diff, mean(c(-1, -0.6, -0.5, 0)) - mean(c(-0.7, 0.1, 0.2, -0.1, -0.5, 0.3)))
  y <- out[out$gene_name == "Y", ]
  expect_equal(c(y$frac_group, y$frac_other, y$mean_diff), c(1, 0, -2))
})

test_that("with no other lines the other-group columns are NA", {
  skip_if_not(have_app)
  agg <- get_app("score_aggregate")
  stats <- get_app("group_vs_other_stats")
  long <- data.frame(depmap_id = paste0("l", 1:3), gene_name = "X", dependency = c(-1, -0.2, -0.7))
  a <- agg(long, -0.5)
  out <- stats(a, a)
  expect_equal(out$frac_group, 2 / 3)
  expect_true(is.na(out$frac_other))
  expect_true(is.na(out$mean_diff))
})

test_that("panel annotation lists every pathway with its directions in the same order", {
  skip_if_not(have_app)
  ann <- get_app("panel_annotation")
  panel <- data.frame(
    gene_name = c("A", "A", "B"),
    pathway = c("Anoikis", "MOMP", "Ferroptosis"),
    effect = c("promotes", "suppresses", "mixed"),
    stringsAsFactors = FALSE
  )
  out <- ann(panel, c("B", "A", "Z"))
  expect_equal(out$gene_name, c("B", "A", "Z"))
  expect_equal(out$Pathway, c("Ferroptosis", "Anoikis, MOMP", ""))
  expect_equal(out$Direction, c("mixed", "promotes, suppresses", ""))
})

test_that("genes outside the panel get one of two shared labels", {
  skip_if_not(have_app)
  info <- get_app("panel_gene_info")
  panel <- data.frame(gene_name = "A", pathway = "Anoikis", effect = "promotes", stringsAsFactors = FALSE)
  out <- info(panel, c("A", "ESS", "NEW"), "Anoikis", common_essentials = "ESS")
  expect_equal(out$effect, c("promotes", get_app("LABEL_COMMON_ESSENTIAL"), get_app("LABEL_NO_ANNOTATION")))
  expect_equal(get_app("LABEL_NO_ANNOTATION"), "Not in cell-death panel (no annotation)")
  expect_equal(get_app("LABEL_COMMON_ESSENTIAL"), "Not in cell-death panel (common essential)")
  expect_true(all(c(get_app("LABEL_NO_ANNOTATION"), get_app("LABEL_COMMON_ESSENTIAL")) %in% names(get_app("EFFECT_COLOURS"))))
})

test_that("arrow aggregate matches the in-memory aggregate on real data", {
  skip_if_not(have_app)
  agg <- get_app("score_aggregate")
  DATA <- get_app("DATA")
  ids <- unique(DATA$meta$depmap_id)[1:50]
  a <- agg(dplyr::filter(DATA$crispr, depmap_id %in% !!ids), -0.5)
  raw <- dplyr::collect(dplyr::filter(DATA$crispr, gene_name == "CFLAR", depmap_id %in% !!ids))
  r <- a[a$gene_name == "CFLAR", ]
  expect_equal(r$n, nrow(raw))
  expect_equal(r$n_below, sum(raw$dependency < -0.5))
  expect_equal(r$total, sum(raw$dependency))
})

fake_stats <- function() {
  data.frame(
    gene_name = c("A", "B", "C", "D"),
    mean_effect = c(-1, -1, -1, -1),
    cohen_d = c(-0.8, 0.4, -0.3, NA),
    q = c(0.01, 0.001, 0.2, 0.5),
    stringsAsFactors = FALSE
  )
}

test_that("negative-d filter removes a gene with positive d", {
  skip_if_not(have_app)
  f <- get_app("filter_ranking")
  out <- f(fake_stats(), FALSE, character(), FALSE, -0.5, FALSE, character(), neg_d = TRUE)
  expect_equal(out$gene_name, c("A", "C"))
  expect_equal(attr(out, "removed")[["d"]], 2L)
  expect_equal(nrow(f(fake_stats(), FALSE, character(), FALSE, -0.5, FALSE, character(), neg_d = FALSE)), 4)
})

test_that("q filter removes a gene with q above 0.05 only when on", {
  skip_if_not(have_app)
  f <- get_app("filter_ranking")
  on <- f(fake_stats(), FALSE, character(), FALSE, -0.5, FALSE, character(), q_only = TRUE)
  expect_equal(on$gene_name, c("A", "B"))
  expect_false("C" %in% on$gene_name)
  off <- f(fake_stats(), FALSE, character(), FALSE, -0.5, FALSE, character(), q_only = FALSE)
  expect_true("C" %in% off$gene_name)
})

test_that("both filters are ignored for All Cancer Types", {
  skip_if_not(have_app)
  f <- get_app("filter_ranking")
  pan <- fake_stats()
  pan$cohen_d <- NA_real_
  pan$q <- NA_real_
  out <- f(pan, FALSE, character(), FALSE, -0.5, FALSE, character(), neg_d = TRUE, q_only = TRUE, all_types = TRUE)
  expect_equal(nrow(out), 4)
  expect_true(all(is.na(attr(out, "removed")[c("d", "q")])))
})

test_that("new filters combine with the existing ones and report removed counts in order", {
  skip_if_not(have_app)
  f <- get_app("filter_ranking")
  df <- data.frame(
    gene_name = c("A", "B", "C", "D", "E", "F"),
    mean_effect = c(-1, -1, -1, -0.2, -1, -1),
    cohen_d = c(-1, 0.5, -1, -1, -1, -1),
    q = c(0.01, 0.01, 0.3, 0.01, 0.01, 0.01),
    stringsAsFactors = FALSE
  )
  out <- f(df, TRUE, c("A", "B", "C", "D", "E"), TRUE, -0.5, TRUE, "E", neg_d = TRUE, q_only = TRUE)
  expect_equal(out$gene_name, "A")
  expect_equal(unname(attr(out, "removed")), c(1L, 1L, 1L, 1L, 1L))
  expect_match(get_app("filter_removed_text")(attr(out, "removed")), "d below 0 1")
  expect_equal(get_app("filter_removed_text")(c(panel = NA_integer_, dependency = NA_integer_, d = NA_integer_, q = NA_integer_, essential = NA_integer_)), "No filters are on.")
})
