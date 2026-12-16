make_raw <- function(shifts, n = c(G = 100, H = 150, I = 150), seed = 1, drop = 0) {
  set.seed(seed)
  groups <- rep(names(n), n)
  ids <- sprintf("L%03d", seq_along(groups))
  grp <- setNames(groups, ids)
  raw <- do.call(rbind, lapply(names(shifts), function(g) {
    data.frame(
      depmap_id = ids, gene_name = g,
      dependency = rnorm(length(ids)) + ifelse(groups == "G", shifts[[g]], 0),
      stringsAsFactors = FALSE
    )
  }))
  if (drop > 0) raw <- raw[-sample(nrow(raw), drop), ]
  list(raw = raw, groups = grp)
}

test_that("loo_flag flags a large move or a sign flip and ignores the rest", {
  skip_if_not(have_app)
  flag <- get_app("loo_flag")
  genes <- c("a", "b", "c", "d")
  expect_equal(flag(0.2, c(-0.1, 0.19, 0.5, 0.25), genes), c("a", "c"))
  expect_equal(flag(-1, c(-1.2, -0.4, -1.6, -0.9), genes), c("b", "c"))
  expect_equal(flag(0.2, c(0.29, 0.11, NA, 0.2), genes), character())
  expect_equal(flag(NA_real_, c(1, 2, 3, 4), genes), character())
})

test_that("one gene that carries the whole signal is flagged", {
  skip_if_not(have_app)
  d <- make_raw(c(A = -2, B = 0, C = 0, D = 0))
  res <- get_app("pathway_loo")(d$raw, d$groups, "G")
  expect_lt(res$d_all, -0.5)
  expect_equal(get_app("loo_flag")(res$d_all, res$genes$d_without, res$genes$gene_name), "A")
})

test_that("a shared signal leaves no single gene flagged", {
  skip_if_not(have_app)
  d <- make_raw(c(A = -1, B = -1, C = -1, D = -1))
  res <- get_app("pathway_loo")(d$raw, d$groups, "G")
  expect_lt(res$d_all, -1)
  expect_equal(get_app("loo_flag")(res$d_all, res$genes$d_without, res$genes$gene_name), character())
})

test_that("leave-one-out d equals a brute-force recomputation, with missing rows", {
  skip_if_not(have_app)
  d <- make_raw(c(A = -1, B = -0.5, C = 0, D = 0.5), drop = 120, seed = 4)
  res <- get_app("pathway_loo")(d$raw, d$groups, "G")
  gvo <- get_app("group_vs_others_d")
  brute <- function(raw) {
    sc <- stats::aggregate(dependency ~ depmap_id, raw, mean)
    grp <- unname(d$groups[sc$depmap_id])
    unname(gvo(sc$dependency, grp, sort(unique(grp)))["G"])
  }
  expect_equal(res$d_all, brute(d$raw))
  for (g in unique(d$raw$gene_name)) {
    expect_equal(res$genes$d_without[res$genes$gene_name == g], brute(d$raw[d$raw$gene_name != g, ]))
  }
})

test_that("the pathway d equals the d the tab computes", {
  skip_if_not(have_app)
  d <- make_raw(c(A = -1, B = -0.5, C = 0, D = 0.5), drop = 80, seed = 7)
  scores <- stats::aggregate(dependency ~ depmap_id, d$raw, mean)
  names(scores)[2] <- "score"
  scores$pathway <- "P"
  scores$effect <- "promotes"
  scores$n_genes <- 4L
  tab <- get_app("pathway_rank_boot")(dplyr::as_tibble(scores), d$groups, B = 10)
  res <- get_app("pathway_loo")(d$raw, d$groups, "G")
  expect_equal(res$d_all, tab$d[tab$group == "G"])
})

test_that("per-gene columns are group and other means and the gene d", {
  skip_if_not(have_app)
  d <- make_raw(c(A = -2, B = 0), seed = 3)
  res <- get_app("pathway_loo")(d$raw, d$groups, "G")
  a <- d$raw[d$raw$gene_name == "A", ]
  g <- d$groups[a$depmap_id]
  expect_equal(res$genes$mean_group[res$genes$gene_name == "A"], mean(a$dependency[g == "G"]))
  expect_equal(res$genes$mean_other[res$genes$gene_name == "A"], mean(a$dependency[g != "G"]))
  expect_equal(res$genes$d_gene[res$genes$gene_name == "A"], effsize::cohen.d(a$dependency[g == "G"], a$dependency[g != "G"])$estimate)
})

test_that("the pathway plot height grows with the number of groups within limits", {
  skip_if_not(have_app)
  h <- get_app("path_height")
  expect_equal(h(1), 480)
  expect_gt(h(25), 480)
  expect_gt(h(41), h(25))
  expect_equal(h(10000), 1800)
  expect_lte(h(41), 1800)
})
