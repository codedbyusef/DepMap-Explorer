test_that("compare_groups: altered minus WT, negative when altered more dependent", {
  skip_if_not(have_app)
  compare_groups <- get_app("compare_groups")
  df <- data.frame(
    group = rep(c("WT", "Altered"), each = 40),
    dependency = c(rnorm(40, 0), rnorm(40, -1.5))
  )
  res <- compare_groups(df)
  expect_lt(res$d, 0)
  expect_equal(res$n_wt, 40)
  expect_equal(res$n_alt, 40)
})

test_that("group_vs_others_d matches effsize and is negative when the group is more dependent", {
  skip_if_not(have_app)
  gvo <- get_app("group_vs_others_d")
  set.seed(1)
  g <- rep(c("A", "B", "C"), each = 30)
  x <- rnorm(90) - ifelse(g == "A", 1.2, 0)
  d <- gvo(x, g, c("A", "B", "C"))
  expect_lt(d[["A"]], 0)
  expect_equal(unname(d[["A"]]), effsize::cohen.d(x[g == "A"], x[g != "A"])$estimate, tolerance = 1e-8)
})

test_that("pathway_rank_boot ranks the most dependent group first", {
  skip_if_not(have_app)
  boot <- get_app("pathway_rank_boot")
  MIN_GROUP_N <- get_app("MIN_GROUP_N")
  set.seed(2)
  ids <- sprintf("L%03d", 1:200)
  grp <- setNames(rep(c("A", "B", "C", "D"), each = 50), ids)
  sc <- dplyr::tibble(depmap_id = ids, pathway = "P", effect = "promotes",
                      score = rnorm(200) - ifelse(grp == "A", 1.5, 0), n_genes = 3L)
  r <- boot(sc, grp, B = 100, min_n = MIN_GROUP_N)
  a <- r[r$group == "A", ]
  expect_lt(a$d, 0)
  expect_equal(a$rank_med, 1)
})
