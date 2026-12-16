test_that("pathway_rank_boot returns ordered intervals with no NA", {
  skip_if_not(have_app)
  boot <- get_app("pathway_rank_boot")
  set.seed(5)
  ids <- sprintf("L%03d", 1:150)
  grp <- setNames(rep(c("A", "B", "C"), each = 50), ids)
  sc <- dplyr::tibble(
    depmap_id = rep(ids, 2),
    pathway = "P",
    effect = rep(c("promotes", "suppresses"), each = 150),
    score = rnorm(300), n_genes = 4L
  )
  r <- boot(sc, grp, B = 100)
  expect_gt(nrow(r), 0)
  expect_true(all(!is.na(r$rank_lo) & !is.na(r$rank_med) & !is.na(r$rank_hi)))
  expect_true(all(r$rank_lo <= r$rank_med & r$rank_med <= r$rank_hi))
})
