test_that("lookup_effects returns the table q-value and flags untested genes", {
  skip_if_not(have_app)
  lookup_effects <- get_app("lookup_effects")
  DATA <- get_app("DATA")
  eff <- DATA$effects$lineage
  grp <- "Kidney"
  known <- eff$gene_name[eff$group == grp][1]
  out <- lookup_effects(eff, grp, c(known, "NOT_A_REAL_GENE_XYZ"))
  expect_true(out$tested[out$gene_name == known])
  expect_false(out$tested[out$gene_name == "NOT_A_REAL_GENE_XYZ"])
  expect_equal(
    out$q[out$gene_name == known],
    eff$q[eff$group == grp & eff$gene_name == known]
  )
})
