test_that("cell death panel is well formed", {
  panel <- read.csv(file.path("..", "..", "cell_death_panel.csv"), comment.char = "#", stringsAsFactors = FALSE)
  expect_true(all(c("gene_name", "pathway", "effect", "go_term", "evidence_code") %in% names(panel)))
  expect_true(all(nzchar(panel$go_term)))
  expect_true(all(nzchar(panel$evidence_code)))
  codes <- unlist(strsplit(panel$evidence_code, ";"))
  expect_true(all(codes %in% c("EXP", "IDA", "IMP", "IGI", "IEP")))
  expect_false(any(duplicated(panel[, c("gene_name", "pathway")])))
  expect_true(all(panel$effect %in% c("promotes", "suppresses", "regulates")))
  expect_false(any(c("VHL", "TP53", "PTEN") %in% panel$gene_name))
})

test_that("every panel GO term is in the cell-death subtree", {
  skip_if(!file.exists(file.path("..", "..", "data", "go_terms.parquet")))
  panel <- read.csv(file.path("..", "..", "cell_death_panel.csv"), comment.char = "#", stringsAsFactors = FALSE)
  terms <- arrow::read_parquet(file.path("..", "..", "data", "go_terms.parquet"))
  death <- terms$ID[terms$ontology == "BP" & terms$in_cell_death]
  ids <- unique(unlist(strsplit(panel$go_term, ";")))
  expect_true(all(ids %in% death))
})
