test_that("cell death panel is well formed", {
  panel <- read.csv(file.path("..", "..", "cell_death_panel.csv"), comment.char = "#", stringsAsFactors = FALSE)
  expect_true(all(c("gene_name", "pathway", "effect", "go_term", "evidence_code") %in% names(panel)))
  expect_true(all(nzchar(panel$go_term)))
  expect_true(all(nzchar(panel$evidence_code)))
  codes <- unlist(strsplit(panel$evidence_code, ";"))
  expect_true(all(codes %in% c("EXP", "IDA", "IMP", "IGI", "IEP")))
  expect_false(any(duplicated(panel[, c("gene_name", "pathway")])))
  expect_true(all(panel$effect %in% c("promotes", "suppresses", "mixed", "regulates")))
  expect_false(any(c("VHL", "TP53", "PTEN") %in% panel$gene_name))
})

test_that("panel direction follows the stored counts", {
  panel <- read.csv(file.path("..", "..", "cell_death_panel.csv"), comment.char = "#", stringsAsFactors = FALSE)
  expect_true(all(c("n_promotes", "n_suppresses") %in% names(panel)))
  expected <- ifelse(panel$n_promotes > panel$n_suppresses, "promotes",
              ifelse(panel$n_suppresses > panel$n_promotes, "suppresses",
              ifelse(panel$n_promotes > 0, "mixed", "regulates")))
  expect_equal(panel$effect, expected)
  expect_true(all(panel$n_promotes[panel$effect == "promotes"] > 0))
  expect_true(all(panel$n_suppresses[panel$effect == "suppresses"] > 0))
  expect_true(all(panel$n_promotes[panel$effect == "mixed"] == panel$n_suppresses[panel$effect == "mixed"]))
})

test_that("no common-essential gene is in the panel or in a pathway score", {
  skip_if(!file.exists(file.path("..", "..", "data", "common_essentials.parquet")))
  panel <- read.csv(file.path("..", "..", "cell_death_panel.csv"), comment.char = "#", stringsAsFactors = FALSE)
  ce <- arrow::read_parquet(file.path("..", "..", "data", "common_essentials.parquet"))$gene_name
  expect_false(any(panel$gene_name %in% ce))
  skip_if_not(have_app)
  scored <- unique(get_app("PANEL")$gene_name[get_app("PANEL")$effect %in% get_app("PATHWAY_EFFECTS")])
  expect_false(any(scored %in% ce))
})

test_that("panel_top_genes takes the lowest q first and puts untested genes last", {
  skip_if_not(have_app)
  top <- get_app("panel_top_genes")
  panel <- data.frame(gene_name = c("A", "B", "C", "D"), pathway = "P", effect = "promotes")
  scores <- data.frame(gene_name = c("A", "B", "C", "D"), q = c(0.2, 0.01, NA, 0.05), score = c(-1, 0, -3, 2))
  expect_equal(top(panel, "P", "promotes", scores, 3), c("B", "D", "A"))
  expect_equal(top(panel, "P", "promotes", scores, 10), c("B", "D", "A", "C"))
  no_q <- transform(scores, q = NA_real_)
  expect_equal(top(panel, "P", "promotes", no_q, 2), c("C", "A"))
})

test_that("every panel GO term is in the cell-death subtree", {
  skip_if(!file.exists(file.path("..", "..", "data", "go_terms.parquet")))
  panel <- read.csv(file.path("..", "..", "cell_death_panel.csv"), comment.char = "#", stringsAsFactors = FALSE)
  terms <- arrow::read_parquet(file.path("..", "..", "data", "go_terms.parquet"))
  death <- terms$ID[terms$ontology == "BP" & terms$in_cell_death]
  ids <- unique(unlist(strsplit(panel$go_term, ";")))
  expect_true(all(ids %in% death))
})

test_that("pyroptosis is rooted at pyroptotic cell death and includes the gasdermin and caspase genes", {
  panel <- read.csv(file.path("..", "..", "cell_death_panel.csv"), comment.char = "#", stringsAsFactors = FALSE)
  header <- grep("^#", readLines(file.path("..", "..", "cell_death_panel.csv"), 12), value = TRUE)
  expect_true(any(grepl("Pyroptosis=GO:0141201", header, fixed = TRUE)))
  expect_false(any(grepl("GO:0070269", header, fixed = TRUE)))
  expect_true(all(c("GSDMD", "GSDME", "CASP1", "CASP4") %in% panel$gene_name[panel$pathway == "Pyroptosis"]))
})

test_that("the panel covers the eight pathways", {
  panel <- read.csv(file.path("..", "..", "cell_death_panel.csv"), comment.char = "#", stringsAsFactors = FALSE)
  expect_setequal(unique(panel$pathway), c(
    "Intrinsic apoptosis", "Extrinsic apoptosis", "Anoikis", "MOMP", "Necroptosis",
    "Ferroptosis", "Pyroptosis", "Autophagic cell death"
  ))
})

test_that("pathway_screened_counts drives the low-power flag", {
  skip_if_not(have_app)
  counts <- get_app("pathway_screened_counts")
  panel <- data.frame(gene_name = c("A", "B", "C", "A", "D"), pathway = c("P", "P", "P", "Q", "Q"))
  expect_equal(counts(panel, c("A", "B", "C")), c(P = 3L, Q = 1L))
  expect_equal(get_app("PATHWAY_LOW_N"), 8)
  expect_true(all(get_app("PATHWAY_LOW_POWER") %in% get_app("PATHWAYS")))
  expect_equal(
    sort(get_app("PATHWAY_LOW_POWER")),
    sort(names(get_app("PATHWAY_SCREENED"))[get_app("PATHWAY_SCREENED") < 8])
  )
})

test_that("the canonical preset keeps genes in the data and reports the dropped ones", {
  skip_if_not(have_app)
  split <- get_app("split_canonical")
  expect_equal(get_app("CANONICAL_GENES"), c("BAX", "BAK1", "CASP8", "FADD", "CFLAR", "RIPK1", "RIPK3", "MLKL", "AIFM2", "SLC7A11", "GSDMD"))
  r <- split(get_app("CANONICAL_GENES"), get_app("DATA")$genes)
  expect_length(r$dropped, 0)
  r2 <- split(c("BAX", "NOT_A_GENE"), get_app("DATA")$genes)
  expect_equal(r2$keep, "BAX")
  expect_equal(r2$dropped, "NOT_A_GENE")
})

test_that("the default selection is the 10 lowest-q genes", {
  skip_if_not(have_app)
  expect_equal(get_app("DEFAULT_TOP_N"), 10)
})

