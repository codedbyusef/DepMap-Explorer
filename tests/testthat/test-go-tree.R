if (have_app) {
  DATA <- get_app("DATA")

  # Number of pairs of lines that cross, ignoring pairs that share a term.
  crossings <- function(terms, tree) {
    x <- setNames(terms$x, terms$ID)
    y <- setNames(terms$y, terms$ID)
    side <- function(ax, ay, bx, by, cx, cy) sign((bx - ax) * (cy - ay) - (by - ay) * (cx - ax))
    ax <- x[tree$parent]; ay <- y[tree$parent]
    bx <- x[tree$child]; by <- y[tree$child]
    n <- 0
    for (i in seq_len(nrow(tree) - 1)) {
      j <- (i + 1):nrow(tree)
      j <- j[tree$parent[j] != tree$parent[i] & tree$child[j] != tree$parent[i] & tree$parent[j] != tree$child[i]]
      n <- n + sum(
        side(ax[i], ay[i], bx[i], by[i], ax[j], ay[j]) * side(ax[i], ay[i], bx[i], by[i], bx[j], by[j]) < 0 &
          side(ax[j], ay[j], bx[j], by[j], ax[i], ay[i]) * side(ax[j], ay[j], bx[j], by[j], bx[i], by[i]) < 0
      )
    }
    n
  }

  test_that("each term except the root has one tree parent, one ring up", {
    for (o in names(DATA$go_tree)) {
      terms <- DATA$go_terms[[o]]
      tree <- DATA$go_tree[[o]]
      expect_setequal(tree$child, terms$ID[terms$depth > 0])
      expect_false(anyDuplicated(tree$child) > 0)
      depth <- setNames(terms$depth, terms$ID)
      expect_true(all(depth[tree$child] - depth[tree$parent] == 1))
    }
  })

  test_that("tree lines do not cross", {
    terms <- DATA$go_terms$BP
    tree <- DATA$go_tree$BP
    death <- terms$ID[terms$in_cell_death]
    expect_equal(crossings(terms, tree[tree$child %in% death, ]), 0)
    expect_equal(crossings(DATA$go_terms$CC, DATA$go_tree$CC), 0)
  })

  test_that("Newick and JSON hold the whole cell-death subtree", {
    terms <- DATA$go_terms$BP
    tree <- DATA$go_tree$BP
    root <- get_app("CELL_DEATH_ROOT")
    death <- sort(terms$ID[terms$in_cell_death])

    nwk <- get_app("go_newick")(terms, tree, root)
    # Quoted labels may contain brackets and commas, so remove them first.
    bare <- gsub("'([^']|'')*'", "", nwk)
    expect_equal(lengths(regmatches(bare, gregexpr("(", bare, fixed = TRUE))),
                 lengths(regmatches(bare, gregexpr(")", bare, fixed = TRUE))))
    expect_equal(sort(regmatches(nwk, gregexpr("(?<=')GO:[0-9]{7}", nwk, perl = TRUE))[[1]]), death)
    expect_true(endsWith(nwk, ";"))

    ids <- function(n) c(n$id, unlist(lapply(n$children, ids)))
    json <- jsonlite::fromJSON(get_app("go_tree_json")(terms, tree, root), simplifyVector = FALSE)
    expect_equal(json$id, root)
    expect_equal(sort(ids(json)), death)
  })
}
