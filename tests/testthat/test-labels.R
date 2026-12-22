test_that("place_labels never overlaps two labels and keeps the first", {
  place <- get_app("place_labels")
  expect_equal(place(0, 0, "a term", per_px = 1), "top center")
  # Labels on one point: one goes above, one below, and the rest would overlap those.
  expect_equal(place(rep(0, 4), rep(0, 4), rep("a term", 4), per_px = 1),
               c("top center", "bottom center", NA, NA))
  # A crowded spot pushes a label to the side when that is free.
  expect_equal(place(c(-40, -40, 0), c(0, 0, 0), rep("a term", 3), per_px = 1)[3], "top center")
  expect_equal(place(c(0, 0, 10), c(0, 0, 0), rep("a term", 3), per_px = 1)[3], "middle right")
  # Points far apart all keep the default position.
  expect_equal(place(c(0, 1000), c(0, 1000), c("x", "y"), per_px = 1), rep("top center", 2))
  expect_length(place(numeric(), numeric(), character(), per_px = 1), 0)
})
