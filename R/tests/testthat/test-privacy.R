source(file.path("..", "..", "privacy.R"))

test_that("small counts are masked and dependent statistics blanked", {
  t <- data.frame(group = c("A", "B", "C"), n = c(250, 7, 0), median_os = c(21.4, 9.0, NA))
  out <- suppress_small_cells(t, count_cols = "n", dependent_cols = "median_os")
  expect_equal(out$n, c("250", "<11", "0"))
  expect_equal(out$median_os[2], "")
  expect_equal(out$median_os[1], "21.4")
})

test_that("the boundary is eleven", {
  out <- suppress_small_cells(data.frame(n = c(10, 11)), count_cols = "n")
  expect_equal(out$n, c("<11", "11"))
})
