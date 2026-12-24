test_that("out-of-range estimates of a proportion warn and are not changed", {
  ind <- data.frame(Domain = c("a", "b", "c"), Mean = c(-0.02, 0.5, 1.1),
                    Mean_bench = c(0.1, 0.5, 1.05))
  expect_warning(povmap:::.megb_warn_out_of_range(ind, c(0, 0.3, 1)),
                 "Mean: 2 of 3 domains outside \\[0, 1\\] \\(1 below 0, 1 above 1\\); Mean_bench: 1 of 3")
})

test_that("no warning when estimates are in range or the outcome is not a proportion", {
  ind <- data.frame(Domain = c("a", "b"), Mean = c(0.2, 0.9))
  expect_silent(povmap:::.megb_warn_out_of_range(ind, c(0, 1)))
  ind$Mean <- c(-5, 20)
  expect_silent(povmap:::.megb_warn_out_of_range(ind, c(-3, 2, 40)))
})
