testthat::skip_if_not_installed("fastmegb")

test_that("a partial xgboost parameter list is completed with fastmegb::megb_params()", {
  def <- fastmegb::megb_params()
  p <- povmap:::.megb_fill_params(list(eta = 0.1, nrounds = 50))
  expect_equal(p$eta, 0.1); expect_equal(p$nrounds, 50)
  for (n in setdiff(names(def), c("eta", "nrounds"))) expect_equal(p[[n]], def[[n]])
  expect_equal(povmap:::.megb_fill_params(def)[names(def)], def)
  q <- povmap:::.megb_fill_params(list(learning_rate = 0.05))   # an alias blocks the default
  expect_null(q$eta); expect_equal(q$learning_rate, 0.05)
})
