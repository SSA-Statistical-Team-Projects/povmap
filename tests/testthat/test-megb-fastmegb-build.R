test_that("megb() accepts the final fastmegb build and stops on an older one", {
  skip_if_not_installed("fastmegb")
  skip_if(utils::packageVersion("testthat") < "3.2.0", "needs testthat >= 3.2.0 for local_mocked_bindings")
  # The installed build is the final one, whose tuner searches over folds by default.
  expect_true(povmap:::.check_fastmegb_build())
  # An earlier build defaults to successive halving.
  local_mocked_bindings(megb_tune = function(y, search = getOption("fastmegb.tune_search", "halving")) NULL,
                        .package = "fastmegb")
  expect_error(povmap:::.check_fastmegb_build(), "needs fastmegb from 16 Dec 2026 or later")
})
