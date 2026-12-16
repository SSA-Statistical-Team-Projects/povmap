# Slow (over 10 seconds). Runs locally and in CI, skipped on CRAN.
testthat::skip_on_cran()

# em_maxit / em_tol: the EM cap and stopping tolerance are arguments. em_maxit defaults to 100 (25 until 11 Dec 2026).
# em_tol defaults to NULL, which leaves fastmegb's own default in place with the xgboost
# engine and uses .megb_em_error_tolerance in povmap's own (relative-change) EM loops.
test_that("the defaults are the internal cap and fastmegb's own tolerance", {
  expect_identical(formals(megb)$em_maxit, povmap:::.megb_em_max_iterations)
  expect_null(formals(megb)$em_tol)
  expect_identical(povmap:::.megb_em_error_tolerance, 1e-04)
})

test_that("em_tol = NULL leaves fastmegb's default tolerance, and a number is passed on", {
  skip_if_not_installed("fastmegb")
  ctl <- function(tol) povmap:::.megb_control("domain", TRUE, 10L, FALSE, 25L, tol, "plateau", "average")
  expect_identical(ctl(NULL)$em_tol, fastmegb::megb_control()$em_tol)
  expect_identical(ctl(3e-4)$em_tol, 3e-4)
})

test_that("gradient_params = NULL uses fastmegb's default parameters with xgboost", {
  skip_if_not_installed("fastmegb")
  cfg <- megb_bench_cfgs$log_ratio
  m <- suppressMessages(megb_bench_run(cfg, mse = FALSE, benchmark = NULL, benchmark_level = NULL,
                                       gradient_params = NULL, em_maxit = 2L))
  expect_identical(m$megb_model$gradient_params, fastmegb::megb_params())
})

n_it <- function(m) m$megb_model$iterations_used

test_that("em_maxit sets the number of EM iterations (point fit and with the bootstrap)", {
  skip_if_not_installed("fastmegb")
  cfg <- megb_bench_cfgs$log_ratio
  for (k in c(2L, 4L)) {
    m <- megb_bench_run(cfg, mse = FALSE, benchmark = NULL, benchmark_level = NULL, em_maxit = k)
    expect_identical(as.integer(n_it(m)), k)
  }
  m <- megb_bench_run(cfg, B = 3, em_maxit = 3L)
  expect_identical(as.integer(n_it(m)), 3L)
})

test_that("em_tol stops the EM early when the log-likelihood change is below it", {
  skip_if_not_installed("fastmegb")
  cfg <- megb_bench_cfgs$log_ratio
  m <- megb_bench_run(cfg, mse = FALSE, benchmark = NULL, benchmark_level = NULL, em_maxit = 12L, em_tol = 1e6)
  expect_lt(as.integer(n_it(m)), 12L)
})

test_that("em_maxit and em_tol are validated", {
  cfg <- megb_bench_cfgs$log_ratio
  for (bad in list(0, -1, 2.5, NA, "a", c(5, 6))) expect_error(megb_bench_run(cfg, em_maxit = bad), "em_maxit must be a whole number")
  for (bad in list(0, -1, NA, "a", c(1e-4, 1e-3))) expect_error(megb_bench_run(cfg, em_tol = bad), "em_tol must be a positive number")
})

test_that("megb() tunes by default, and the option turns it off", {
  expect_identical(formals(megb)$tune, quote(getOption("megb.tune", TRUE)))
  expect_false(getOption("megb.tune", TRUE))   # set off for the tests in setup-megb-tune.R
})

test_that("tune = TRUE fits with the parameters megb_tune() chose and returns the choice", {
  skip_if_not_installed("fastmegb")
  skip_if_not(exists("megb_tune", envir = asNamespace("fastmegb"), inherits = FALSE))
  cfg <- megb_bench_cfgs$log_ratio
  grid <- data.frame(max_depth = c(2, 3), min_child_weight = c(10, 1))
  m <- megb_bench_run(cfg, mse = FALSE, benchmark = NULL, benchmark_level = NULL, em_maxit = 3L,
                      tune = TRUE, tune_grid = grid, tune_cores = 1L)
  tu <- m$megb_model$tune
  expect_s3_class(tu, "megb_tune")
  expect_identical(m$megb_model$gradient_params, tu$params)
})

test_that("tuning leaves the point fit unchanged when it keeps the reference", {
  skip_if_not_installed("fastmegb")
  skip_if_not(exists("megb_tune", envir = asNamespace("fastmegb"), inherits = FALSE))
  cfg <- megb_bench_cfgs$log_ratio
  gp <- list(eta = 0.3, max_depth = 2, subsample = 1, nrounds = 30, min_child_weight = 10)
  grid <- data.frame(max_depth = 2, min_child_weight = 10)   # only the reference: it is kept
  a <- megb_bench_run(cfg, mse = FALSE, benchmark = NULL, benchmark_level = NULL, em_maxit = 3L,
                      gradient_params = gp, tune = FALSE)
  b <- megb_bench_run(cfg, mse = FALSE, benchmark = NULL, benchmark_level = NULL, em_maxit = 3L,
                      gradient_params = gp, tune = TRUE, tune_grid = grid, tune_cores = 1L)
  expect_identical(b$megb_model$tune$chosen, 1L)
  expect_identical(a$ind, b$ind)
})

test_that("tune and tune_cores are validated", {
  cfg <- megb_bench_cfgs$log_ratio
  expect_error(megb_bench_run(cfg, tune = NA), "tune must be TRUE or FALSE")
  expect_error(megb_bench_run(cfg, tune_cores = 0), "tune_cores must be a whole number")
})

test_that("a failed tuning run stops megb by default, and warns only when asked", {
  skip_if_not_installed("fastmegb")
  skip_if_not(exists("megb_tune", envir = asNamespace("fastmegb"), inherits = FALSE))
  local_mocked_bindings(megb_tune = function(...) stop("std::bad_alloc"), .package = "fastmegb")
  set.seed(1)
  X <- data.frame(x = rnorm(20))
  tp <- function() povmap:::.megb_tune_params(rnorm(20), X, rep(letters[1:4], 5), NULL, list(eta = 0.3),
                                              "domain", TRUE, 2L, 2L, NULL, "plateau", "average",
                                              NULL, 1L, 1L)
  withr::local_options(megb.tune_failure = NULL)
  expect_error(tp(), "Tuning failed \\(std::bad_alloc\\).*tune = FALSE")
  withr::local_options(megb.tune_failure = "warn")
  expect_warning(r <- tp(), "Tuning failed \\(std::bad_alloc\\)")
  expect_true(r$failed)
  expect_identical(r$error, "std::bad_alloc")
  withr::local_options(megb.tune_failure = "ignore")
  expect_error(tp(), "must be \"stop\" or \"warn\"")
})
