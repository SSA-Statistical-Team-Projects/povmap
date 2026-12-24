# megb() with LightGBM and random split thresholds, the default engine since
# 1.0.8.9006 (fastmegb megb_control(engine = "lightgbm")). The other megb tests set
# options(megb.gbm_engine = "xgboost") in setup-megb-tune.R.
testthat::skip_if_not_installed("fastmegb")
testthat::skip_if_not_installed("lightgbm")
skip_if_no_lgb <- function()
  testthat::skip_if_not(povmap:::.megb_fastmegb_has_lightgbm(), "fastmegb has no LightGBM engine")

lgb_data <- function(seed = 7) {
  set.seed(seed); D <- 30; n_pop <- 40; n_smp <- 8
  pop <- data.frame(dom = factor(rep(sprintf("d%02d", 1:D), each = n_pop)), x1 = rnorm(D * n_pop),
                    x2 = runif(D * n_pop), w = rpois(D * n_pop, 20) + 1)
  u <- rnorm(D, 0, 0.3)
  pop$y <- exp(1 + 0.6 * pop$x1 - 0.5 * pop$x2^2 + u[as.integer(pop$dom)] + rnorm(nrow(pop), 0, 0.4))
  smp <- do.call(rbind, lapply(split(pop, pop$dom)[1:24], function(d) d[sample(nrow(d), n_smp), ]))
  smp$wt <- runif(nrow(smp), 0.5, 2)
  list(pop = pop, smp = smp)
}
lgb_fit <- function(d, tr = "no", mse = TRUE, B = 4, leaf = TRUE, ...) {
  o <- options(povmap.leaves_only.leaf_aggregate = leaf); on.exit(options(o))
  suppressMessages(suppressWarnings(povmap::megb(
    fixed = y ~ x1 + x2, smp_data = d$smp, smp_weights = "wt", pop_data = d$pop[, c("dom", "x1", "x2", "w")],
    pop_weights = "w", domains = "dom", transformation = tr, mse = mse, B = B, na.rm = FALSE, seed = 3,
    em_maxit = 6L, gbm_engine = "lightgbm", ...)))
}

test_that("the default engine is LightGBM with random thresholds", {
  skip_on_cran(); skip_if_no_lgb()
  expect_identical(formals(povmap::megb)$gbm_engine, quote(getOption("megb.gbm_engine", "lightgbm")))
  d <- lgb_data()
  r <- withr::with_options(list(megb.gbm_engine = NULL), suppressMessages(suppressWarnings(povmap::megb(
    fixed = y ~ x1 + x2, smp_data = d$smp, pop_data = d$pop[, c("dom", "x1", "x2")], domains = "dom",
    mse = FALSE, seed = 3, em_maxit = 6L))))
  expect_identical(r$gbm_engine, "lightgbm")
  expect_s3_class(r$model, "lgb.Booster")
  expect_match(r$model$save_model_to_string(NULL), "[extra_trees: 1]", fixed = TRUE)
  expect_false(anyNA(r$ind$Mean))
})

test_that("an older fastmegb falls back to xgboost unless LightGBM was asked for", {
  skip_on_cran()
  testthat::local_mocked_bindings(.megb_fastmegb_has_lightgbm = function() FALSE, .package = "povmap")
  expect_message(e <- povmap:::.megb_resolve_engine("lightgbm", explicit = FALSE), "predates")
  expect_identical(e, "xgboost")
  expect_error(povmap:::.megb_resolve_engine("lightgbm", explicit = TRUE), "needs a fastmegb version")
  expect_identical(povmap:::.megb_resolve_engine("xgboost", explicit = TRUE), "xgboost")
})

test_that("the leaves_only bootstrap refits LightGBM leaves, and leaf aggregation matches row prediction", {
  skip_on_cran(); skip_if_no_lgb()
  d <- lgb_data()
  a <- lgb_fit(d, leaf = TRUE)
  b <- lgb_fit(d, leaf = FALSE)
  expect_identical(a$ind, b$ind)
  v <- a$var[[2]]
  expect_true(all(is.finite(v)) && all(v > 0))
  expect_equal(a$var, b$var, tolerance = 1e-6)
})

test_that("the leaves_only bootstrap runs with LightGBM under a log transformation and bagging", {
  skip_on_cran(); skip_if_no_lgb()
  d <- lgb_data()
  r <- lgb_fit(d, tr = "log", n_bag = 2)
  expect_length(r$megb_model$megb_fit$bag_iterations, 2L)
  expect_true(all(is.finite(r$var[[2]])) && all(r$var[[2]] > 0))
})

test_that("a LightGBM fold model read for the bootstrap reproduces its out-of-fold predictions", {
  skip_on_cran(); skip_if_no_lgb()
  d <- lgb_data()
  X <- as.matrix(d$smp[, c("x1", "x2")])
  fit <- fastmegb::megb_fit(log(d$smp$y), X, as.character(d$smp$dom),
                            control = fastmegb::megb_control(keep_fold_models = TRUE, n_bag = 1, em_maxit = 3),
                            seed = 1)
  last <- fit$members[[length(fit$members)]]
  for (k in seq_along(last$fold_models)) {
    fm <- povmap:::.megb_boot_trees(last$fold_models[[k]])
    expect_s3_class(fm, "megb_forest")
    ho <- last$fold_rows[[k]]
    expect_equal(povmap:::.megb_boot_predict(fm, X[ho, , drop = FALSE]), last$oof[ho], tolerance = 1e-10)
  }
})
