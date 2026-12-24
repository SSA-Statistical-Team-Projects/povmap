# xgb() engine options shared with megb(): gbm_engine, n_bag, early_stopping_rounds, cv_nfold, extra_trees.
#
# From 1.0.8.9014 the default is n_bag = 5 (xgboost). setup-xgb-engine.R sets
# options(xgb.gbm_engine = "xgboost", xgb.n_bag = 1) for the suite, which gives the single xgboost booster of earlier
# versions. Bit-identity of the whole estimates object against dev e544eeb (and of the xgboost settings against
# d6f4fbd) was checked outside the suite (11 calls: default, benchmark with perturbation, transformed interval
# scale, case bootstrap, configs, out-of-fold pools with deflation, no transformation, log, no bootstrap, cpus = 2).
# Here the default call is checked against an explicit default call, and the options are checked to run and behave.

src <- readLines(test_path("test_xgb_oof_pools.R"))
eval(parse(text = src[seq_len(grep("^cfg_b <-", src))]))

eng_hp <- list(nrounds = 15, max_depth = 2, eta = 0.3, min_child_weight = 1, lambda = 1, colsample_bytree = 0.6,
               colsample_bylevel = 1, colsample_bynode = 1, subsample = 0.6)
eng_fit <- function(d, ...) {
  a <- utils::modifyList(c(list(fixed = y ~ x1 + x2, smp_data = d$smp, smp_weights = "wt", pop_data = d$pop,
                                pop_weights = "npop", domains = "dom", sub_domains = "sub", transformation = "arcsin",
                                bootstrap = FALSE, B = 4, L = 10, seed = 11, area_pool = "in_sample"), eng_hp),
                         list(...))
  suppressWarnings(suppressMessages(utils::capture.output(res <- do.call(povmap::xgb, a))))
  res
}
strip <- function(e) { e$out_call <- NULL; e$model <- NULL; e$bag_models <- NULL; e }

test_that("explicit default engine arguments reproduce the plain call and add no fields", {
  skip_if_not_installed("xgboost")
  d <- make_pool_data()
  e0 <- eng_fit(d, bootstrap = TRUE, benchmark = "Mean", benchmark_level = "reg")
  e1 <- eng_fit(d, bootstrap = TRUE, benchmark = "Mean", benchmark_level = "reg", gbm_engine = "xgboost", n_bag = 1,
                early_stopping_rounds = NULL, cv_nfold = 10, extra_trees = FALSE)
  expect_identical(strip(e1), strip(e0))
  expect_true(inherits(e0$model, "xgb.Booster"))
  expect_null(e0$gbm_engine); expect_null(e0$bag_models)
})

test_that("the defaults are xgboost with n_bag = 5", {
  expect_identical(formals(povmap::xgb)$gbm_engine, quote(getOption("xgb.gbm_engine", "xgboost")))
  expect_identical(formals(povmap::xgb)$n_bag, quote(getOption("xgb.n_bag", 5L)))
  skip_if_not_installed("xgboost")
  d <- make_pool_data()
  withr::local_options(xgb.gbm_engine = NULL, xgb.n_bag = NULL)
  e <- eng_fit(d)
  expect_true(inherits(e$model, "xgb.Booster"))
  expect_length(e$bag_models, 5L)
  expect_identical(strip(e), strip(eng_fit(d, gbm_engine = "xgboost", n_bag = 5)))
  ## LightGBM from the option falls back to xgboost only when lightgbm is missing; the argument never does
  expect_identical(povmap:::.xgb_resolve_engine("lightgbm", explicit = TRUE), "lightgbm")
  expect_identical(povmap:::.xgb_resolve_engine("xgboost", explicit = FALSE), "xgboost")
})

test_that("the options xgb.gbm_engine and xgb.n_bag set the defaults", {
  skip_if_not_installed("lightgbm")
  d <- make_pool_data()
  e0 <- eng_fit(d, gbm_engine = "lightgbm", n_bag = 2)
  withr::local_options(xgb.gbm_engine = "lightgbm", xgb.n_bag = 2L)
  e1 <- eng_fit(d)
  expect_identical(strip(e1), strip(e0))
})

test_that("n_bag averages the boosters, keeps the first booster's random-number stream, and is reproducible", {
  skip_if_not_installed("xgboost")
  d <- make_pool_data()
  e1 <- eng_fit(d)
  e3 <- eng_fit(d, n_bag = 3)
  e3b <- eng_fit(d, n_bag = 3)
  expect_identical(strip(e3), strip(e3b))
  expect_length(e3$bag_models, 3L)
  expect_equal(e3$bag_rounds, rep(15L, 3))
  expect_false(isTRUE(all.equal(e3$ind$Mean, e1$ind$Mean)))
  ## the first booster is the n_bag = 1 booster
  X <- as.matrix(d$pop[, c("x1", "x2")])
  expect_identical(predict(e3$bag_models[[1]], X), predict(e1$model, X))
  ## the average of the boosters' predictions is what the point path uses
  avg <- Reduce(`+`, lapply(e3$bag_models, predict, X)) / 3
  fit <- structure(list(models = e3$bag_models), class = "povmap_gb")
  expect_equal(povmap:::.xgb_gb_predict(fit, X), avg)
  ## the random-number state after a bagged fit is that after the first booster
  set.seed(1); f1 <- povmap:::.xgb_gb_train(X[1:200, ], rnorm(200), rep(1, 200), list(nthread = 1, subsample = 0.6), 5,
                                            povmap:::.xgb_gb_spec(n_bag = 1L)); s1 <- .Random.seed
  set.seed(1); f3 <- povmap:::.xgb_gb_train(X[1:200, ], rnorm(200), rep(1, 200), list(nthread = 1, subsample = 0.6), 5,
                                            povmap:::.xgb_gb_spec(n_bag = 3L, extra_trees = FALSE)); s3 <- .Random.seed
  expect_identical(s3, s1)
})

test_that("gbm_engine = \"lightgbm\" runs through every path that fits a booster", {
  skip_if_not_installed("lightgbm")
  d <- make_pool_data()
  e <- eng_fit(d, gbm_engine = "lightgbm", bootstrap = TRUE, benchmark = "Mean", benchmark_level = "reg",
               area_pool = "out_of_fold", sub_pool = "out_of_fold")
  expect_true(inherits(e$model, "lgb.Booster"))
  expect_identical(e$gbm_engine, "lightgbm")
  expect_true(all(is.finite(e$ind$Mean)) && all(e$ind$Mean >= 0 & e$ind$Mean <= 1))
  expect_true(all(is.finite(e$var$Mean)) && all(e$var$Mean > 0))
  ## reproducible from the seed
  e2 <- eng_fit(d, gbm_engine = "lightgbm", bootstrap = TRUE, benchmark = "Mean", benchmark_level = "reg",
                area_pool = "out_of_fold", sub_pool = "out_of_fold")
  expect_identical(strip(e2), strip(e))
  ## differs from xgboost, and extra_trees matters
  ex <- eng_fit(d)
  el <- eng_fit(d, gbm_engine = "lightgbm")
  el0 <- eng_fit(d, gbm_engine = "lightgbm", extra_trees = FALSE)
  expect_false(isTRUE(all.equal(el$ind$Mean, ex$ind$Mean)))
  expect_false(isTRUE(all.equal(el$ind$Mean, el0$ind$Mean)))
  ## case bootstrap and summary
  ec <- eng_fit(d, gbm_engine = "lightgbm", bootstrap = TRUE, bootstrap_type = "case")
  expect_true(all(is.finite(ec$var$Mean)))
  s <- summary(el)
  expect_s3_class(s, "summary.xgb")
})

test_that("configs work with the LightGBM engine", {
  skip_if_not_installed("lightgbm")
  d <- make_pool_data()
  a <- list(fixed = y ~ x1 + x2, smp_data = d$smp, smp_weights = "wt", pop_data = d$pop, pop_weights = "npop",
            domains = "dom", sub_domains = "sub", transformation = "arcsin", bootstrap = TRUE, B = 4, L = 10, seed = 11,
            area_pool = "in_sample", configs = rbind(cfg_a, cfg_b), gbm_engine = "lightgbm")
  suppressWarnings(suppressMessages(utils::capture.output(e <- do.call(povmap::xgb, a))))
  expect_length(e$models, 2L)
  expect_true(all(vapply(e$models, inherits, NA, "lgb.Booster")))
  expect_true(all(is.finite(e$ind$Mean)))
})

test_that("early_stopping_rounds chooses the rounds by domain-fold cross-validation", {
  skip_if_not_installed("xgboost")
  d <- make_pool_data()
  for (engine in c("xgboost", if (requireNamespace("lightgbm", quietly = TRUE)) "lightgbm")) {
    e <- eng_fit(d, gbm_engine = engine, nrounds = 300, eta = 0.3, early_stopping_rounds = 5, cv_nfold = 4, n_bag = 2,
                 bootstrap = TRUE, benchmark = "Mean", benchmark_level = "reg")
    expect_length(e$bag_rounds, 2L)
    expect_true(all(e$bag_rounds >= 1L & e$bag_rounds < 300L))
    expect_true(all(is.finite(e$ind$Mean)) && all(is.finite(e$var$Mean)))
  }
  expect_error(eng_fit(d, early_stopping_rounds = 5, cv_nfold = 40), "exceeds the number of sampled domains")
})

test_that("argument checks", {
  d <- make_pool_data()
  expect_error(eng_fit(d, gbm_engine = "catboost"), "gbm_engine must be")
  expect_error(eng_fit(d, n_bag = 0), "n_bag must be")
  expect_error(eng_fit(d, n_bag = 1.5), "n_bag must be")
  expect_error(eng_fit(d, early_stopping_rounds = 0), "early_stopping_rounds must be")
  expect_error(eng_fit(d, cv_nfold = 1), "cv_nfold must be")
  expect_error(eng_fit(d, extra_trees = NA), "extra_trees must be")
  expect_error(eng_fit(d, n_bag = 2, area_pool = "out_of_fold", pool_tune = list()), "pool_tune")
  skip_if_not_installed("lightgbm")
  expect_error(eng_fit(d, gbm_engine = "lightgbm", tree_method = "hist"), "does not support the parameters: tree_method")
})

test_that("the LightGBM parameters are those fastmegb gives megb() for the same settings", {
  skip_if_not_installed("fastmegb")
  skip_if_not_installed("lightgbm")
  fm <- getFromNamespace(".lgb_params", "fastmegb")
  for (p in list(list(eta = 0.3, max_depth = 2, min_child_weight = 10, subsample = 1, nthread = 1),
                 list(eta = 0.1, max_depth = 6, min_child_weight = 300, subsample = 0.6, colsample_bytree = 0.6,
                      lambda = 2, alpha = 0.5, gamma = 0.1, nthread = 1))) {
    ours <- povmap:::.xgb_lgb_params(p, 42L, TRUE)
    theirs <- fm(c(p, list(extra_trees = TRUE)), 42L)
    expect_equal(ours[order(names(ours))], theirs[order(names(theirs))])
  }
  ## xgboost's per-level and per-node column fractions become LightGBM's per-node fraction
  expect_equal(povmap:::.xgb_lgb_params(list(colsample_bylevel = 0.6, colsample_bynode = 0.5), 1L, TRUE)$feature_fraction_bynode, 0.3)
})
