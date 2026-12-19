# megb() with one covariate. Before 1.0.8.9027 it stopped in megb_em(), where the one-column covariate
# frame collapsed to a vector ("'.' in formula and no 'data' argument"). With xgboost 3.x the xgboost
# engine also stopped in xgb.importance(), which fails on a booster with a single feature.
.one_cov_data <- function() {
  set.seed(21)
  D <- 24; n_pop <- 40; n_smp <- 10
  pop <- data.frame(dom = factor(rep(sprintf("d%02d", 1:D), each = n_pop)), x1 = rnorm(D * n_pop),
                    g = factor(sample(c("a", "b", "c"), D * n_pop, TRUE)))
  pop$y <- 1 + 0.8 * pop$x1 + 0.5 * (pop$g == "b") + rnorm(D, 0, 0.4)[as.integer(pop$dom)] + rnorm(nrow(pop), 0, 0.6)
  smp <- do.call(rbind, lapply(split(pop, pop$dom)[1:18], function(d) d[sample(nrow(d), n_smp), ]))
  list(pop = pop[, c("dom", "x1", "g")], smp = smp)
}

.one_cov_fit <- function(fixed, engine, mse = FALSE) {
  d <- .one_cov_data()
  suppressMessages(suppressWarnings(povmap::megb(
    fixed = fixed, smp_data = d$smp, pop_data = d$pop, domains = "dom", mse = mse, B = 3, seed = 4,
    gbm_engine = engine, gradient_params = list(eta = 0.3, max_depth = 2, nrounds = 20, nthread = 1),
    tune = FALSE, em_maxit = 3, cv_nfold = 3, bootstrap_cores = 1)))
}

test_that("megb() fits a model with one numeric covariate (lightgbm, with the bootstrap)", {
  skip_on_cran(); skip_if_not_installed("fastmegb"); skip_if_not_installed("lightgbm")
  m <- .one_cov_fit(y ~ x1, "lightgbm", mse = TRUE)
  expect_equal(nrow(m$ind), 24L)
  expect_true(all(is.finite(m$ind$Mean)))
  expect_true(all(is.finite(m$MSE$Mean)))
})

test_that("megb() fits a model with one numeric covariate (xgboost)", {
  skip_on_cran(); skip_if_not_installed("fastmegb"); skip_if_not_installed("xgboost")
  m <- .one_cov_fit(y ~ x1, "xgboost")
  expect_equal(nrow(m$ind), 24L)
  expect_true(all(is.finite(m$ind$Mean)))
})

test_that("megb() fits a model whose one covariate is a factor", {
  skip_on_cran(); skip_if_not_installed("fastmegb"); skip_if_not_installed("lightgbm")
  m <- .one_cov_fit(y ~ g, "lightgbm")
  expect_equal(nrow(m$ind), 24L)
  expect_true(all(is.finite(m$ind$Mean)))
})

test_that("the xgboost importance falls back only for a single feature", {
  skip_if_not_installed("xgboost")
  set.seed(2)
  y <- rnorm(100)
  b1 <- xgboost::xgb.train(params = list(nthread = 1, max_depth = 2),
                           data = xgboost::xgb.DMatrix(matrix(rnorm(100), ncol = 1, dimnames = list(NULL, "x1")), label = y),
                           nrounds = 3)
  imp1 <- povmap:::get_feature_importance("xgboost", b1)
  expect_identical(as.character(imp1$Feature), "x1")
  expect_equal(imp1$Gain, 1)
  b2 <- xgboost::xgb.train(params = list(nthread = 1, max_depth = 2),
                           data = xgboost::xgb.DMatrix(matrix(rnorm(200), ncol = 2, dimnames = list(NULL, c("x1", "x2"))), label = y),
                           nrounds = 3)
  expect_identical(povmap:::get_feature_importance("xgboost", b2), xgboost::xgb.importance(model = b2))
  expect_error(povmap:::.xgb_importance_one_feature(b2, simpleError("original")), "original")
})
