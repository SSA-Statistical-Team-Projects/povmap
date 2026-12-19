# xgb(bootstrap_method = "simulation"): draws of the area means given the sample (R/xgb_sim.R).

src <- readLines(test_path("test_xgb_oof_pools.R"))
eval(parse(text = src[seq_len(grep("^cfg_b <-", src))]))

sim_fit <- function(d, ...) {
  a <- utils::modifyList(list(fixed = y ~ x1 + x2, smp_data = d$smp, smp_weights = "wt", pop_data = d$pop,
                              pop_weights = "npop", domains = "dom", sub_domains = "sub", transformation = "arcsin",
                              bootstrap = TRUE, B = 30, L = 10, seed = 11, nrounds = 15, max_depth = 2, eta = 0.3,
                              min_child_weight = 1, subsample = 0.6, colsample_bytree = 0.6), list(...))
  suppressWarnings(suppressMessages(utils::capture.output(res <- do.call(povmap::xgb, a))))
  res
}

test_that("the leaf refresh keeps the booster and is deterministic", {
  skip_if_not_installed("xgboost")
  set.seed(1); X <- matrix(rnorm(600), 200); y <- X[, 1] + rnorm(200)
  p <- list(max_depth = 2, eta = 0.3, subsample = 0.6, nthread = 1)
  b <- xgboost::xgb.train(params = p, data = xgboost::xgb.DMatrix(X, label = y), nrounds = 10, verbose = 0)
  p0 <- predict(b, X); w <- tabulate(sample.int(200, 200, TRUE), 200)
  r1 <- povmap:::.xgb_refresh(b, X, y, w, p, 10); r2 <- povmap:::.xgb_refresh(b, X, y, w, p, 10)
  expect_identical(predict(b, X), p0)
  expect_identical(predict(r1, X), predict(r2, X))
  expect_false(isTRUE(all.equal(predict(r1, X), p0)))
})

test_that("xgb(bootstrap_method = \"simulation\") keeps the point estimate and reports draws around it", {
  skip_if_not_installed("xgboost")
  d <- make_pool_data()
  e <- sim_fit(d, bootstrap_method = "simulation", keep_replicates = TRUE)
  e0 <- sim_fit(d, bootstrap = FALSE)
  expect_identical(e$bootstrap_method, "simulation")
  expect_equal(e$ind$Mean, e0$ind$Mean)
  th <- e$replicates$estimate
  expect_equal(dim(th), c(nrow(e$ind), 30L))
  expect_equal(e$var$Mean, rowMeans((th - e$ind$Mean)^2))
  expect_equal(e$CI$Lower, apply(th, 1, quantile, 0.025, names = FALSE))
  expect_equal(e$sim_diag$shift$Shift, rowMeans(th) - e$ind$Mean)
  expect_true(all(th >= 0 & th <= 1))
  expect_true(all(e$var$Mean > 0))
  expect_identical(sim_fit(d, bootstrap_method = "simulation", keep_replicates = TRUE)$replicates$estimate, th)
  ## EA term and PSUs
  ea <- sim_fit(d, bootstrap_method = "simulation", ea_noise_var = "vy")
  expect_true(ea$sim_diag$ea_term && all(ea$sim_diag$sigma_a2 >= 0))
  expect_false(isTRUE(all.equal(ea$CI, e$CI)))
  d$smp$psu <- d$smp$sub
  expect_identical(sim_fit(d, bootstrap_method = "simulation", psu = "psu")$CI, e$CI)
  expect_true(all(is.finite(sim_fit(d, bootstrap_method = "simulation", transformation = "no")$var$Mean)))
})

test_that("the option's limits are enforced", {
  skip_if_not_installed("xgboost")
  d <- make_pool_data()
  expect_error(sim_fit(d, bootstrap_method = "povmap", ea_noise_var = "vy"), "only with bootstrap_method")
  expect_error(sim_fit(d, bootstrap_method = "simulation", transformation = "log"), "\"no\" and \"arcsin\"")
  expect_error(sim_fit(d, bootstrap_method = "simulation", area_pool = "out_of_fold"), "no residual pools")
  expect_error(sim_fit(d, bootstrap_method = "simulation", gbm_engine = "lightgbm"), "xgboost")
  expect_error(sim_fit(d, bootstrap_method = "simulation", ea_noise_var = "nope"), "column of smp_data")
  d$smp$sub[2] <- d$smp$sub[1]
  expect_error(sim_fit(d, bootstrap_method = "simulation", ea_noise_var = "vy"), "one sample row per census cell")
})

test_that("the simulation is the default only where the EA term can be built", {
  skip_if_not_installed("xgboost")
  d <- make_pool_data()
  a <- list(fixed = y ~ x1 + x2, smp_data = d$smp, smp_weights = "wt", pop_data = d$pop, pop_weights = "npop",
            domains = "dom", sub_domains = "sub", transformation = "arcsin", bootstrap = TRUE, B = 20, L = 10, seed = 11,
            nrounds = 15, max_depth = 2, eta = 0.3, min_child_weight = 1, subsample = 0.6, colsample_bytree = 0.6)
  run <- function(...) { x <- utils::modifyList(a, list(...)); utils::capture.output(r <- do.call(povmap::xgb, x)); r }
  ## with ea_noise_var the default is the simulation
  e <- suppressWarnings(suppressMessages(run(ea_noise_var = "vy")))
  expect_identical(e$bootstrap_method, "simulation")
  expect_identical(e$CI, suppressWarnings(suppressMessages(run(ea_noise_var = "vy", bootstrap_method = "simulation")))$CI)
  ## without it: the out-of-fold bootstrap of earlier versions, with a message
  expect_message(f <- suppressWarnings(run()), "out-of-fold residual bootstrap")
  g <- suppressWarnings(suppressMessages(run(bootstrap_method = "povmap")))
  f$out_call <- g$out_call <- NULL; f$model <- g$model <- NULL
  expect_identical(f, g)
  expect_null(f$bootstrap_method)
  ## calls that do not fit the simulation fall back too
  expect_message(suppressWarnings(run(ea_noise_var = "vy", area_pool = "out_of_fold")), "does not fit it")
  ## no bootstrap: no message
  expect_no_message(suppressWarnings(run(bootstrap = FALSE)))
})

test_that("xgb() runs without smp_weights, as with weights that are all one", {
  skip_if_not_installed("xgboost")
  d <- make_pool_data()
  d$smp$one <- 1
  ## the default uncertainty (the simulation, with the EA term)
  u <- sim_fit(d, smp_weights = NULL, ea_noise_var = "vy")
  o <- sim_fit(d, smp_weights = "one", ea_noise_var = "vy")
  expect_identical(u$bootstrap_method, "simulation")
  expect_identical(u$CI, o$CI)
  expect_identical(u$var, o$var)
  expect_true(all(is.finite(u$var$Mean) & u$var$Mean > 0))
  ## the simulation without the EA term, and the point estimate
  expect_identical(sim_fit(d, smp_weights = NULL, bootstrap_method = "simulation")$CI,
                   sim_fit(d, smp_weights = "one", bootstrap_method = "simulation")$CI)
  expect_identical(sim_fit(d, smp_weights = NULL, bootstrap = FALSE)$ind,
                   sim_fit(d, smp_weights = "one", bootstrap = FALSE)$ind)
  expect_null(u$out_call$smp_weights)
})
