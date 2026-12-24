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

test_that("draws are unconditional by default, and sim_condition = TRUE conditions sampled domains (19 Dec)", {
  skip_if_not_installed("xgboost")
  d <- make_pool_data()
  for (ea in list(NULL, "vy")) {
    u <- sim_fit(d, bootstrap_method = "simulation", ea_noise_var = ea, keep_replicates = TRUE)
    u2 <- sim_fit(d, bootstrap_method = "simulation", ea_noise_var = ea, keep_replicates = TRUE, sim_condition = FALSE)
    c1 <- sim_fit(d, bootstrap_method = "simulation", ea_noise_var = ea, keep_replicates = TRUE, sim_condition = TRUE)
    expect_identical(u$replicates$estimate, u2$replicates$estimate)
    expect_false(u$sim_diag$condition); expect_true(c1$sim_diag$condition)
    unsampled <- !as.character(u$ind$Domain) %in% d$smp$dom
    expect_true(any(unsampled) && !all(unsampled))
    ## the point estimate and the unsampled domains' draws do not depend on the setting
    expect_equal(u$ind$Mean, c1$ind$Mean)
    expect_identical(u$replicates$estimate[unsampled, ], c1$replicates$estimate[unsampled, ])
    expect_identical(u$CI[unsampled, ], c1$CI[unsampled, ])
    ## the variance components do not depend on it either: they come from the out-of-fold residuals
    expect_identical(u$sim_diag$sigma_u2, c1$sim_diag$sigma_u2)
    expect_identical(u$sim_diag$mu, c1$sim_diag$mu)
    ## sampled domains do
    expect_false(isTRUE(all.equal(u$replicates$estimate[!unsampled, ], c1$replicates$estimate[!unsampled, ])))
    expect_true(all(u$var$Mean > 0))
  }
  expect_error(sim_fit(d, bootstrap_method = "simulation", sim_condition = NA), "sim_condition must be TRUE or FALSE")
  expect_error(sim_fit(d, bootstrap_method = "simulation", sim_detail = "yes"), "sim_detail must be TRUE or FALSE")
})

test_that("sim_detail adds diagnostic detail without changing the draws", {
  skip_if_not_installed("xgboost")
  d <- make_pool_data()
  for (cond in c(FALSE, TRUE)) {
    e <- sim_fit(d, bootstrap_method = "simulation", ea_noise_var = "vy", sim_condition = cond)
    e1 <- sim_fit(d, bootstrap_method = "simulation", ea_noise_var = "vy", sim_condition = cond, sim_detail = TRUE)
    expect_null(e$sim_diag$detail)
    expect_identical(e1$CI, e$CI)
    det <- e1$sim_diag$detail
    expect_equal(nrow(det$rows), nrow(d$smp)); expect_equal(nrow(det$cells), nrow(d$pop))
    expect_true(all(det$rows$cell %in% det$cells$cell))
    expect_equal(det$rows$s2, d$smp$vy[match(det$rows$cell, d$smp$sub)])
    expect_length(e1$sim_diag$mu, 30L)
    ## the base of the draws is the point fit everywhere when unconditional, and for unsampled cells always
    smp_cell <- det$cells$domain %in% d$smp$dom
    if (!cond) expect_false(any(is.na(det$cells$base)))
    expect_true(all(is.finite(det$cells$base[!smp_cell])))
  }
  b0 <- sim_fit(d, bootstrap_method = "simulation", ea_noise_var = "vy", sim_detail = TRUE)$sim_diag$detail$cells
  b1 <- sim_fit(d, bootstrap_method = "simulation", ea_noise_var = "vy", sim_condition = TRUE, sim_detail = TRUE)$sim_diag$detail$cells
  smp_cell <- b0$domain %in% d$smp$dom
  expect_identical(b0$base[!smp_cell], b1$base[!smp_cell])
  expect_false(isTRUE(all.equal(b0$base[smp_cell], b1$base[smp_cell])))
})

test_that("with n_bag > 1 the draws refresh the first booster only, so they move around Mean as with n_bag = 1", {
  skip_if_not_installed("xgboost")
  d <- make_pool_data()
  e1 <- sim_fit(d, bootstrap_method = "simulation", ea_noise_var = "vy", transformation = "no", n_bag = 1, keep_replicates = TRUE)
  e3 <- sim_fit(d, bootstrap_method = "simulation", ea_noise_var = "vy", transformation = "no", n_bag = 3, keep_replicates = TRUE)
  expect_false(isTRUE(all.equal(e3$ind$Mean, e1$ind$Mean)))
  expect_equal(e3$replicates$estimate - e3$ind$Mean, e1$replicates$estimate - e1$ind$Mean, tolerance = 1e-10)
  expect_equal(e3$var$Mean, e1$var$Mean, tolerance = 1e-10)
})

test_that("simulation draws are the same on cpus workers, and the EA likelihood's compiled sums equal tapply()", {
  skip_if_not_installed("xgboost")
  ## group sums: tapply(x, f, sum) to the last bit
  set.seed(9); f <- factor(sample(c("b", "a", "c", "d"), 500, TRUE)); X <- cbind(rnorm(500), rexp(500), rnorm(500)^2 * 1e6)
  G <- povmap:::group_sums_cpp(X, as.integer(f), nlevels(f))
  for (j in 1:3) expect_identical(G[, j], as.numeric(tapply(X[, j], f, sum)))
  ## the draws on two workers
  skip_on_cran()
  skip_on_os("windows")
  skip_if(exists(".__DEVTOOLS__", envir = asNamespace("povmap"), inherits = FALSE), "povmap is loaded from source")
  d <- make_pool_data()
  a <- sim_fit(d, bootstrap_method = "simulation", ea_noise_var = "vy", keep_replicates = TRUE, B = 6)
  b <- sim_fit(d, bootstrap_method = "simulation", ea_noise_var = "vy", keep_replicates = TRUE, B = 6, cpus = 2)
  expect_identical(b$replicates$estimate, a$replicates$estimate)
  expect_identical(b$CI, a$CI); expect_identical(b$var, a$var)
})
