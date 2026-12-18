testthat::skip_if_not_installed("fastmegb")
# ci_scale with transformation = "no": "truncated" cuts the interval at the bounds of the outcome, "logit" builds it on the
# logit scale. Neither changes the estimates or the variance.
test_that("ci_scale truncates or builds the interval on the logit scale", {
  skip_on_cran(); skip_if_not_installed("xgboost")
  set.seed(46)
  D <- 30; n_pop <- 25; n_smp <- 6
  pop <- data.frame(dom = factor(rep(sprintf("d%02d", 1:D), each = n_pop)), x1 = rnorm(D * n_pop), x2 = runif(D * n_pop))
  pop$y <- as.numeric(stats::plogis(-2.5 + 0.8 * pop$x1 + rnorm(D, 0, 0.6)[as.integer(pop$dom)]) > runif(nrow(pop)))
  smp <- do.call(rbind, lapply(split(pop, pop$dom)[1:24], function(d) d[sample(nrow(d), n_smp), ]))
  gp <- list(eta = 0.3, max_depth = 2, nrounds = 20, nthread = 1)
  fit <- function(sc, type = "var", data = smp, ci = "basic") suppressMessages(suppressWarnings(povmap::megb(
    fixed = y ~ x1 + x2, smp_data = data, pop_data = pop[, c("dom", "x1", "x2")], domains = "dom", mse = TRUE, B = 8,
    seed = 3, gradient_params = gp, tune = FALSE, em_maxit = 3, cv_nfold = 4, mse_type = type, ci_type = ci, ci_scale = sc)))
  o <- fit("original"); tr <- fit("truncated"); lg <- fit("logit")
  expect_identical(o$ind, tr$ind); expect_identical(o$var, tr$var)
  expect_identical(o$ind, lg$ind); expect_identical(o$var, lg$var)
  expect_equal(tr$CI$Lower, pmax(o$CI$Lower, 0))
  expect_equal(tr$CI$Upper, pmin(o$CI$Upper, 1))
  expect_true(all(lg$CI$Lower > 0 & lg$CI$Upper < 1))
  expect_true(all(lg$CI$Lower <= pmax(lg$ind$Mean, 1e-4) + 1e-12 & lg$CI$Upper >= pmin(lg$ind$Mean, 1 - 1e-4) - 1e-12))
  expect_error(fit("logit", "mse", ci = "normal"), "needs ci_type")
  s2 <- smp; s2$y <- s2$y * 3
  expect_error(fit("logit", data = s2), "outcome in \\[0, 1\\]")
})
