# Checks for the merged paper build (glst + glsh + glsa + glstfhg + the gls2 covariance).
# They need no Bank data. The gates against the stored paper outputs run on the server.

if (!exists("eusilcA_smp")) data("eusilcA_smp", package = "povmap", envir = environment())
if (!exists("eusilcA_pop")) data("eusilcA_pop", package = "povmap", envir = environment())

fx <- eqIncome ~ gender + eqsize + cash + self_empl + unempl_ben + age_ben + surv_ben +
  sick_ben + dis_ben + rent + fam_allow + house_allow + cap_inv + tax_adj

run_gls <- function(...) {
  suppressWarnings(suppressMessages(ebp(
    fixed = fx, pop_data = eusilcA_pop, pop_domains = "district",
    smp_data = eusilcA_smp, smp_domains = "district", weights = "weight",
    weights_type = "gls", seed = 100, indicators = c("Mean", "Head_Count"), ...)))
}

test_that("gls_beta gives the same beta with and without the covariance", {
  d <- eusilcA_smp; y <- d$eqIncome; X <- model.matrix(fx, d); w <- d$weight
  H <- henderson3_gls(y, X, w, as.character(d$district))
  se <- rep(H$sigma2ech, length(y))
  b0 <- gls_beta(y, X, w, H$idx, se, H$sigma2eta)
  b1 <- gls_beta(y, X, w, H$idx, se, H$sigma2eta, vcov = TRUE)
  expect_identical(b1$beta, b0)
  expect_equal(dim(b1$vcov), c(ncol(X), ncol(X)))
  expect_equal(b1$vcov, t(b1$vcov))
  expect_true(all(diag(b1$vcov) > 0))
})

test_that("ebp with weights_type gls returns gls_vcov by default", {
  e <- run_gls(L = 5)
  expect_false(anyNA(e$ind$Mean))
  expect_true(is.matrix(e$model_par$gls_vcov))
  expect_equal(nrow(e$model_par$gls_vcov), length(e$model_par$betas))
})

test_that("an area-only model works, covariance included", {
  d <- eusilcA_smp; w <- d$weight; a <- as.character(d$district)
  X2 <- cbind(1, ave(d$eqsize, d$district))
  H <- henderson3_gls(d$eqIncome, X2, w, a)
  b <- gls_beta(d$eqIncome, X2, w, H$idx, rep(H$sigma2ech, nrow(d)), H$sigma2eta, vcov = TRUE)
  expect_true(is.finite(H$sigma2ech) && is.finite(H$sigma2eta))
  expect_true(all(is.finite(b$vcov)))
})

test_that("gls_negative_var accepts truncate and redraw only", {
  expect_error(run_gls(L = 2, gls_negative_var = "none"), "truncate")
  e <- run_gls(L = 2, MSE = TRUE, B = 2, gls_negative_var = "redraw")
  expect_false(anyNA(e$MSE$Mean))
})

test_that("a negative area variance is truncated to zero", {
  set.seed(3)
  d <- eusilcA_smp; d$eqIncome <- rnorm(nrow(d))
  fw <- list(weights = "weight", smp_domains_vec = d$district,
             dist_obs_dom = rep(TRUE, length(unique(d$district))))
  mp <- model_par_gls(fw, fx, list(transformed_data = d))
  if (mp$gls_s2eta_raw < 0) {
    expect_equal(mp$sigmau2est, 0)
    expect_true(all(mp$gls_gamma == 0))
  } else {
    succeed()
  }
})

test_that("the glsh caches do not change the numbers", {
  e1 <- run_gls(L = 5, MSE = TRUE, B = 3)
  old <- options(povmap.X_pop_cache = FALSE, povmap.h3_cache = FALSE)
  on.exit(options(old))
  e2 <- run_gls(L = 5, MSE = TRUE, B = 3)
  expect_identical(e1$ind, e2$ind)
  expect_identical(e1$MSE, e2$MSE)
})

test_that("the arcsin mean is the exact formula", {
  mu <- c(0.5, 0.2, 0.5, 1.2); v <- c(0.05, 0.1, 0.2, 0.3)
  expect_equal(expected_untransformed_mean(mu, v, "arcsin", NULL),
               0.5 - 0.5 * cos(2 * mu) * exp(-2 * v))
  set.seed(7)
  mc <- vapply(seq_along(mu), function(i) mean(sin(rnorm(1e6, mu[i], sqrt(v[i])))^2), 0)
  expect_lt(max(abs(expected_untransformed_mean(mu, v, "arcsin", NULL) - mc)), 2e-3)
})
