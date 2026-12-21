# Parameter draws for the Fay-Herriot model (fh_draws.R). eusilcA aggregates, with 10 areas made out of sample.

if (!exists("eusilcA_popAgg")) data("eusilcA_popAgg", package = "povmap", envir = environment())
if (!exists("eusilcA_smpAgg")) data("eusilcA_smpAgg", package = "povmap", envir = environment())

fh_draws_data <- function() {
  cd <- combine_data(pop_data = eusilcA_popAgg, pop_domains = "Domain", smp_data = eusilcA_smpAgg,
                     smp_domains = "Domain")
  set.seed(1)
  out <- sample(which(!is.na(cd$Mean)), 10)
  cd$Mean[out] <- NA; cd$MTMED[out] <- NA
  cd
}
cd_fh <- fh_draws_data()
fh_mean <- function(...) suppressMessages(suppressWarnings(fh(fixed = Mean ~ cash + self_empl, vardir = "Var_Mean",
  combined_data = cd_fh, domains = "Domain", method = "reml", MSE = TRUE, ...)))

test_that("with both draws off fh() is unchanged", {
  a <- fh_mean()
  b <- fh_mean(draw_coefficients = FALSE, draw_variance_components = FALSE, L = 50)
  expect_identical(a$ind, b$ind)
  expect_identical(a$MSE, b$MSE)
  expect_null(a$model$draws)
})

test_that("coefficient draws give the EBLUP and about its analytic MSE without a transformation", {
  a <- fh_mean()
  d <- fh_mean(draw_coefficients = TRUE, L = 3000)
  o <- d$ind$Out == 1
  ## Point: the mean of the draws is the EBLUP up to Monte Carlo error.
  z <- (d$ind$FH - a$ind$FH) / sqrt(d$MSE$FH / 3000)
  expect_lt(max(abs(z)), 5)
  ## MSE: the draws measure g1 + g2, the analytic MSE adds 2 g3, so the ratio is a little below one.
  r_in <- stats::median(d$MSE$FH[!o] / a$MSE$FH[!o]); r_out <- stats::median(d$MSE$FH[o] / a$MSE$FH[o])
  expect_gt(r_in, 0.85); expect_lt(r_in, 1.05)
  expect_gt(r_out, 0.85); expect_lt(r_out, 1.05)
  expect_identical(d$method$MSE_method, "parameter draws")
  expect_true(d$model$draws$draw_coefficients)
  ## Without coefficient draws the in-sample MSE is about g1 alone, and the comparison fails.
  g <- fh_mean(draw_coefficients = FALSE, draw_variance_components = TRUE, L = 3000)
  expect_lt(stats::median(g$MSE$FH[o] / d$MSE$FH[o]), 0.97)
})

test_that("sigma_u2 draws come from its sampling distribution and are never negative", {
  d <- fh_mean(draw_coefficients = TRUE, draw_variance_components = TRUE, L = 400)
  s <- d$model$draws$sigmau2
  expect_length(s, 400)
  expect_true(all(s >= 0))
  expect_gt(stats::sd(s), 0)
  expect_equal(mean(s), d$model$variance, tolerance = 0.15)
})

test_that("arcsin draws are back-transformed draw by draw and stay in [0, 1]", {
  d <- suppressMessages(suppressWarnings(fh(fixed = MTMED ~ cash + age_ben + rent + house_allow,
    vardir = "Var_MTMED", combined_data = cd_fh, domains = "Domain", method = "ml", transformation = "arcsin",
    backtransformation = "bc", eff_smpsize = "n", MSE = TRUE, draw_coefficients = TRUE, L = 200)))
  expect_true(all(d$ind$FH >= 0 & d$ind$FH <= 1))
  expect_true(all(is.finite(d$MSE$FH) & d$MSE$FH >= 0))
})

test_that("draws are refused where they are not defined", {
  expect_error(fh_mean(draw_coefficients = TRUE, L = 1), "at least 2")
  expect_error(fh_mean(draw_coefficients = NA), "TRUE or FALSE")
  expect_error(fh_draw_options(TRUE, FALSE, 100, "me", "no", "no"), "method")
  expect_error(fh_draw_options(TRUE, FALSE, 100, "reml", "spatial", "no"), "correlation")
})
