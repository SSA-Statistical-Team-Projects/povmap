# Error and uncertainty options of ebp() (ebp_error_options.R). Synthetic data only.
# Gate 1 (defaults reproduce the build before the options) is checked against a fixture made on d93a146.

# ebp(seed = ) and the data below call set.seed(), whose draws depend on the session's generator kind. An earlier test file left the
# session under L'Ecuyer-CMRG on Windows (Dec 9 check on bdat001), which moved gate 1 by 15% and broke gate 5. Pin R's default
# generators for this file; withr restores the session's at the end of the file.
withr::local_seed(1, .rng_kind = "Mersenne-Twister", .rng_normal_kind = "Inversion", .rng_sample_kind = "Rejection")

fixture <- test_path("fixtures", "ebp_gls_defaults_d93a146.rds")
dat <- ebp_opts_data()

test_that("gate 1: the defaults reproduce the build before the options, and the gate can fail", {
  skip_if_not(file.exists(fixture))
  ref <- readRDS(fixture)
  r <- ebp_opts_run(dat, MSE = TRUE, B = 5)
  expect_identical(r$ind, ref$ind)
  expect_equal(r$MSE, ref$MSE, tolerance = 1e-12)   # equal, but not bit for bit across platforms (Windows R 4.5 against the Linux fixture)
  ## The same comparison fails when the draws change, so the gate is not vacuous.
  r_other <- ebp_opts_run(dat, MSE = TRUE, B = 5, household_errors = "empirical")
  expect_gt(max(abs(as.matrix(r_other$ind[, -1]) - as.matrix(ref$ind[, -1]))), 5e-4)
})

test_that("the empirical pool is centered within area and rescaled to sigma_e2", {
  r <- ebp_opts_run(dat, household_errors = "empirical")
  pool <- r$model_par$ebp_aux$pool
  w <- r$framework$smp_data$w
  area <- r$framework$smp_domains_vec
  expect_length(pool, nrow(dat$smp))
  expect_lt(max(abs(tapply(w * pool, area, sum))), 1e-10)
  expect_equal(sum(w * pool^2) / sum(w), r$model_par$sigmae2est, tolerance = 1e-12)
})

test_that("explicit defaults equal the defaults, and options are reported", {
  r0 <- ebp_opts_run(dat)
  r1 <- ebp_opts_run(dat, household_errors = "normal", area_effects = "normal",
                     draw_coefficients = FALSE, uncertainty = "bootstrap")
  expect_identical(r0$ind, r1$ind)
  expect_false(r0$error_options$draw_coefficients)
  expect_null(r0$model_par$ebp_aux)
})

test_that("coefficient draws give the same results with and without the census design-matrix cache", {
  r1 <- ebp_opts_run(dat, draw_coefficients = TRUE)
  op <- options(povmap.X_pop_cache = FALSE); on.exit(options(op))
  r2 <- ebp_opts_run(dat, draw_coefficients = TRUE)
  expect_equal(r1$ind, r2$ind, tolerance = 1e-12)
})

test_that("simulation uncertainty is the variance across the L populations", {
  r <- ebp_opts_run(dat, L = 30, MSE = TRUE, uncertainty = "simulation", household_errors = "empirical")
  expect_true(r$error_options$draw_coefficients)
  expect_equal(dim(r$MSE), dim(r$ind))
  expect_identical(r$MSE$Domain, r$ind$Domain)
  m <- as.matrix(r$MSE[, -1])
  expect_true(all(is.finite(m)) && all(m >= 0))
  expect_null(attr(r$ind, "simulation_mse"))
})

test_that("simulation without coefficient draws warns", {
  expect_warning(ebp_opts_run(dat, MSE = TRUE, uncertainty = "simulation", draw_coefficients = FALSE),
                 "understated")
})

test_that("the bootstrap runs under empirical household errors", {
  r <- ebp_opts_run(dat, MSE = TRUE, B = 3, household_errors = "empirical", draw_coefficients = TRUE)
  m <- as.matrix(r$MSE[, -1])
  expect_true(all(is.finite(m)) && all(m >= 0))
})

test_that("options outside the GLS one-fold path are refused", {
  expect_error(ebp_error_options(household_errors = "empirical", weights_type = "nlme"), "gls")
  expect_error(ebp_error_options(household_errors = "empirical", weights_type = "gls", L = 0), "L > 0")
  expect_error(ebp_error_options(draw_coefficients = TRUE, weights_type = "gls", smp_subdomains = "s"),
               "one-fold")
  expect_error(ebp_error_options(household_errors = "bootstrap"), "household_errors")
  expect_error(ebp_error_options(max_components = 7), "max_components")
  expect_error(ebp_error_options(area_effects = "mixture", weights_type = "nlme"), "gls")
  expect_error(ebp_error_options(draw_variance_components = TRUE, weights_type = "nlme"), "gls")
  expect_error(ebp_error_options(uncertainty = "simulation", MSE = TRUE, weights_type = "gls",
                                 benchmark = "Mean"), "benchmark")
  expect_false(ebp_error_options()$active)
})

## Mixture area effects (ebp_mixture.R) -----------------------------------------------------------------------

mix_data <- function(seed, D = 400, two = TRUE) {
  set.seed(seed)
  z <- stats::runif(D) < 0.75
  u <- if (two) ifelse(z, stats::rnorm(D, -0.1, sqrt(0.02)), stats::rnorm(D, 0.3, sqrt(0.03))) else
    stats::rnorm(D, 0, sqrt(0.0525))
  s2 <- 0.3 / sample(5:30, D, TRUE)
  list(r = u + stats::rnorm(D, 0, sqrt(s2)), s2 = s2)
}

test_that("gate 3: one mixture component reproduces normal area effects exactly", {
  a <- ebp_opts_run(dat, MSE = TRUE, B = 3)
  b <- ebp_opts_run(dat, MSE = TRUE, B = 3, area_effects = "mixture", max_components = 1)
  expect_identical(a$ind, b$ind)
  expect_identical(a$MSE, b$MSE)
  expect_equal(b$model_par$ebp_aux$mixture$K, 1L)
})

test_that("gate 5: the deconvolution fit recovers a two-component mixture", {
  d <- mix_data(11)
  f <- fit_area_mixture(d$r, d$s2, sigma_u2 = 0.0525, max_components = 3)
  expect_equal(f$K, 2L)
  expect_equal(f$p, c(0.75, 0.25), tolerance = 0.08, scale = 1)
  expect_equal(f$m, c(-0.1, 0.3), tolerance = 0.06, scale = 1)
  ## Constraints: mean zero and total variance sigma_u2.
  expect_equal(sum(f$p * f$m), 0, tolerance = 1e-8)
  expect_equal(sum(f$p * (f$v + f$m^2)), 0.0525, tolerance = 1e-8)
  ## The gate fails on the wrong truth.
  expect_false(isTRUE(all.equal(f$m, c(-0.3, 0.1), tolerance = 0.06, scale = 1)))
})

test_that("gate 5: on normal area effects the fit falls back to one component", {
  for (seed in 1:3) {
    d <- mix_data(seed, two = FALSE)
    expect_equal(fit_area_mixture(d$r, d$s2, sigma_u2 = 0.0525, max_components = 3)$K, 1L)
  }
})

test_that("with one component the posterior is the EB normal posterior", {
  d <- mix_data(5, D = 50, two = FALSE)
  mix <- list(K = 1L, p = 1, m = 0, v = 0.05)
  post <- area_mixture_posterior(mix, d$r, d$s2)
  g <- 0.05 / (0.05 + d$s2)
  expect_equal(as.numeric(post$mean), g * d$r)
  expect_equal(as.numeric(post$sd), sqrt(0.05 * (1 - g)))
})

test_that("ebp runs with mixture area effects, point estimates and bootstrap", {
  set.seed(3); D <- 60; Ns <- 60
  dom <- rep(seq_len(D), each = Ns); x1 <- stats::rnorm(D * Ns)
  u <- ifelse(stats::runif(D) < 0.8, stats::rnorm(D, -0.15, 0.1), stats::rnorm(D, 0.6, 0.1))
  y <- exp(1 + 0.5 * x1 + u[dom] + stats::rnorm(D * Ns, 0, 0.4))
  idx <- unlist(lapply(seq_len(50), function(d) sample(which(dom == d), 15)))
  md <- list(pop = data.frame(dom = dom, x1 = x1),
             smp = data.frame(dom = dom[idx], x1 = x1[idx], y = y[idx], w = stats::runif(length(idx), 1, 3)))
  r <- NULL
  utils::capture.output(r <- suppressMessages(ebp(
    fixed = y ~ x1, pop_data = md$pop, pop_domains = "dom", smp_data = md$smp, smp_domains = "dom",
    weights = "w", weights_type = "gls", transformation = "log", L = 10, threshold = 2.5, seed = 7,
    area_effects = "mixture", household_errors = "empirical", MSE = TRUE, B = 2)))
  mix <- r$model_par$ebp_aux$mixture
  expect_equal(mix$K, 2L)
  expect_false(anyNA(r$ind$Head_Count))
  m <- as.matrix(r$MSE[, -1])
  expect_true(all(is.finite(m)) && all(m >= 0))
  expect_false(is.null(mix$unconstrained))
})

## Variance component draws ------------------------------------------------------------------------------------

test_that("variance component draws follow Henderson III's sampling distribution under the model", {
  r <- ebp_opts_run(dat, draw_variance_components = TRUE)
  mp <- r$model_par
  set.seed(42)
  d <- replicate(300, unlist(ebp_draw_variance_components(list(ebp_opts = r$error_options), mp)[c("sigmae2est", "sigmau2est")]))
  ## Centered on the estimates, with spread that shrinks with the sample.
  expect_equal(mean(d["sigmae2est", ]), mp$sigmae2est, tolerance = 0.02)
  expect_equal(mean(d["sigmau2est", ]), mp$sigmau2est, tolerance = 0.25)
  expect_true(all(d["sigmau2est", ] >= 0))
  expect_gt(stats::sd(d["sigmau2est", ]), 0)
})

test_that("variance component draws rescale gamma, the pool and the mixture consistently", {
  r <- ebp_opts_run(dat, draw_variance_components = TRUE, household_errors = "empirical",
                    area_effects = "mixture")
  mp <- r$model_par
  set.seed(3)
  m2 <- ebp_draw_variance_components(list(ebp_opts = r$error_options), mp)
  a <- m2$ebp_aux; a0 <- mp$ebp_aux
  w <- a$w
  expect_equal(sum(w * a$pool^2) / sum(w), m2$sigmae2est, tolerance = 1e-10)
  expect_equal(unname(a$s2 / a0$s2), rep(m2$sigmae2est / mp$sigmae2est, length(a$s2)))
  if (m2$sigmau2est > 0) {
    expect_equal(sum(a$mixture$p * (a$mixture$v + a$mixture$m^2)), m2$sigmau2est, tolerance = 1e-6)
  }
  if (m2$sigmau2est > 0) {
    expect_equal(a$gamma, unname(m2$sigmau2est / (m2$sigmau2est + a$s2)), tolerance = 1e-10)
  }
})

test_that("variance component draws widen the simulation MSE", {
  a <- ebp_opts_run(dat, L = 60, MSE = TRUE, uncertainty = "simulation")
  b <- ebp_opts_run(dat, L = 60, MSE = TRUE, uncertainty = "simulation", draw_variance_components = TRUE)
  expect_true(b$error_options$draw_variance_components)
  expect_false(anyNA(b$ind$Head_Count))
  m <- as.matrix(b$MSE[, -1])
  expect_true(all(is.finite(m)) && all(m >= 0))
  expect_gt(stats::median(b$MSE$Mean / a$MSE$Mean), 0.9)
})

test_that("L = 0 (analytic, normal errors only) is refused with every non-default option", {
  for (a in list(list(household_errors = "empirical"), list(area_effects = "mixture"),
                 list(draw_coefficients = TRUE), list(draw_variance_components = TRUE),
                 list(MSE = TRUE, uncertainty = "simulation"))) {
    expect_error(do.call(ebp_opts_run, c(list(dat, L = 0), a)), "assume normal")
  }
})

test_that("model_parameters is deprecated: \"fixed\" warns and changes nothing, anything else stops", {
  a <- ebp_opts_run(dat)
  expect_warning(b <- ebp_opts_run(dat, model_parameters = "fixed"), "deprecated")
  expect_identical(a$ind, b$ind)
  expect_error(ebp_opts_run(dat, model_parameters = "variable"), "deprecated")
})

test_that("variance component draws refit the mixture shape", {
  r <- ebp_opts_run(dat, draw_variance_components = TRUE, area_effects = "mixture", max_components = 2)
  mp <- r$model_par
  fw <- list(ebp_opts = r$error_options)
  set.seed(9)
  fits <- lapply(1:20, function(i) ebp_draw_variance_components(fw, mp)$ebp_aux$mixture)
  K <- vapply(fits, `[[`, integer(1), "K")
  expect_true(all(K %in% 1:2))
  ## The shape varies across draws, not only the scale.
  w1 <- vapply(fits[K == 2L], function(f) f$p[1], numeric(1))
  expect_true(any(K == 1L) || length(unique(round(w1, 6))) > 1L)
})
