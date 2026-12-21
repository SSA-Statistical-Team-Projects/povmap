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

test_that("the empirical pool is centered and rescaled under the probabilities it is drawn with", {
  ## Default: equal-probability draws, so unweighted area means are zero and the unweighted mean square is sigma_e2.
  r <- ebp_opts_run(dat, household_errors = "empirical")
  pool <- r$model_par$ebp_aux$pool
  w <- r$framework$smp_data$w
  area <- r$framework$smp_domains_vec
  expect_length(pool, nrow(dat$smp))
  expect_identical(r$error_options$household_error_draws, "equal")
  expect_null(r$model_par$ebp_aux$pool_prob)
  expect_lt(max(abs(tapply(pool, area, mean))), 1e-10)
  expect_equal(mean(pool^2), r$model_par$sigmae2est, tolerance = 1e-12)
  ## The weighted area means are not zero, so weighted centering would have left a nonzero mean under equal draws.
  expect_gt(abs(mean(pool - ave(pool * w, area, FUN = sum) / ave(w, area, FUN = sum))), 1e-4)

  ## Weighted draws: weighted area means are zero, the weighted mean square is sigma_e2, and the draw probabilities
  ## are the weights.
  rw <- ebp_opts_run(dat, household_errors = "empirical", household_error_draws = "weighted")
  pw <- rw$model_par$ebp_aux$pool
  expect_lt(max(abs(tapply(w * pw, area, sum))), 1e-10)
  expect_equal(sum(w * pw^2) / sum(w), rw$model_par$sigmae2est, tolerance = 1e-12)
  expect_equal(rw$model_par$ebp_aux$pool_prob, w / sum(w))
  expect_false(isTRUE(all.equal(r$ind, rw$ind)))
})

test_that("household_error_draws is checked and changes nothing under normal errors", {
  expect_error(ebp_error_options(household_error_draws = "pps"), "household_error_draws")
  a <- ebp_opts_run(dat, draw_coefficients = TRUE)
  b <- ebp_opts_run(dat, draw_coefficients = TRUE, household_error_draws = "weighted")
  expect_identical(a$ind, b$ind)
})

test_that("pool draws follow the draw probabilities: the drawn errors have mean about zero", {
  r <- ebp_opts_run(dat, household_errors = "empirical", household_error_draws = "weighted")
  aux <- r$model_par$ebp_aux
  set.seed(11); e <- ebp_pool_draw(aux, 4e5)
  expect_lt(abs(mean(e)), 4 * sqrt(r$model_par$sigmae2est / 4e5))
  expect_equal(var(e), r$model_par$sigmae2est, tolerance = 0.02)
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
  expect_equal(mean(a$pool^2), m2$sigmae2est, tolerance = 1e-10)   # equal-probability draws, the default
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

## insample_area_effects = "hold" ------------------------------------------------------------------------------

## The ELL loop of the paper's ell_core.R, written against povmap's own functions: each replication draws beta from
## N(beta hat, gls_vcov), shifts mu by X_pop (beta - beta hat), and runs one Monte Carlo population with the
## in-sample area effects held at their fitted values.
ell_reference <- function(f, pop, smp, thr, R) {
  fw <- framework_ebp(fixed = f, pop_data = pop, pop_domains = "dom", pop_subdomains = NULL, smp_data = smp,
    smp_domains = "dom", smp_subdomains = NULL, threshold = thr, custom_indicator = NULL, na.rm = TRUE,
    aggregate_to = NULL, weights = "w", pop_weights = NULL, MSE_pop_weights = NULL, weights_type = "gls",
    benchmark_level = NULL, benchmark_weights = "w", nlme_maxiter = 1000, nlme_tolerance = 1e-6, nlme_opt = "nlminb",
    nlme_optimmethod = "BFGS", nlme_method = "REML", nlme_mstol = 1e-7, nlme_returnobject = FALSE,
    nlme_msmaxiter = 1000, rescale_weights = TRUE, model_parameters = "fixed", data.table = FALSE,
    indicators = "Head_Count")
  fw$gls_error_var <- "henderson"
  lam <- optimal_parameter(generic_opt = generic_opt, fixed = f, smp_data = fw$smp_data, smp_domains = fw$smp_domains,
                           transformation = "no", interval = "default", framework = fw)
  tp <- data_transformation(fixed = f, smp_data = fw$smp_data, transformation = "no", lambda = lam)
  est <- model_par_gls(framework = fw, fixed = f, transformation_par = tp, error_var = "henderson")
  gp <- gen_model(model_par = est, fixed = f, framework = fw, dep_var = tp$transformed_data[[all.vars(f)[1]]])
  for (nm in c("rand_eff", "betas", "sigmau2est", "sigmae2est", "e0", "e1", "e2", "gamma", "gamma_sub")) est[[nm]] <- gp[[nm]]
  pd <- fw$pop_data; pd[[paste0(f[2])]] <- seq_len(nrow(pd)); Xp <- model.matrix(f, pd)
  bh <- as.numeric(est$betas); Rt <- chol(est$gls_vcov)
  M <- NULL
  for (r in seq_len(R)) {
    g <- gp
    g$mu <- gp$mu + Xp %*% (bh + as.numeric(t(Rt) %*% rnorm(length(bh))) - bh)
    p <- monte_carlo(mixed_model = NULL, transformation = "no", transformation_par = tp, L = 1L, framework = fw,
                     lambda = lam, shift = tp$shift, model_par = est, gen_model = g, fixed = f, Ydump = NULL)
    M <- cbind(M, p$Head_Count)
  }
  m <- rowMeans(M)
  data.frame(Domain = as.character(p$Domain), Head_Count = m, MSE_Head_Count = rowSums((M - m)^2) / (R - 1))
}

test_that("hold: coefficient draws reproduce the ELL loop of the paper (ell_core.R), and recompute does not", {
  smp <- dat$smp; smp$ly <- log(smp$y)
  f <- ly ~ x1 + x2; thr <- log(2.5); R <- 20
  set.seed(4242); ref <- ell_reference(f, dat$pop, smp, thr, R)
  run <- function(iae) {
    set.seed(4242)
    out <- NULL
    utils::capture.output(out <- suppressWarnings(suppressMessages(ebp(
      fixed = f, pop_data = dat$pop, pop_domains = "dom", smp_data = smp, smp_domains = "dom", weights = "w",
      rescale_weights = TRUE, weights_type = "gls", transformation = "no", threshold = thr, L = R, MSE = TRUE,
      seed = NULL, indicators = "Head_Count", uncertainty = "simulation", draw_coefficients = TRUE,
      insample_area_effects = iae))))
    out
  }
  h <- run("hold"); rc <- run("recompute")
  m <- match(ref$Domain, as.character(h$ind$Domain))
  expect_lt(max(abs(h$ind$Head_Count[m] - ref$Head_Count)), 1e-12)
  expect_lt(max(abs(h$MSE$Head_Count[m] - ref$MSE_Head_Count)), 1e-12)
  ## The same comparison fails with the area effects recomputed, so the gate is not vacuous.
  expect_gt(max(abs(rc$ind$Head_Count[m] - ref$Head_Count)), 5e-4)
  expect_identical(h$error_options$insample_area_effects, "hold")
})

test_that("hold changes nothing without coefficient draws", {
  a <- ebp_opts_run(dat, household_errors = "empirical")
  b <- ebp_opts_run(dat, household_errors = "empirical", insample_area_effects = "hold")
  expect_identical(a$ind, b$ind)
  expect_error(ebp_error_options(insample_area_effects = "fixed"), "insample_area_effects")
})

test_that("hold runs with empirical errors, the mixture and variance component draws", {
  r <- ebp_opts_run(dat, MSE = TRUE, uncertainty = "simulation", household_errors = "empirical",
                    area_effects = "mixture", draw_variance_components = TRUE, insample_area_effects = "hold")
  expect_false(anyNA(r$ind$Head_Count))
  m <- as.matrix(r$MSE[, -1])
  expect_true(all(is.finite(m)) && all(m >= 0))
})

## Semi-parametric gate: povmap against the paper's ell_core_e7.R loop --------------------------------------------

## The loop of ell_core_e7.R (errors = "empirical", centring = "unweighted", beta_draw = TRUE), written against
## povmap's own functions. The pool is y - X beta hat, centered on unweighted area means and rescaled by its unweighted
## mean square (ewv_pool, line 71). Each replication draws beta, shifts mu by X_pop (beta - beta hat), calls
## errors_gen() (N_pop normals that are then discarded, then the area effects with the in-sample ones held), and
## replaces epsilon by equal-probability pool draws.
e7_reference <- function(f, pop, smp, thr, R, centring = "unweighted") {
  fw <- framework_ebp(fixed = f, pop_data = pop, pop_domains = "dom", pop_subdomains = NULL, smp_data = smp,
    smp_domains = "dom", smp_subdomains = NULL, threshold = thr, custom_indicator = NULL, na.rm = TRUE,
    aggregate_to = NULL, weights = "w", pop_weights = NULL, MSE_pop_weights = NULL, weights_type = "gls",
    benchmark_level = NULL, benchmark_weights = "w", nlme_maxiter = 1000, nlme_tolerance = 1e-6, nlme_opt = "nlminb",
    nlme_optimmethod = "BFGS", nlme_method = "REML", nlme_mstol = 1e-7, nlme_returnobject = FALSE,
    nlme_msmaxiter = 1000, rescale_weights = TRUE, model_parameters = "fixed", data.table = FALSE,
    indicators = "Head_Count")
  fw$gls_error_var <- "henderson"
  lam <- optimal_parameter(generic_opt = generic_opt, fixed = f, smp_data = fw$smp_data, smp_domains = fw$smp_domains,
                           transformation = "no", interval = "default", framework = fw)
  tp <- data_transformation(fixed = f, smp_data = fw$smp_data, transformation = "no", lambda = lam)
  est <- model_par_gls(framework = fw, fixed = f, transformation_par = tp, error_var = "henderson")
  dep <- tp$transformed_data[[all.vars(f)[1]]]
  gp <- gen_model(model_par = est, fixed = f, framework = fw, dep_var = dep)
  ## ewv_pool() and line 71 of ell_core_e7.R
  X <- model.matrix(f, fw$smp_data); r <- as.numeric(dep) - as.numeric(X %*% as.numeric(est$betas))
  dom <- as.character(fw$smp_domains_vec); wt <- fw$smp_data$w
  cw <- if (centring == "weighted") wt else rep(1, length(r))
  am <- tapply(cw * r, dom, sum) / tapply(cw, dom, sum); pe <- r - as.numeric(am[dom])
  m0 <- mean(pe); pe <- pe * sqrt(est$sigmae2est / mean((pe - m0)^2))
  pd <- fw$pop_data; pd[[paste0(f[2])]] <- seq_len(nrow(pd)); Xp <- model.matrix(f, pd)
  bh <- as.numeric(est$betas); Rt <- chol(est$gls_vcov)
  fz <- fw$pop_domains_vec
  M <- NULL
  for (i in seq_len(R)) {
    g <- gp
    g$mu <- gp$mu + Xp %*% (bh + as.numeric(t(Rt) %*% rnorm(length(bh))) - bh)
    e <- errors_gen(framework = fw, model_par = est, gen_model = g)
    e$epsilon <- pe[sample.int(length(pe), fw$N_pop, replace = TRUE)]
    y <- prediction_y(transformation = "no", lambda = lam, shift = tp$shift, errors_gen = e, gen_model = g,
                      framework = fw, fixed = f)
    M <- cbind(M, as.numeric(tapply(y < thr, fz, mean)))
  }
  m <- rowMeans(M)
  data.frame(Domain = levels(fz), Head_Count = m, MSE_Head_Count = rowSums((M - m)^2) / (R - 1))
}

## ebp() with draws, centering and rescaling unweighted, area effects held, and N_pop normals drawn and discarded
## at the start of each population (the shim that the server gate uses too).
e7_povmap_run <- function(f, smp, thr, R, shim = TRUE, ...) {
  ns <- asNamespace("povmap")
  if (shim) {
    suppressMessages(trace("errors_gen_opts", where = ns, print = FALSE,
                           tracer = quote(invisible(rnorm(framework$N_pop)))))
    on.exit(suppressMessages(untrace("errors_gen_opts", where = ns)), add = TRUE)
  }
  set.seed(4243)
  out <- NULL
  utils::capture.output(out <- suppressWarnings(suppressMessages(ebp(
    fixed = f, pop_data = dat$pop, pop_domains = "dom", smp_data = smp, smp_domains = "dom", weights = "w",
    rescale_weights = TRUE, weights_type = "gls", transformation = "no", threshold = thr, L = R, MSE = TRUE,
    seed = NULL, indicators = "Head_Count", uncertainty = "simulation", draw_coefficients = TRUE,
    household_errors = "empirical", ...))))
  out
}

test_that("semi-parametric gate: unweighted draws, centering and rescaling with held area effects reproduce ell_core_e7.R", {
  smp <- dat$smp; smp$ly <- log(smp$y)
  f <- ly ~ x1 + x2; thr <- log(2.5); R <- 20
  set.seed(4243); ref <- e7_reference(f, dat$pop, smp, thr, R)
  h <- e7_povmap_run(f, smp, thr, R, insample_area_effects = "hold")
  m <- match(ref$Domain, as.character(h$ind$Domain))
  expect_lt(max(abs(h$ind$Head_Count[m] - ref$Head_Count)), 1e-12)
  expect_lt(max(abs(h$MSE$Head_Count[m] - ref$MSE_Head_Count)), 1e-12)
  ## The gate can fail. Each of these departs from e7 in one respect and misses by more than 0.0005.
  gap <- function(x) max(abs(x$ind$Head_Count[m] - ref$Head_Count))
  expect_gt(gap(e7_povmap_run(f, smp, thr, R, insample_area_effects = "recompute")), 5e-4)
  expect_gt(gap(e7_povmap_run(f, smp, thr, R, insample_area_effects = "hold", household_error_draws = "weighted")),
            5e-4)
  ## e7 with weighted centring but equal-probability draws (what povmap did before): the reference itself moves.
  set.seed(4243); ref_w <- e7_reference(f, dat$pop, smp, thr, R, centring = "weighted")
  expect_gt(max(abs(ref_w$Head_Count - ref$Head_Count)), 5e-4)
})

## Zero population weights --------------------------------------------------------------------------------------

test_that("zero population weights are allowed, negative ones are refused, and all-zero domains warn", {
  pop <- dat$pop
  set.seed(5); pop$pw <- rbinom(nrow(pop), 1, 0.7) * runif(nrow(pop), 1, 2)
  run <- function(p, ...) {
    out <- NULL
    utils::capture.output(out <- suppressMessages(ebp(
      fixed = y ~ x1 + x2, pop_data = p, pop_domains = "dom", smp_data = dat$smp, smp_domains = "dom",
      weights = "w", weights_type = "gls", transformation = "log", L = 10, threshold = 2.5, seed = 7,
      pop_weights = "pw", ...)))
    out
  }
  r <- run(pop, MSE = TRUE, B = 3)
  expect_true(all(is.finite(as.matrix(r$ind[, -1]))))
  expect_true(all(is.finite(as.matrix(r$MSE[, -1]))))
  r2 <- run(pop, MSE = TRUE, household_errors = "empirical", uncertainty = "simulation",
            insample_area_effects = "hold")
  expect_true(all(is.finite(r2$ind$Head_Count)))
  ## Zero-weight households are simulated (same draws) but not counted: the same call with their weights at 1e-300
  ## gives the same head counts.
  pt <- pop; pt$pw[pt$pw == 0] <- 1e-300
  r3 <- run(pt, MSE = TRUE, household_errors = "empirical", uncertainty = "simulation",
            insample_area_effects = "hold")
  expect_equal(r3$ind$Head_Count, r2$ind$Head_Count, tolerance = 1e-12)
  pz <- pop; pz$pw[pz$dom == 1] <- 0
  expect_warning(run(pz), "only zero weights")
  pn <- pop; pn$pw[1] <- -1
  expect_error(run(pn), "Negative weights")
})
