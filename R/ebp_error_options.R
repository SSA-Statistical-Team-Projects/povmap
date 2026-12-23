## ebp_error_options.R -- error and uncertainty options of ebp() on the GLS path.
##
## Standard EBP and semi-parametric EBP are settings of the same call. With every option at its default nothing in
## this file runs, and ebp() draws exactly the random numbers it drew before, so its results are unchanged.
##
##   household_errors          "normal" or "empirical". Empirical errors are drawn from the GLS residuals, centered
##                              within area and rescaled to Henderson's sigma_e2.
##   household_error_draws     "equal" (default) or "weighted". The probabilities with which the empirical pool is
##                              drawn. The pool is centered and rescaled with the same probabilities, so that the
##                              errors actually drawn have mean zero and variance sigma_e2. "equal" draws each sampled
##                              household with equal probability and centers on unweighted area means, as Stata sae
##                              and the paper's semi-parametric estimator (ell_core_e7.R) do. "weighted" draws in
##                              proportion to the fitted survey weights and centers on weighted area means.
##   area_effects              "normal" or "mixture". The mixture (ebp_mixture.R) is fitted to the area-mean residuals
##                              with each area's sampling noise treated as known, constrained to mean zero and total
##                              variance sigma_u2. A fit that selects one component is the normal model, drawn exactly
##                              as the normal model is drawn.
##   draw_coefficients         TRUE draws beta from N(beta hat, gls_vcov) in every Monte Carlo population, and
##                              recomputes the in-sample area effects from the drawn beta.
##   insample_area_effects     "recompute" (default) or "hold". Under "hold" a coefficient draw shifts only X beta
##                              and the in-sample area-effect means stay at their fitted values, as in the paper's
##                              ELL arm (ell_core.R) and semi-parametric arm (ell_core_e7.R).
##   draw_variance_components  TRUE draws sigma_e2 and sigma_u2 in every Monte Carlo population from their sampling
##                              distribution under the fitted model. A new sample outcome is generated on the sample's
##                              own X, weights and areas, under the error options set, and Henderson III is refitted.
##                              gamma and the pool scale follow the drawn values. Under area_effects = "mixture" the
##                              mixture is refitted to each simulated sample, so its shape is drawn as well.
##   uncertainty               "bootstrap" (parametric bootstrap, generated under the options above) or
##                              "simulation" (variance of each indicator across the L Monte Carlo populations).

# Argument checks. Returns the resolved options, with active = TRUE when any of them departs from the default path.
ebp_error_options <- function(household_errors = "normal", area_effects = "normal", max_components = 2L,
                              draw_coefficients = NULL, draw_variance_components = FALSE,
                              uncertainty = "bootstrap", insample_area_effects = "recompute",
                              household_error_draws = "equal",
                              weights_type = NULL, L = 50, MSE = FALSE,
                              boot_type = "parametric", smp_subdomains = NULL, pop_subdomains = NULL,
                              MSE_pop_weights = NULL, data.table = FALSE, benchmark = NULL) {
  one_of <- function(x, name, values) {
    if (!(is.character(x) && length(x) == 1L && x %in% values)) {
      stop(name, " must be one of ", paste0("\"", values, "\"", collapse = ", "), ".", call. = FALSE)
    }
  }
  one_of(household_errors, "household_errors", c("normal", "empirical"))
  one_of(area_effects, "area_effects", c("normal", "mixture"))
  one_of(uncertainty, "uncertainty", c("bootstrap", "simulation"))
  one_of(insample_area_effects, "insample_area_effects", c("recompute", "hold"))
  one_of(household_error_draws, "household_error_draws", c("equal", "weighted"))
  if (!(is.numeric(max_components) && length(max_components) == 1L && max_components %in% 1:4)) {
    stop("max_components must be a whole number from 1 to 4.", call. = FALSE)
  }
  if (!(is.logical(draw_variance_components) && length(draw_variance_components) == 1L &&
        !is.na(draw_variance_components))) {
    stop("draw_variance_components must be TRUE or FALSE.", call. = FALSE)
  }
  if (is.null(draw_coefficients)) draw_coefficients <- identical(uncertainty, "simulation")
  if (!(is.logical(draw_coefficients) && length(draw_coefficients) == 1L && !is.na(draw_coefficients))) {
    stop("draw_coefficients must be TRUE, FALSE or NULL.", call. = FALSE)
  }

  active <- !identical(household_errors, "normal") || !identical(area_effects, "normal") ||
    isTRUE(draw_coefficients) || isTRUE(draw_variance_components) ||
    (isTRUE(MSE) && identical(uncertainty, "simulation"))

  if (active) {
    where <- "household_errors, area_effects, draw_coefficients, draw_variance_components and uncertainty = \"simulation\""
    if (!identical(weights_type, "gls")) stop(where, " need weights_type = \"gls\".", call. = FALSE)
    if (L < 1) stop(where, " need Monte Carlo draws, L > 0. L = 0 uses analytic formulas that assume ",
                    "normal household errors and normal area effects.", call. = FALSE)
    if (!is.null(smp_subdomains) || !is.null(pop_subdomains)) {
      stop(where, " are available only for the one-fold model.", call. = FALSE)
    }
    if (!is.null(MSE_pop_weights)) stop(where, " cannot be combined with MSE_pop_weights.", call. = FALSE)
    if (isTRUE(data.table)) stop(where, " need data.table = FALSE.", call. = FALSE)
  }
  if (isTRUE(MSE) && identical(uncertainty, "simulation")) {
    if (L < 2) stop("uncertainty = \"simulation\" needs L of at least 2.", call. = FALSE)
    if (!is.null(benchmark)) {
      stop("uncertainty = \"simulation\" cannot be combined with benchmark.", call. = FALSE)
    }
    if (!isTRUE(draw_coefficients)) {
      warning("uncertainty = \"simulation\" without draw_coefficients measures no parameter uncertainty, ",
              "so the MSE is understated.", call. = FALSE)
    }
  }
  list(household_errors = household_errors, area_effects = area_effects,
       max_components = as.integer(max_components), draw_coefficients = draw_coefficients,
       draw_variance_components = draw_variance_components, uncertainty = uncertainty,
       insample_area_effects = insample_area_effects, household_error_draws = household_error_draws,
       active = active)
}

ebp_opts_active <- function(framework) isTRUE(framework$ebp_opts$active)

# Everything the options need from the sample, computed once per fit. Stored in model_par$ebp_aux.
#   pool    household residuals y - X beta, centered within area and rescaled so that their variance is sigma_e2,
#           both under the probabilities the pool is drawn with (household_error_draws). Under "equal" every
#           unweighted area mean of the pool is zero, and under "weighted" every weighted area mean.
#   pool_prob  NULL under "equal" draws. Under "weighted" the draw probabilities, the fitted weights over their sum.
#   y, X, w, idx, gamma, vcov_chol   what a coefficient draw needs to recompute the in-sample area effects.
ebp_opts_aux <- function(framework, fixed, transformation_par, model_par) {
  d <- transformation_par$transformed_data
  y <- d[[all.vars(fixed)[1]]]
  X <- model.matrix(fixed, d)
  w <- if (is.null(framework$weights)) rep(1, length(y)) else d[[framework$weights]]
  area <- as.character(framework$smp_domains_vec)
  idx <- split(seq_along(area), factor(area, levels = unique(area)))
  aux <- list(y = y, X = X, w = w, idx = idx, gamma = model_par$gls_gamma, area = area,
              area_id = match(area, unique(area)))
  ## Each sampled area's noise variance, sigma_e2 sum(w^2) / sum(w)^2, the term that enters gamma.
  aux$s2 <- vapply(idx, function(ix) model_par$sigmae2est * sum(w[ix]^2) / sum(w[ix])^2, numeric(1))

  if (identical(framework$ebp_opts$area_effects, "mixture")) {
    res <- as.numeric(y - X %*% model_par$betas)
    aux$rbar <- area_wmean(res, w, idx)
    aux$mixture <- fit_area_mixture(r = aux$rbar, s2 = aux$s2, sigma_u2 = model_par$sigmau2est,
                                    max_components = framework$ebp_opts$max_components)
    aux$mixture$unconstrained <- tryCatch({
      u <- fit_area_mixture(r = aux$rbar, s2 = aux$s2, sigma_u2 = model_par$sigmau2est,
                            max_components = framework$ebp_opts$max_components, constrain = FALSE)
      u[c("K", "p", "m", "v", "loglik", "bic")]
    }, error = function(e) NULL)
  }

  if (identical(framework$ebp_opts$household_errors, "empirical")) {
    ## Centering and rescaling use the probabilities of the draws. With equal-probability draws and weighted
    ## centering (povmap 1.0.8.9021 and earlier) the drawn errors did not have mean zero, which shifted every
    ## simulated income and biased poverty rates (about -1 point in the paper's MEX2020 cell).
    weighted <- identical(framework$ebp_opts$household_error_draws, "weighted")
    cw <- if (weighted) w else rep(1, length(y))
    res <- as.numeric(y - X %*% model_par$betas)
    pool <- numeric(length(res))
    for (ix in idx) pool[ix] <- res[ix] - sum(cw[ix] * res[ix]) / sum(cw[ix])
    v <- sum(cw * pool^2) / sum(cw)
    if (!(v > 0)) stop("household_errors = \"empirical\": the within-area residuals are all zero.", call. = FALSE)
    aux$pool <- pool * sqrt(model_par$sigmae2est / v)
    aux$pool_prob <- if (weighted) w / sum(w) else NULL
  }
  if (isTRUE(framework$ebp_opts$draw_coefficients)) {
    V <- model_par$gls_vcov
    R <- tryCatch(chol(V), error = function(e) NULL)
    if (is.null(R)) {
      ## Not positive definite to machine precision: use the symmetric square root of its non-negative part.
      ev <- eigen((V + t(V)) / 2, symmetric = TRUE)
      R <- t(ev$vectors %*% diag(sqrt(pmax(ev$values, 0)), length(ev$values)))
    }
    aux$vcov_chol <- R
  }
  aux
}

# One coefficient draw from N(beta hat, gls_vcov).
ebp_draw_beta <- function(model_par) {
  R <- model_par$ebp_aux$vcov_chol
  as.numeric(model_par$betas) + as.numeric(crossprod(R, rnorm(ncol(R))))
}

# gen_model for coefficients beta and the variance components in model_par: the in-sample area effects
# gamma times the area-mean residual, mu, and sigmav2est = sigma_u2 (1 - gamma).
# Under insample_area_effects = "hold" the in-sample area-effect means stay at their fitted values (those in the
# gen_model passed in) and mu is shifted by X_pop (beta - beta hat) only, exactly as ell_core.R does. With the
# variance components held too, sigmav2est also stays at its fitted value.
ebp_update_gen_model <- function(framework, model_par, gen_model, beta, fixed) {
  aux <- model_par$ebp_aux
  X_pop <- framework$X_pop_cache
  if (is.null(X_pop)) {
    ## Built as gen_model() builds it when the cache is off.
    pd <- framework$pop_data
    pd[[paste0(fixed[2])]] <- seq_len(nrow(pd))
    X_pop <- model.matrix(fixed, pd)
  }
  if (identical(framework$ebp_opts$insample_area_effects, "hold")) {
    beta_hat <- as.numeric(gen_model$betas)
    gen_model$mu <- gen_model$mu + X_pop %*% (beta - beta_hat)
    gen_model$mu_fixed <- X_pop %*% beta
    gen_model$betas <- beta
    if (isTRUE(framework$ebp_opts$draw_variance_components)) {
      gen_model$sigmav2est <- model_par$sigmau2est * (1 - aux$gamma)
    }
    return(gen_model)
  }
  res <- as.numeric(aux$y - aux$X %*% beta)
  rbar <- area_wmean(res, aux$w, aux$idx)
  re_smp <- aux$gamma * rbar
  re_full <- numeric(length(framework$dist_obs_dom))
  re_full[framework$dist_obs_dom] <- re_smp
  gen_model$betas <- beta
  gen_model$rand_eff <- re_full
  gen_model$rbar_smp <- rbar
  gen_model$sigmav2est <- model_par$sigmau2est * (1 - aux$gamma)
  gen_model$mu_fixed <- X_pop %*% beta
  gen_model$mu <- gen_model$mu_fixed + rep(re_full, framework$n_pop)
  gen_model
}

# One coefficient draw. Returns gen_model with beta, the in-sample area effects and mu recomputed from the draw.
ebp_draw_coefficients <- function(framework, model_par, gen_model, fixed) {
  ebp_update_gen_model(framework, model_par, gen_model, ebp_draw_beta(model_par), fixed)
}

# One draw of the variance components. A sample outcome y* = X beta hat + u* + e* is generated on the sample's own
# design under the options set (u* normal or from the mixture, e* normal or from the pool), and Henderson III is
# refitted to it. The draw has the estimator's own finite-sample distribution, with its weighting, its correlation
# between the two components, and its truncation at zero. Returns model_par with sigma_e2, sigma_u2, gamma, the
# noise variances s2, the pool and the mixture scaled to the drawn values. The mixture's shape is kept.
ebp_draw_variance_components <- function(framework, model_par) {
  aux <- model_par$ebp_aux
  D <- length(aux$idx); n <- length(aux$y)
  mix <- aux$mixture
  u <- if (!is.null(mix) && mix$K > 1L) draw_mixture_marginal(mix, D) else
    rnorm(D, 0, sqrt(model_par$sigmau2est))
  e <- ebp_unit_errors(framework, model_par, n)
  ystar <- as.numeric(aux$X %*% model_par$betas) + u[aux$area_id] + e
  H <- henderson3_gls(ystar, aux$X, aux$w, aux$area)
  se <- max(H$sigma2ech, 1e-12 * model_par$sigmae2est)
  su <- H$sigma2eta
  gamma <- if (su > 0) H$gamma else { su <- 0; rep(0, D) }
  fe <- se / model_par$sigmae2est
  aux$gamma <- gamma
  aux$s2 <- aux$s2 * fe
  if (!is.null(aux$pool)) aux$pool <- aux$pool * sqrt(fe)
  if (!is.null(mix)) {
    ## The mixture is refitted to the simulated sample, with the drawn sigma_u2 as its total variance, so the draw
    ## carries the uncertainty in its shape (weights, means and number of components), not only in its scale.
    rbar_star <- area_wmean(ystar - as.numeric(aux$X %*% model_par$betas), aux$w, aux$idx)
    aux$mixture <- fit_area_mixture(r = rbar_star, s2 = aux$s2, sigma_u2 = su,
                                    max_components = framework$ebp_opts$max_components)
  }
  model_par$sigmae2est <- se
  model_par$sigmau2est <- su
  model_par$ebp_aux <- aux
  model_par
}

# Household errors and area effects of one Monte Carlo population under the options. The random numbers are drawn
# in the order errors_gen() draws them: household errors, then out-of-sample areas, then in-sample areas.
errors_gen_opts <- function(framework, model_par, gen_model) {
  ea <- framework$ea_term
  epsilon <- if (!is.null(ea) && identical(framework$ebp_opts$uncertainty, "simulation")) {
    ## ebp(ea_noise_var) with uncertainty = "simulation": census EA errors with sigma_a^2 only (R/ebp_ea_term.R).
    .ebp_ea_census_errors(ea, scale = if (ea$sigmae2_fit > 0) model_par$sigmae2est / ea$sigmae2_fit else 1)
  } else if (identical(framework$ebp_opts$household_errors, "empirical")) {
    NULL   # drawn after the area effects, below
  } else {
    rnorm(framework$N_pop, 0, sqrt(model_par$sigmae2est))
  }
  vu <- vector(length = framework$N_pop)
  mix <- model_par$ebp_aux$mixture
  if (!is.null(mix) && mix$K > 1L) {
    ## Out-of-sample areas draw from the fitted mixture. In-sample areas draw their whole effect from the posterior,
    ## a mixture again. gen_model$mu already holds gamma times the area-mean residual, so that part is subtracted.
    aux <- model_par$ebp_aux
    rbar <- if (is.null(gen_model$rbar_smp)) aux$rbar else gen_model$rbar_smp
    vu[!framework$obs_dom] <- rep(draw_mixture_marginal(mix, framework$N_dom_unobs),
                                  framework$n_pop[!framework$dist_obs_dom])
    u_smp <- draw_mixture_posterior(area_mixture_posterior(mix, rbar, aux$s2))
    vu[framework$obs_dom] <- rep(u_smp - gen_model$rand_eff[framework$dist_obs_dom],
                                 framework$n_pop[framework$dist_obs_dom])
  } else {
  vu[!framework$obs_dom] <- rep(rnorm(framework$N_dom_unobs, 0, sqrt(model_par$sigmau2est)),
                                framework$n_pop[!framework$dist_obs_dom])
  vu[framework$obs_dom] <- rep(rnorm(rep(1, framework$N_dom_smp), 0, sqrt(gen_model$sigmav2est)),
                               framework$n_pop[framework$dist_obs_dom])
  }
  ## Empirical household errors are drawn after the area effects. ell_core_e7.R (the paper's semi-parametric loop)
  ## draws in this order, after N_pop normals that it discards. Its results are reproduced draw for draw when those
  ## normals are drawn before this function runs (tests/testthat/test_ebp_error_options.R).
  if (is.null(epsilon)) epsilon <- ebp_pool_draw(model_par$ebp_aux, framework$N_pop)
  list(epsilon = epsilon, vu = vu, eta = NULL)
}

# n draws from the empirical pool, with replacement, with the probabilities the pool was centered and rescaled under.
ebp_pool_draw <- function(aux, n) {
  pool <- aux$pool
  pool[sample.int(length(pool), n, replace = TRUE, prob = aux$pool_prob)]
}

# Weighted mean of x within each area of idx.
area_wmean <- function(x, w, idx) vapply(idx, function(ix) sum(w[ix] * x[ix]) / sum(w[ix]), numeric(1),
                                         USE.NAMES = FALSE)

# Area effects of a bootstrap superpopulation, one per population area, under the options.
ebp_superpop_area_effects <- function(framework, model_par) {
  mix <- model_par$ebp_aux$mixture
  if (!is.null(mix) && mix$K > 1L) draw_mixture_marginal(mix, framework$N_dom_pop) else
    rnorm(framework$N_dom_pop, 0, sqrt(model_par$sigmau2est))
}

# Household errors for a bootstrap superpopulation or bootstrap sample of size n, under the options.
ebp_unit_errors <- function(framework, model_par, n) {
  if (identical(framework$ebp_opts$household_errors, "empirical")) {
    ebp_pool_draw(model_par$ebp_aux, n)
  } else {
    rnorm(n, 0, sqrt(model_par$sigmae2est))
  }
}
