# Internal: the EA term of ebp's parametric bootstrap for EA-level data (ebp(ea_noise_var = ), opt-in, 14 Dec 2026).
#
# On EA-level data each unit is an EA and its response is the EA's direct estimate. The fitted unit error
# variance sigma_e^2 then holds two parts, the between-EA variance sigma_a^2 and the household sampling noise
# s_j^2 of each direct estimate. A census EA's true value has no sampling noise. The default bootstrap draws
# every census EA's truth error with variance sigma_e^2, so the truth is too dispersed and the MSE too large.
#
# With the EA term:
#  - every census EA (a population row, or the rows that share an ea_id) gets a truth error a_j ~ N(0, sigma_a^2);
#  - every sample row gets a_j + h_j, h_j ~ N(0, s_j^2). For a sample row whose ea_id is in the population, a_j is
#    that census EA's error, so the bootstrap sample and the truth share it. Other sample rows draw their own a_j.
# sigma_a^2 is estimated by ML from the fit's marginal residuals y_j - x_j'beta, under a random intercept by area
# with error variance sigma_a^2 + s_j^2 (.megb_ea_sigma2(), unweighted), or set with ea_var.
# Point estimates are unchanged. Without ea_noise_var the bootstrap is the default one, draw for draw.
#
# With uncertainty = "simulation" (17 Dec 2026) the EA term acts on the L Monte Carlo populations instead.
# Census EAs draw their household error term with variance sigma_a^2, not sigma_e^2. The in-sample shrinkage
# (gamma) still uses the full sigma_e^2, because the sample rows do carry the noise. The simulated mean then
# changes, so the point estimates change too (the back-transformation is nonlinear). sigma_a^2 is set up from
# the point fit before the Monte Carlo loop. A variance-component draw scales it by drawn sigma_e^2 / fitted
# sigma_e^2. Census EAs are drawn independently of the sample, as in the usual EBP, so ea_id only groups
# population rows into EAs here.

# Internal: settings the EA term does not support.
.ebp_check_ea_setting <- function(ea_on, MSE, boot_type, smp_subdomains, pop_subdomains, MSE_pop_weights,
                                  household_errors, uncertainty) {
  if (!ea_on) return(invisible(TRUE))
  why <- c(if (!isTRUE(MSE)) "MSE = TRUE",
           if (identical(uncertainty, "bootstrap") && !identical(boot_type, "parametric")) "boot_type = \"parametric\"",
           if (!is.null(smp_subdomains) || !is.null(pop_subdomains)) "a one-fold model (no subdomains)",
           if (!is.null(MSE_pop_weights)) "MSE_pop_weights = NULL",
           if (!identical(household_errors, "normal")) "household_errors = \"normal\"")
  if (length(why)) stop("ea_noise_var needs ", paste(why, collapse = ", "), ".")
  invisible(TRUE)
}

# Internal: everything the bootstrap needs, from the framework (rows sorted and NA-free) and the point fit.
.ebp_ea_setup <- function(framework, point_estim, ea_noise_var, ea_id, ea_var) {
  smp <- framework$smp_data; pop <- framework$pop_data
  n_smp <- framework$N_smp; n_pop <- framework$N_pop
  s2 <- if (is.character(ea_noise_var)) as.numeric(smp[[ea_noise_var]]) else rep(as.numeric(ea_noise_var), n_smp)
  if (length(s2) != n_smp || anyNA(s2) || any(s2 < 0)) stop("ea_noise_var must give one non-negative value per sample row.")
  if (is.null(ea_var)) {
    r <- as.numeric(point_estim$model_par$e0)
    if (length(r) != n_smp) stop("ea_noise_var: the fit's residuals do not line up with the sample rows.")
    fit <- .megb_ea_sigma2(r, framework$smp_domains_vec, s2)
    sigma_a2 <- fit$sigma_a2; su2 <- fit$sigma_u2; src <- "estimated"
  } else {
    sigma_a2 <- as.numeric(ea_var); su2 <- NA_real_; src <- "ea_var"
  }
  if (is.null(ea_id)) {
    pop_ea <- seq_len(n_pop); n_ea <- n_pop; smp_match <- rep(NA_integer_, n_smp)
  } else {
    lev <- sort(unique(as.character(pop[[ea_id]])))
    pop_ea <- match(as.character(pop[[ea_id]]), lev); n_ea <- length(lev)
    sid <- as.character(smp[[ea_id]])
    if (anyDuplicated(sid[!is.na(sid)]))
      stop("ea_id: each sampled EA must be one sample row (an EA-level model). Some ea_id values repeat in smp_data.")
    smp_match <- match(sid, lev)
  }
  list(sigma_a2 = sigma_a2, s2 = s2, source = src, sigma_u2_ea_fit = su2, pop_ea = pop_ea, n_ea = n_ea,
       sigmae2_fit = as.numeric(point_estim$model_par$sigmae2est),
       smp_match = smp_match, n_ea_pop = n_ea, n_sampled_ea_matched = sum(!is.na(smp_match)))
}

# Internal: the bootstrap sample's unit errors, a_j + h_j. a_ea: the census EA errors of this replicate.
.ebp_ea_sample_errors <- function(ea, a_ea) {
  n <- length(ea$s2)
  a <- stats::rnorm(n, 0, sqrt(ea$sigma_a2))
  m <- which(!is.na(ea$smp_match))
  if (length(m) && !is.null(a_ea)) a[m] <- a_ea[ea$smp_match[m]]
  a + stats::rnorm(n, 0, sqrt(ea$s2))
}

# Internal: uncertainty = "simulation". The household error term of one Monte Carlo population, one N(0, sigma_a^2)
# draw per census EA. scale is drawn sigma_e^2 / fitted sigma_e^2 under draw_variance_components, otherwise 1.
.ebp_ea_census_errors <- function(ea, scale = 1) {
  stats::rnorm(ea$n_ea, 0, sqrt(ea$sigma_a2 * scale))[ea$pop_ea]
}
