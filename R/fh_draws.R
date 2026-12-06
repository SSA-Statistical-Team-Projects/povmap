## fh_draws.R -- parameter draws for the Fay-Herriot model (fh(draw_coefficients, draw_variance_components)).
##
## Parameter uncertainty is treated as in ebp(uncertainty = "simulation"). Each of L draws takes
##   sigma_u2, when draw_variance_components = TRUE, from its sampling distribution under the fitted model. A new
##            vector of direct estimates X beta hat + u* + e* is generated with u* ~ N(0, sigma_u2) and
##            e* ~ N(0, psi), and sigma_u2 is re-estimated by the same method and interval as the fit.
##   beta,     when draw_coefficients = TRUE, from N(beta hat, (X' V^-1 X)^-1), the covariance at the fitted sigma_u2.
## It then draws each area's true value on the model scale. A sampled area draws from its posterior,
## N(gamma y + (1 - gamma) x beta, gamma psi) with gamma = sigma_u2 / (sigma_u2 + psi). Any other area draws from
## N(x beta, sigma_u2). Each draw is back-transformed to the original scale (sin^2 under arcsin, exp under log).
## The point estimate is the mean over the L draws, and the MSE the variance over the draws (divisor L - 1).
## With both draws off nothing in this file runs, and fh() is unchanged.

fh_draw_options <- function(draw_coefficients, draw_variance_components, L, method, correlation, transformation) {
  for (a in list(list(draw_coefficients, "draw_coefficients"), list(draw_variance_components, "draw_variance_components"))) {
    if (!(is.logical(a[[1]]) && length(a[[1]]) == 1L && !is.na(a[[1]]))) stop(a[[2]], " must be TRUE or FALSE.", call. = FALSE)
  }
  active <- isTRUE(draw_coefficients) || isTRUE(draw_variance_components)
  if (active) {
    where <- "draw_coefficients and draw_variance_components"
    if (!(is.numeric(L) && length(L) == 1L && L >= 2 && L == round(L))) {
      stop(where, " need L, the number of draws, to be a whole number of at least 2.", call. = FALSE)
    }
    if (!identical(correlation, "no")) stop(where, " are available only with correlation = \"no\".", call. = FALSE)
    if (method %in% c("me", "reblup", "reblupbc")) {
      stop(where, " are not available with method = \"", method, "\".", call. = FALSE)
    }
    if (!(transformation %in% c("no", "log", "arcsin"))) {
      stop(where, " need transformation = \"no\", \"log\" or \"arcsin\".", call. = FALSE)
    }
  }
  active
}

# Model matrix of the areas without a direct estimate, built as eblup_FH() builds it but without drawing a number.
fh_pred_X <- function(framework, combined_data) {
  pred_data_tmp <- combined_data[framework$obs_dom == FALSE, , drop = FALSE]
  pred_data_tmp <- data.frame(pred_data_tmp, helper = 0)
  f <- framework$formula
  f[[2]] <- quote(helper)
  makeXY(formula = f, data = pred_data_tmp)$x
}

fh_back <- function(theta, transformation) {
  switch(transformation,
         no = theta,
         log = exp(theta),
         arcsin = sin(pmin(pmax(theta, 0), pi / 2))^2)
}

# The L draws. Returns the point estimates, the MSEs and the drawn sigma_u2, in the row order of combined_data.
fh_parameter_draws <- function(framework, combined_data, sigmau2, eblup, method, interval, transformation,
                               draw_coefficients, draw_variance_components, L) {
  X <- framework$model_X; y <- framework$direct; psi <- framework$vardir
  m <- length(y); obs <- framework$obs_dom
  beta_hat <- as.numeric(eblup$coefficients$coefficients)
  Rb <- chol(eblup$beta_vcov)
  Xo <- if (all(obs)) NULL else fh_pred_X(framework, combined_data)
  mu_hat <- as.numeric(X %*% beta_hat)
  n_out <- sum(!obs)
  draws <- matrix(NA_real_, length(obs), L)
  su_draws <- numeric(L)
  for (l in seq_len(L)) {
    su <- sigmau2
    if (isTRUE(draw_variance_components)) {
      fw_l <- framework
      fw_l$direct <- mu_hat + rnorm(m, 0, sqrt(sigmau2)) + rnorm(m, 0, sqrt(psi))
      su <- wrapper_estsigmau2(framework = fw_l, method = method, interval = interval)
      if (is.list(su)) su <- su$sigmau2
      su <- max(as.numeric(su), 0)
    }
    b <- if (isTRUE(draw_coefficients)) beta_hat + as.numeric(crossprod(Rb, rnorm(length(beta_hat)))) else beta_hat
    g <- su / (su + psi)
    theta_in <- rnorm(m, g * y + (1 - g) * as.numeric(X %*% b), sqrt(g * psi))
    theta <- numeric(length(obs))
    theta[obs] <- theta_in
    if (n_out > 0) theta[!obs] <- rnorm(n_out, as.numeric(Xo %*% b), sqrt(su))
    draws[, l] <- fh_back(theta, transformation)
    su_draws[l] <- su
  }
  est <- rowMeans(draws)
  list(est = est, mse = rowSums((draws - est)^2) / (L - 1), sigmau2 = su_draws)
}
