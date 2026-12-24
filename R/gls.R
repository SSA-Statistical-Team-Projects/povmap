## gls.R -- Huang-Hidiroglou GLS (adjusted estimators (4.6)/(4.7), homoskedastic) as a
## value "gls" of weights_type (the other values re-estimate around an nlme fit). Henderson III
## variance components (E2), GLS beta (E4), model_par assembly (E6).

# Henderson III variance components. Port of _f_henderson_p1 (lsae_povmap.mata:482).
## glsh: every quantity below that does not involve y is a function of (X, w, area) alone, and in the parametric bootstrap
## those are the same in every replicate (only y is redrawn). They are computed by henderson3_fixed() with the same
## expressions as before and kept in .h3_cache; a later call reuses them only when X, w and area are identical() to the
## cached ones, so the result is the same bit for bit. options(povmap.h3_cache = FALSE) recomputes them on every call.
.h3_cache <- new.env(parent = emptyenv())
henderson3_fixed <- function(X, w, area) {
  ids <- unique(area); idx <- split(seq_along(area), factor(area, levels = ids))
  k <- ncol(X); n <- length(w)
  sxw <- crossprod(X, w * X); sxw2 <- crossprod(X, (w^2) * X)
  Xdm <- matrix(0, n, k); xbar <- matrix(0, length(ids), k)
  sumw <- sumw2 <- numeric(length(ids)); sw2 <- 0
  for (i in seq_along(ids)) {
    ix <- idx[[i]]; wi <- w[ix]
    sw2 <- sw2 + sum(wi^2)/sum(wi)
    xb <- colSums(wi * X[ix, , drop = FALSE])/sum(wi); xbar[i, ] <- xb
    Xdm[ix, ] <- sweep(X[ix, , drop = FALSE], 2, xb, "-")
    sumw[i] <- sum(wi); sumw2[i] <- sum(wi^2)
  }
  ## relative tolerance, NOT mata's exact zero test: R demeans in double precision and leaves
  ## ~1e-17 in columns constant within area, which makes X'WX numerically singular.
  keep <- apply(abs(Xdm), 2, max) > 1e-10 * pmax(1, apply(abs(X), 2, max))
  Xd <- Xdm[, keep, drop = FALSE]
  sxdmw <- crossprod(Xd, w * Xd)
  ## glsg: no within-area covariate (an area-level-only model: nopsu_context, the survey-census mismatch context cells).
  ## The within-area regression has no design matrix; its residual is ydm itself, sse = sum(w * ydm^2), t2 = 0, and
  ## sigma2ech = sse / (sum(w) - sw2). The 0 x 0 crossprod and the empty trace below already give that; only solve()
  ## refuses a 0-dimensional matrix, so it is bypassed. Every other path is unchanged (gate: bit-for-bit on rlib_gls arms).
  isxdmw <- if (ncol(Xd) == 0L) matrix(0, 0, 0) else tryCatch(solve(sxdmw), error = function(e) {
    ev <- eigen(sxdmw, symmetric = TRUE); pos <- ev$values > max(ev$values)*1e-12
    ev$vectors[, pos, drop=FALSE] %*% diag(1/ev$values[pos], sum(pos)) %*% t(ev$vectors[, pos, drop=FALSE]) })
  sxdmw2 <- crossprod(Xd, (w^2) * Xd); isxw <- solve(sxw)
  t2 <- sum(diag(isxdmw %*% sxdmw2)); t3 <- sum(diag(isxw %*% sxw2))
  t4 <- sum(diag(isxw %*% crossprod(xbar, (sumw^2) * xbar)))
  list(X = X, w = w, area = area, ids = ids, idx = idx, n = n, sumw = sumw, sumw2 = sumw2, sw2 = sw2,
       Xd = Xd, isxdmw = isxdmw, isxw = isxw, t2 = t2, t3 = t3, t4 = t4)
}
henderson3_gls <- function(y, X, w, area) {
  use <- !identical(getOption("povmap.h3_cache"), FALSE)
  F <- if (use) .h3_cache$F else NULL
  if (is.null(F) || !identical(F$X, X) || !identical(F$w, w) || !identical(F$area, area)) {
    F <- henderson3_fixed(X, w, area); if (use) .h3_cache$F <- F }
  ids <- F$ids; idx <- F$idx; n <- length(y); sumw <- F$sumw; sumw2 <- F$sumw2; sw2 <- F$sw2
  Xd <- F$Xd; isxdmw <- F$isxdmw; isxw <- F$isxw; t2 <- F$t2; t3 <- F$t3; t4 <- F$t4
  ydm <- numeric(n)
  for (i in seq_along(ids)) {
    ix <- idx[[i]]; wi <- w[ix]
    ydm[ix] <- y[ix] - sum(wi*y[ix])/sum(wi)
  }
  yxdmw <- colSums((w*ydm) * Xd)
  sse <- sum(w*ydm^2) - as.numeric(t(yxdmw) %*% isxdmw %*% yxdmw)
  s2ech <- sse/(sum(w) - sw2 - t2)
  xwy <- crossprod(X, w*y)
  s2eta <- (sum(w*y^2) - as.numeric(t(xwy) %*% isxw %*% xwy) - (sum(w)-t3)*s2ech)/(sum(w)-t4)
  list(sigma2ech = s2ech, sigma2eta = s2eta,
       gamma = s2eta/(s2eta + s2ech*(sumw2/sumw^2)), ids = ids, idx = idx)
}

# GLS beta. Port of _f_hh_gls2 (lsae_povmap.mata:1366).
## With vcov = TRUE it also returns the gls2 sandwich covariance of beta, iA M iA, where the bread A = X' Omega^-1 X is
## the weighted GLS matrix and the middle M = X' Omega^-1 V Omega^-1 X uses the MODEL covariance V = diag(sig_e) + sig_n J
## of each area (no residuals). The semi-parametric EBP scripts draw the coefficients from it. A and b are accumulated
## exactly as without vcov, so beta is the same bit for bit whether or not the covariance is requested.
gls_beta <- function(y, X, w, idx, sig_e, sig_n, vcov = FALSE) {
  k <- ncol(X); A <- matrix(0, k, k); b <- numeric(k); M <- matrix(0, k, k)
  for (ix in idx) {
    ni <- length(ix); wi <- w[ix]; cvi <- sig_e[ix]
    Om <- diag(cvi/wi, ni) + (sum(wi)/sum(wi^2)) * sig_n * matrix(1, ni, ni)
    iOm <- solve(Om); Xi <- X[ix, , drop = FALSE]
    A <- A + crossprod(Xi, iOm %*% Xi); b <- b + crossprod(Xi, iOm %*% y[ix])
    if (vcov) {
      XtO <- crossprod(Xi, iOm); V <- diag(cvi, ni) + sig_n * matrix(1, ni, ni)
      M <- M + XtO %*% V %*% t(XtO)
    }
  }
  beta <- as.numeric(solve(A, b))
  if (!vcov) return(beta)
  iA <- solve(A); list(beta = beta, vcov = iA %*% M %*% iA)
}

# Assemble the same structure model_par() returns, without an nlme fit.
model_par_gls <- function(framework, fixed, transformation_par, error_var = "henderson", negative_var = "truncate") {
  d <- transformation_par$transformed_data
  y <- d[[all.vars(fixed)[1]]]
  X <- model.matrix(fixed, d)
  ## Unit weights when none are given: unweighted Henderson III and GLS.
  w <- if (is.null(framework$weights)) rep(1, length(y)) else d[[framework$weights]]
  area <- as.character(framework$smp_domains_vec)
  H <- henderson3_gls(y, X, w, area)
  ## glst: Henderson III's area variance is a moment estimate with no lower bound. A negative value gives gamma
  ## outside [0, 1] and a negative in-sample variance s2eta (1 - gamma), and NaN where that outweighs the unit error
  ## (MSE_NEGATIVE_VARIANCE.md). It is set to zero here, with gamma zero in every area. "redraw" truncates too;
  ## the bootstrap (mse_estim) reads gls_s2eta_raw and discards the replicate.
  s2eta_raw <- H$sigma2eta
  if (s2eta_raw < 0) { H$sigma2eta <- 0; H$gamma <- rep(0, length(H$gamma)) }
  ## Constant residual variance (homoskedastic). Which constant enters the GLS covariance is
  ## gls_error_var: Henderson III's sigma_e2 by default, or the weighted OLS mean squared error
  ## minus the area variance ("ols_mse"), which is what Stata's sae puts there. Measured on
  ## these data (STATA_HARNESS_2.md): the OLS-based value is 0.4 to 0.7 percent below
  ## Henderson's in Mexico and 0.1 to 0.2 percent below in Brazil, and the GLS coefficients
  ## move by a median of 1e-4 to 8e-4 (one case at 3.4e-3). The variance components reported
  ## are Henderson's either way.
  sig_e_gls <- if (identical(error_var, "ols_mse")) {
    r_ols <- as.numeric(lm.wfit(X, y, w)$residuals)
    sum(w * r_ols^2) / (length(y) - ncol(X)) - H$sigma2eta
  } else H$sigma2ech
  ## gls_vcov (from gls2, in the gls3 form): the sandwich covariance of beta, always returned. The area-only guard
  ## in henderson3_gls() covers models with no within-area covariate; gls_beta() itself needs none.
  bv <- gls_beta(y, X, w, H$idx, rep(sig_e_gls, length(y)), H$sigma2eta, vcov = TRUE); beta <- bv$beta
  res <- as.numeric(y - X %*% beta)
  ## INTEGRATION BUG found by the first E6 run (NA Head_Counts).
  ## model_par() returns rand_eff indexed over ALL POPULATION domains -- it does
  ##   rand_eff[framework$dist_obs_dom] <- random.effects(...)
  ## and gen_model then does rep(rand_eff, framework$n_pop), where n_pop has length
  ## N_dom_pop. Building it at length N_dom_smp recycles wrongly and propagates NA.
  ## Out-of-sample domains carry 0, matching the REML path.
  re_smp <- numeric(length(H$idx))
  for (i in seq_along(H$idx)) {
    ix <- H$idx[[i]]
    re_smp[i] <- H$gamma[i] * sum(w[ix]*res[ix])/sum(w[ix])
  }
  re_full <- numeric(length(framework$dist_obs_dom))
  re_full[framework$dist_obs_dom] <- re_smp
  list(betas = beta, sigmae2est = H$sigma2ech, sigmah2est = 0, sigmau2est = H$sigma2eta,
       rand_eff = re_full, rand_eff_h = NULL, rand_eff_h_smp = NULL,
       varFix = NULL, varErr = NULL, e0 = matrix(res, ncol = 1), e1 = matrix(res, ncol = 1),
       gls_gamma = H$gamma, gls_error_var = error_var, gls_sig_e = sig_e_gls,
       gls_s2eta_raw = s2eta_raw, gls_negative_var = negative_var, gls_vcov = bv$vcov)
}
