#' Recompute the uncertainty of a saved megb fit without refitting
#'
#' Turns the bootstrap output stored in a \code{megb()} fit into another uncertainty measure or interval, without
#' refitting the model or rerunning the bootstrap. Its main use is to move a fit made before 17 Dec 2026, when the
#' default was the variance of the bootstrap errors with the basic bootstrap interval, to the current default, the
#' bootstrap MSE with the interval \eqn{\hat\theta \pm z\sqrt{MSE}} (\code{mse_type = "mse"}). It also gives the
#' reverse.
#'
#' The fit stores, for each area, the variance of the replicates' errors (\code{var}) and their mean, the bootstrap
#' bias (\code{boot_bias}, with its Monte Carlo standard error). The error of a replicate is its area estimate minus
#' its bootstrap truth. With \eqn{n} finite replicates, the MSE is the mean squared error,
#' \deqn{MSE = \frac{n-1}{n} V + \mathrm{Bias}^2,}
#' where \eqn{V} is the variance with divisor \eqn{n - 1}. \eqn{n} is recovered per area as
#' \eqn{V / \mathrm{Bias\_se}^2}, which holds because \code{Bias_se} is the standard deviation of the same errors over
#' \eqn{\sqrt{n}}. The result equals a fresh run with the same seed up to rounding. The same holds in reverse, from
#' an MSE fit to the variance. Benchmarked values use \code{Bias_bench} and \code{Bias_bench_se} in the same way.
#' A fit made with \code{uncertainty = "simulation"} stores its draws, and the measure is recomputed from them.
#'
#' Fits need \code{boot_bias}, which \code{megb()} returns from 9 Dec 2026. An MSE fit from before 17 Dec 2026 with
#' a transformation other than \code{"no"} used a delta-method MSE, which cannot be turned back into the variance,
#' so it is refused. The basic bootstrap interval needs the error quantiles, which the fit does not store. It is
#' therefore available only from a fit that already carries it. The estimates are never changed.
#'
#' @param fit a \code{megb()} fit made with \code{mse = TRUE}.
#' @param mse_type \code{NULL} (default) keeps the fit's own measure. \code{"var"} gives the variance of the
#'   replicates' errors, which excludes the bootstrap bias. \code{"mse"} gives the bootstrap MSE.
#' @param ci_type \code{"normal"} for the estimate plus or minus \eqn{z} times the root of the reported value.
#'   \code{"basic"} keeps the basic bootstrap interval of a fit that has one. For a simulation fit,
#'   \code{"percentile"} keeps the draws' percentile interval. \code{NULL} (default) pairs the interval with the
#'   measure as \code{megb()} does, \code{"basic"} with \code{"var"} (when the fit has it) and \code{"normal"} with
#'   \code{"mse"}.
#' @param conf_level confidence level of the interval. \code{NULL} (default) takes the fit's own level.
#' @return the fit with \code{var}, \code{CI}, \code{var_bench} and \code{CI_bench} replaced, and \code{mse_type},
#'   \code{ci_type} and \code{recomputed = TRUE} set. Point estimates are unchanged.
#' @seealso \code{\link{megb}}
#' @export
megb_recompute_uncertainty <- function(fit, mse_type = NULL, ci_type = NULL, conf_level = NULL) {
  if (!inherits(fit, "megb")) stop("fit must be a megb() fit.")
  if (is.null(fit$var)) stop("the fit has no uncertainty estimates. It was made with mse = FALSE.")
  call_arg <- function(name, default) {
    a <- fit$out_call[[name]]
    if (is.null(a)) return(default)
    v <- tryCatch(eval(a, envir = baseenv()), error = function(e) NULL)
    if (is.null(v)) stop("cannot read ", name, " from the fit's call. Pass it explicitly.")
    v
  }
  if (is.null(conf_level)) conf_level <- call_arg("conf_level", 0.95)
  if (!is.numeric(conf_level) || length(conf_level) != 1L || !(conf_level > 0 && conf_level < 1))
    stop("conf_level must be a number between 0 and 1.")
  z_val <- stats::qnorm(1 - (1 - conf_level) / 2)
  sim <- identical(fit$uncertainty, "simulation")
  # The fit's own measure and interval. Fits from before 17 Dec 2026 carry neither field, and their default was "var"
  # with the basic interval ("mse" gave the normal interval).
  src_type <- fit$mse_type
  if (is.null(src_type)) src_type <- if (sim) "mse" else match.arg(call_arg("mse_type", "var"), c("var", "mse"))
  if (is.null(mse_type)) mse_type <- src_type
  if (!is.character(mse_type) || length(mse_type) != 1L || !mse_type %in% c("var", "mse"))
    stop("mse_type must be \"var\" or \"mse\".")
  src_ci <- fit$ci_type
  if (is.null(src_ci)) src_ci <- if (sim) "percentile" else if (src_type == "var") "basic" else "normal"
  choices <- if (sim) c("percentile", "normal") else c("normal", "basic")
  # NULL pairs the interval with the measure, as megb() does: basic with var (where the fit has it), normal with mse.
  if (is.null(ci_type)) ci_type <- if (sim) "percentile" else if (mse_type == "var" && src_ci == "basic") "basic" else "normal"
  if (!is.character(ci_type) || length(ci_type) != 1L || !ci_type %in% choices)
    stop("ci_type must be one of ", paste0("\"", choices, "\"", collapse = " or "), " for this fit.")
  if (ci_type != "normal" && ci_type != src_ci)
    stop("ci_type = \"", ci_type, "\" needs the replicates' quantiles, which the fit does not store. ",
         "Only ci_type = \"normal\" can be recomputed.")
  keep_ci <- ci_type != "normal"
  if (keep_ci && !isTRUE(all.equal(conf_level, call_arg("conf_level", 0.95))))
    stop("the kept ", ci_type, " interval has the fit's own conf_level.")

  if (sim) {
    sm <- fit$boot_diag$simulation
    if (is.null(sm$draws)) stop("the simulation fit does not store its draws.")
    dom <- as.character(sm$domains)
    measure <- function(est_dom, est, draws) {
      dr <- draws[match(est_dom, dom), , drop = FALSE]
      if (mse_type == "mse") rowMeans((dr - est)^2, na.rm = TRUE) else apply(dr, 1, stats::var, na.rm = TRUE)
    }
    m_unb <- function(d, est) measure(d, est, sm$draws)
    m_ben <- if (is.null(sm$draws_bench)) NULL else function(d, est) measure(d, est, sm$draws_bench)
  } else {
    bb <- fit$boot_bias
    if (is.null(bb) || is.null(bb$Bias_se))
      stop("the fit has no boot_bias, so its MSE cannot be recomputed. Fits from megb() before 9 Dec 2026 need a rerun.")
    if (src_type == "mse" && is.null(fit$mse_type) && !identical(fit$transformation, "no"))
      stop("this MSE fit predates 17 Dec 2026 and used the delta method for transformation = \"",
           fit$transformation, "\". It needs a rerun.")
    conv <- function(d, v, bias, bias_se) {
      i <- match(d, as.character(bb$Domain))
      bias <- bias[i]; bias_se <- bias_se[i]
      # n from the bias' standard error. For an MSE source, V and n solve M = (n - 1) / n * V + bias^2 and
      # bias_se^2 = V / n, so V = M - bias^2 + bias_se^2 and n = V / bias_se^2.
      V <- if (src_type == "var") v else v - bias^2 + bias_se^2
      n <- ifelse(bias_se > 0, round(V / bias_se^2), NA_real_)
      if (mse_type == src_type) return(v)
      if (mse_type == "mse") ifelse(V > 0, (n - 1) / n * V, 0) + bias^2 else ifelse(V > 0, V, 0)
    }
    m_unb <- function(d, est) conv(d, fit$var$Mean[match(d, as.character(fit$var$Domain))], bb$Bias, bb$Bias_se)
    m_ben <- if (is.null(fit$var_bench) || is.null(bb$Bias_bench)) NULL else function(d, est)
      conv(d, fit$var_bench$Mean[match(d, as.character(fit$var_bench$Domain))], bb$Bias_bench, bb$Bias_bench_se)
  }

  # Clamping as in megb(): bounded transformations, and ci_scale = "truncated" under transformation "no".
  y_obs <- fit$framework$Y_smp; y_obs <- y_obs[is.finite(y_obs)]
  ci_scale <- call_arg("ci_scale", "original")[1]
  clamp <- function(lo, hi) {
    tr <- fit$transformation
    if (tr %in% c("arcsin", "logistic")) { lo <- pmax(lo, 0); hi <- pmin(hi, 1) }
    else if (tr %in% c("poisson", "log", "log.shift")) lo <- pmax(lo, 0)
    if (identical(ci_scale, "truncated") && identical(tr, "no") && length(y_obs)) {
      if (min(y_obs) >= 0) lo <- pmax(lo, 0)
      if (min(y_obs) >= 0 && max(y_obs) <= 1) hi <- pmin(hi, 1)
    }
    # clip (megb() from 1.0.8.9036): the fit's clipping range, as megb() applies it to the bounds
    cb <- fit$clip$bounds
    if (!is.null(cb)) { lo <- .clip_values(lo, cb); hi <- .clip_values(hi, cb) }
    list(lo = lo, hi = hi)
  }
  tab <- function(est_df, mfun) {
    d <- as.character(est_df$Domain); m <- mfun(d, est_df$Mean)
    lh <- clamp(est_df$Mean - z_val * sqrt(pmax(m, 0)), est_df$Mean + z_val * sqrt(pmax(m, 0)))
    list(var = data.frame(Domain = d, Mean = m, stringsAsFactors = FALSE),
         ci = data.frame(Domain = d, Lower = lh$lo, Upper = lh$hi, stringsAsFactors = FALSE))
  }

  ind <- fit$ind
  u <- tab(data.frame(Domain = ind$Domain, Mean = ind$Mean), m_unb)
  new_var <- u$var
  new_ci <- if (keep_ci) fit$CI[, c("Domain", "Lower", "Upper")] else u$ci
  if (!is.null(m_ben) && !is.null(fit$ind_bench)) {
    b <- tab(fit$ind_bench, m_ben)
    fit$var_bench <- b$var
    if (!keep_ci) fit$CI_bench <- b$ci
    new_var$Var_bench <- b$var$Mean[match(new_var$Domain, b$var$Domain)]
    new_ci$Lower_bench <- if (keep_ci) fit$CI$Lower_bench else b$ci$Lower[match(new_ci$Domain, b$ci$Domain)]
    new_ci$Upper_bench <- if (keep_ci) fit$CI$Upper_bench else b$ci$Upper[match(new_ci$Domain, b$ci$Domain)]
  }
  fit$var <- new_var
  fit$CI <- new_ci
  fit$mse_type <- mse_type
  fit$ci_type <- ci_type
  fit$recomputed <- TRUE
  fit
}

#' Uncertainty from saved bootstrap replicates
#'
#' Computes the bootstrap MSE or variance and the interval of each area from saved bootstrap replicates, without a
#' \code{megb()} fit. It gives what \code{megb()} reports from the same replicates. Use it for runs that saved the
#' replicate estimates and their bootstrap truths but not the fitted object, so that
#' \code{\link{megb_recompute_uncertainty}} cannot be used.
#'
#' The error of a replicate is its area estimate minus its bootstrap truth, on the reporting scale. The MSE is the
#' mean squared error over the replicates of an area. The variance is the variance of the errors, which leaves out the
#' bootstrap bias. The normal interval is the estimate plus or minus \eqn{z} times the root of the reported value. The
#' basic interval is the estimate minus the upper and lower quantiles of the centred errors. Missing replicates
#' (\code{NA}) are dropped area by area, as \code{megb()} does. For benchmarked estimates, pass the benchmarked
#' estimate and the benchmarked replicates with the same truth.
#'
#' @param estimate the point estimates. Either a data frame with columns \code{Domain} and \code{Mean}, or a named
#'   numeric vector.
#' @param boot matrix of replicate estimates, one row per area and one column per replicate.
#' @param truth matrix of the replicates' bootstrap truths, of the same shape, with columns paired with \code{boot}.
#' @param domains optional area names of the rows of \code{boot} and \code{truth}. Defaults to their row names, or
#'   else to the order of \code{estimate}.
#' @param mse_type \code{"mse"} (default) or \code{"var"}.
#' @param ci_type \code{"normal"} or \code{"basic"}. \code{NULL} (default) pairs \code{"normal"} with \code{"mse"}
#'   and \code{"basic"} with \code{"var"}, as \code{megb()} does.
#' @param conf_level confidence level, default 0.95.
#' @param bounds optional \code{c(lower, upper)} to clamp the interval, for example \code{c(0, 1)} for a rate.
#' @return a data frame with \code{Domain}, \code{Mean} (the estimate), \code{MSE} or \code{Var}, \code{Lower},
#'   \code{Upper}, \code{Bias} and \code{Bias_se} (mean error and its Monte Carlo standard error) and \code{n_rep}.
#' @seealso \code{\link{megb}}, \code{\link{megb_recompute_uncertainty}}
#' @export
megb_uncertainty_from_replicates <- function(estimate, boot, truth, domains = NULL, mse_type = c("mse", "var"),
                                             ci_type = NULL, conf_level = 0.95, bounds = NULL) {
  mse_type <- match.arg(mse_type)
  if (is.null(ci_type)) ci_type <- if (mse_type == "mse") "normal" else "basic"
  ci_type <- match.arg(ci_type, c("normal", "basic"))
  if (!is.numeric(conf_level) || length(conf_level) != 1L || !(conf_level > 0 && conf_level < 1))
    stop("conf_level must be a number between 0 and 1.")
  if (is.data.frame(estimate)) {
    if (!all(c("Domain", "Mean") %in% names(estimate))) stop("estimate needs the columns Domain and Mean.")
    est <- stats::setNames(as.numeric(estimate$Mean), as.character(estimate$Domain))
  } else {
    est <- as.numeric(estimate); names(est) <- names(estimate)
  }
  boot <- as.matrix(boot); truth <- as.matrix(truth)
  if (!identical(dim(boot), dim(truth))) stop("boot and truth must have the same dimensions.")
  if (is.null(domains)) domains <- rownames(boot)
  if (is.null(domains)) {
    if (nrow(boot) != length(est)) stop("boot has no row names and its rows do not match estimate. Pass domains.")
    domains <- if (is.null(names(est))) as.character(seq_along(est)) else names(est)
    if (is.null(names(est))) names(est) <- domains
  }
  domains <- as.character(domains)
  if (length(domains) != nrow(boot)) stop("domains must have one name per row of boot.")
  if (is.null(names(est))) stop("estimate needs area names, as a data frame or a named vector.")
  i <- match(names(est), domains)
  if (anyNA(i)) stop("areas of estimate missing from the replicates: ", paste(utils::head(names(est)[is.na(i)], 5), collapse = ", "))
  err <- (boot - truth)[i, , drop = FALSE]
  n <- rowSums(is.finite(err))
  bias <- rowMeans(err, na.rm = TRUE)
  EB <- .megb_error_interval(err, 1 - conf_level)
  m <- if (mse_type == "mse") rowMeans(err^2, na.rm = TRUE) else EB$var
  if (ci_type == "normal") {
    z <- stats::qnorm(1 - (1 - conf_level) / 2)
    lo <- est - z * sqrt(pmax(m, 0)); hi <- est + z * sqrt(pmax(m, 0))
  } else {
    lo <- est - EB$q_hi; hi <- est - EB$q_lo
  }
  if (!is.null(bounds)) { lo <- pmax(lo, bounds[1]); hi <- pmin(hi, bounds[2]) }
  out <- data.frame(Domain = names(est), Mean = unname(est), m = unname(m), Lower = unname(lo), Upper = unname(hi),
                    Bias = unname(bias), Bias_se = unname(apply(err, 1, stats::sd, na.rm = TRUE) / sqrt(pmax(n, 1))),
                    n_rep = unname(n), stringsAsFactors = FALSE)
  names(out)[3] <- if (mse_type == "mse") "MSE" else "Var"
  out
}
