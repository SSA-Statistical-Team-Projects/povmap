# Internal: the variance model of the megb bootstrap (boot_var_model = "predicted", the default).
#
# With boot_var_model = "constant" every area effect and every EA error of the bootstrap has the same
# variance. Rates and incomes do not behave like that. The spread of a rate is small near 0 and 1, and the spread of an
# income grows with its level, so one common variance makes the MSE too large where the prediction is low and too small
# where it is high. Here the variances follow the predicted level through one estimated exponent b,
#   Var(u_d) = sigma_u^2 H_d^b,  Var(a_j) = sigma_a^2 h_j^b,  noise variance of sample row j = c_b s_j^2 h_j^b,
# where h is the basis g(m) of the calibrated prediction m divided by its mean over the sample rows, and H_d the
# population-weighted mean of h in area d. g(m) = m (1 - m) when every sample value lies in [0, 1], and g(m) = m when
# every value is at least 0. m = E(Y | f) is the mean outcome at the booster prediction f (.megb_calibrate()). Boosters can
# predict a rate below 0. Used directly, those predictions all sit at the floor of g, which pulls b down and leaves too
# much variance where the outcome is rare. The calibration serves these variances only. Point estimates, residuals and
# simulated truths keep f. For a rate this is the generalized variance function of Hawala and Lahiri (2010, Model III),
# log v linear in log[m (1 - m)], fitted by ML and used for area effects and EA errors as well as sampling noise.
# b = 0 is the constant model, b = 1 the binomial form and, for a level, b = 2 a constant
# coefficient of variation. c_b keeps the mean of the noise variance over sampled households at its input value (the rows
# are weighted by 1 / s_j^2, which is proportional to the households per EA when s_j^2 is a pooled variance over n_j).
# So one input, the pooled variance over n_j, serves every outcome. An EA's own variance should not be passed: with few
# cases it is tied to the EA's own residual, and sigma_a^2 is then badly estimated.
#
# sigma_u^2, sigma_a^2 and b are estimated by ML from the booster residuals (out-of-fold where the fit kept them), as
# sigma_a^2 is under the constant model. Only sigma_a^2 and b are used. The area effects keep the scale of the point
# fit's draws: the factor H_d^(b/2) is divided by its root mean square over the sampled areas.

.megb_var_basis <- function(f, y, basis) {
  if (basis == "rate") { f <- pmin(pmax(f, 0.001), 0.999); f * (1 - f) } else pmax(f, 0.02 * mean(y))
}

# The mean outcome at each booster prediction, E(Y | f), as a function of f. A quasi-binomial fit for rates and a
# quasi-Poisson fit for levels on a natural spline of f, with knots at the terciles. f is held at its 2nd and 98th
# percentiles beyond them, where few rows determine the curve. Ties can leave fewer knots, and a constant f gives mean(Y).
.megb_calibrate <- function(f, y, basis) {
  q     <- stats::quantile(f, c(0.02, 0.98), names = FALSE)
  clamp <- function(z) pmin(pmax(z, q[1]), q[2])
  if (q[2] - q[1] <= 1e-8 * max(abs(q))) return(function(z) rep(mean(y), length(z)))
  kn <- unique(stats::quantile(clamp(f), c(1/3, 2/3), names = FALSE))
  kn <- kn[kn > q[1] & kn < q[2]]
  X  <- function(z) {
    m <- unclass(splines::ns(clamp(z), knots = kn, Boundary.knots = q))
    as.data.frame(matrix(m, nrow = length(z), dimnames = list(NULL, paste0("s", seq_len(ncol(m))))))
  }
  # fitted values near 0 or 1 only bring warnings here, because the basis has its own floor
  fit <- suppressWarnings(stats::glm(y ~ ., data = cbind(y = y, X(f)),
                                     family = if (basis == "rate") stats::quasibinomial() else stats::quasipoisson()))
  function(z) as.numeric(suppressWarnings(stats::predict(fit, X(z), type = "response")))
}

.megb_var_model <- function(Y, f_smp, f_pop, s2, smp_dom, pop_dom, pw = NULL, area_w = NULL) {
  basis <- if (all(Y >= 0 & Y <= 1)) "rate" else if (all(Y >= 0)) "level" else
    stop("boot_var_model = \"predicted\" needs an outcome without negative values.")
  cal   <- .megb_calibrate(f_smp, Y, basis)
  g_smp <- .megb_var_basis(cal(f_smp), Y, basis); g0 <- mean(g_smp)
  h  <- g_smp / g0
  hp <- .megb_var_basis(cal(f_pop), Y, basis) / g0
  if (is.null(pw)) pw <- rep(1, length(hp))
  ps <- rowsum(cbind(hp * pw, pw), pop_dom)
  H  <- numeric(max(pop_dom)); H[as.integer(rownames(ps))] <- ps[, 1] / ps[, 2]
  s2 <- as.numeric(s2)
  w  <- ifelse(s2 > 0, 1 / s2, 0)
  noise <- function(b) if (sum(w) > 0) s2 * h^b * sum(w) / sum(w * h^b) else s2
  r  <- Y - f_smp; vr <- stats::var(r)
  du <- unique(smp_dom); fd <- factor(smp_dom, levels = du); Hs <- H[du]
  if (!is.finite(vr) || vr <= 0)
    return(list(sigma_a2 = 0, sigma_u2 = 0, b = 0, basis = basis, u_factor = rep(1, length(H)),
                scale_pop = rep(1, length(hp)), scale_smp = rep(1, length(h)), convergence = 0L))
  ones <- rep(1, length(r))
  nll <- function(p) -.megb_ea_loglik(p[1] * vr * Hs^p[3], 0, r, p[2] * vr * h^p[3] + noise(p[3]), ones, fd)$ll
  # b is weakly identified when the predictions vary little, so the search starts on both sides of 1
  fits <- lapply(c(0.5, 1.5), function(b0)
    stats::optim(c(0.2, 0.2, b0), nll, method = "L-BFGS-B", lower = c(0, 1e-8, 0), upper = c(10, 10, 2)))
  opt <- fits[[which.min(vapply(fits, `[[`, 0, "value"))]]
  b   <- opt$par[3]
  aw  <- if (is.null(area_w)) rep(1, length(du)) else as.numeric(area_w)   # in the order of unique(smp_dom)
  list(sigma_a2 = if (opt$par[2] <= 2e-8) 0 else opt$par[2] * vr, sigma_u2 = opt$par[1] * vr, b = b, basis = basis,
       u_factor = sqrt(H^b / (sum(aw * Hs^b) / sum(aw))), scale_pop = hp^b, scale_smp = h^b,
       convergence = opt$convergence)
}

# The message of megb() when its default boot_var_model = "predicted" gives way to "constant".
.megb_var_fallback <- function(why) {
  message("megb(): the bootstrap variances do not follow the predicted level, because ", why,
          ". The bootstrap uses boot_var_model = \"constant\". Set it yourself to silence this message.")
}

# The replicates refit the booster, so their estimates already vary by refit_var in each area. The area effects come from the
# spread of the area means around the fitted booster, which holds that error too, so drawing them at full variance counts it
# twice. This takes it out of the drawn variance ran_var * u_factor^2, in the way Mendez and Lohr (2011) correct the residual
# variance of a random forest, and keeps at least a tenth of that variance.
.megb_refit_var <- function(u_factor, ran_var, refit_var, floor = 0.1) {
  refit_var <- as.numeric(refit_var); refit_var[!is.finite(refit_var)] <- 0
  v0 <- ran_var * u_factor^2; v1 <- pmax(v0 - refit_var, floor * v0)
  if (!(ran_var > 0)) return(list(u_factor = u_factor, removed_share = 0, n_floor = 0L))
  list(u_factor = sqrt(v1 / ran_var), removed_share = 1 - sum(v1) / sum(v0), n_floor = sum(v0 - refit_var < floor * v0))
}
