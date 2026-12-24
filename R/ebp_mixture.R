## ebp_mixture.R -- normal-mixture area effects for ebp(area_effects = "mixture").
##
## Each sampled area d has a weighted mean GLS residual r_d. It is the area effect u_d plus sampling noise with
## known variance s2_d = sigma_e2 * sum(w^2) / sum(w)^2, the term that enters gamma. The area effects follow a
## mixture of K normals with weights p_k, means m_k and variances v_k, so r_d is a mixture of N(m_k, v_k + s2_d).
##
## The fit is an EM that treats u_d as missing data. Given component k, u_d given r_d is normal with mean
## m_k + b_dk (r_d - m_k) and variance b_dk s2_d, where b_dk = v_k / (v_k + s2_d). This handles every area's own
## noise variance exactly, which a mixture fitted to r_d itself cannot.
##
## Without constraints the fit is that EM. With constraints (the default) the mixture has mean zero and total
## variance sigma_u2, the Henderson III area variance. The constrained likelihood is maximized directly over a
## parametrization that satisfies both constraints, from several starting points that include the projected EM fit.
## With K = 1 the constraints leave m = 0 and v = sigma_u2, the normal model exactly. K is chosen from 1 to
## max_components by BIC.
##
## No random numbers are used in the fit. Starting values are deterministic, so the fit never moves the stream.

# Log density of r_d under each component, an D x K matrix.
mix_logdens <- function(r, s2, p, m, v) {
  matrix(vapply(seq_along(p), function(k) log(p[k]) + stats::dnorm(r, m[k], sqrt(v[k] + s2), log = TRUE),
                numeric(length(r))), ncol = length(p))
}

mix_loglik <- function(ld) {
  mx <- apply(ld, 1, max)
  sum(mx + log(rowSums(exp(ld - mx))))
}

# Unconstrained EM for a fixed K from one starting point.
mix_em_k <- function(r, s2, p, m, v, maxit = 2000L, tol = 1e-10) {
  vmin <- 1e-8 * max(stats::var(r), 1e-12)
  K <- length(p); ll_old <- -Inf
  for (it in seq_len(maxit)) {
    ld <- mix_logdens(r, s2, p, m, v)
    mx <- apply(ld, 1, max)
    ll <- sum(mx + log(rowSums(exp(ld - mx))))
    if (abs(ll - ll_old) < tol * (1 + abs(ll))) break
    ll_old <- ll
    tau <- exp(ld - mx); tau <- tau / rowSums(tau)
    nk <- colSums(tau)
    if (any(nk < 1e-8)) break
    m_new <- v_new <- numeric(K)
    for (k in seq_len(K)) {
      b <- v[k] / (v[k] + s2)
      eu <- m[k] + b * (r - m[k]); vu <- b * s2
      m_new[k] <- sum(tau[, k] * eu) / nk[k]
      v_new[k] <- sum(tau[, k] * (vu + (eu - m_new[k])^2)) / nk[k]
    }
    p <- nk / sum(nk); m <- m_new; v <- pmax(v_new, vmin)
  }
  list(p = p, m = m, v = v, loglik = mix_loglik(mix_logdens(r, s2, p, m, v)))
}

# Constrained parametrization. theta holds K - 1 logits of p, the first K - 1 means, and K - 1 logits of q.
# m_K makes the mean zero. The variance left after the means, R = sigma_u2 - sum(p m^2), is split as
# v_k = R q_k / p_k, so that sum(p (v + m^2)) = sigma_u2. A theta with R <= 0 is infeasible.
mix_unpack <- function(theta, K, sigma_u2) {
  sm <- function(a) { e <- exp(c(0, a) - max(c(0, a))); e / sum(e) }
  p <- sm(theta[seq_len(K - 1L)])
  m1 <- theta[K - 1L + seq_len(K - 1L)]
  m <- c(m1, -sum(p[-K] * m1) / p[K])
  R <- sigma_u2 - sum(p * m^2)
  q <- sm(theta[2L * (K - 1L) + seq_len(K - 1L)])
  list(p = p, m = m, v = R * q / p, R = R)
}

mix_pack <- function(p, m, v) {
  K <- length(p); q <- p * v / sum(p * v)
  c(log(p[-1] / p[1]), m[-K], log(q[-1] / q[1]))
}

# Shift to mean zero and scale to total variance sigma_u2 (used only for starting values).
mix_project <- function(p, m, v, sigma_u2) {
  m <- m - sum(p * m); tot <- sum(p * (v + m^2)); c2 <- sigma_u2 / tot
  list(p = pmin(pmax(p, 1e-3), 1), m = m * sqrt(c2), v = pmax(v * c2, 1e-6 * sigma_u2))
}

mix_fit_constrained_k <- function(r, s2, K, sigma_u2, starts) {
  nll <- function(theta) {
    u <- mix_unpack(theta, K, sigma_u2)
    if (!(u$R > 1e-8 * sigma_u2) || any(!is.finite(u$v)) || any(u$p < 1e-10)) return(1e100)
    -mix_loglik(mix_logdens(r, s2, u$p, u$m, u$v))
  }
  best <- NULL
  for (st in starts) {
    pr <- mix_project(st$p, st$m, st$v, sigma_u2); pr$p <- pr$p / sum(pr$p)
    th0 <- mix_pack(pr$p, pr$m, pr$v)
    if (nll(th0) >= 1e100) next
    o <- stats::optim(th0, nll, method = "Nelder-Mead", control = list(maxit = 4000, reltol = 1e-10))
    o <- tryCatch(stats::optim(o$par, nll, method = "BFGS", control = list(maxit = 500, reltol = 1e-14)),
                  error = function(e) o)
    if (is.null(best) || o$value < best$value) best <- o
  }
  if (is.null(best)) return(NULL)
  u <- mix_unpack(best$par, K, sigma_u2)
  list(p = u$p, m = u$m, v = u$v, loglik = -best$value)
}

# Deterministic starting points for K components: means at quantiles of r, and one small outlying component in
# either tail.
mix_starts <- function(r, K) {
  v0 <- max(stats::var(r), 1e-8)
  if (K == 1L) return(list(list(p = 1, m = mean(r), v = v0)))
  q <- stats::quantile(r, probs = (seq_len(K) - 0.5) / K, names = FALSE)
  out <- list(list(p = rep(1 / K, K), m = q, v = rep(v0 / K, K)))
  for (tail in c(0.9, 0.1)) {
    m <- c(stats::quantile(r, probs = tail, names = FALSE),
           stats::quantile(r, probs = seq(0.3, 0.7, length.out = K - 1L), names = FALSE))
    out[[length(out) + 1L]] <- list(p = c(0.15, rep(0.85 / (K - 1L), K - 1L)), m = m, v = rep(v0 / 2, K))
  }
  out
}

# Fit the mixture for K = 1 to max_components and keep the BIC choice. Returns the chosen fit and a table of all.
fit_area_mixture <- function(r, s2, sigma_u2, max_components = 2L, constrain = TRUE) {
  D <- length(r)
  if (constrain && !(sigma_u2 > 0)) {
    ## A truncated (zero) area variance leaves no area effects to model.
    return(list(K = 1L, p = 1, m = 0, v = 0, loglik = NA_real_, bic = NULL, constrained = TRUE, sigma_u2 = sigma_u2))
  }
  fits <- lapply(seq_len(max_components), function(K) {
    em <- list()
    for (st in mix_starts(r, K)) {
      f <- tryCatch(mix_em_k(r, s2, st$p, st$m, st$v), error = function(e) NULL)
      if (!is.null(f) && is.finite(f$loglik)) em[[length(em) + 1L]] <- f
    }
    best <- if (!constrain) {
      if (length(em)) em[[which.max(vapply(em, `[[`, numeric(1), "loglik"))]] else NULL
    } else if (K == 1L) {
      list(p = 1, m = 0, v = sigma_u2, loglik = mix_loglik(mix_logdens(r, s2, 1, 0, sigma_u2)))
    } else {
      ## Starts: the best unconstrained EM fit, projected, and the equal-weight quantile start.
      top <- if (length(em)) list(em[[which.max(vapply(em, `[[`, numeric(1), "loglik"))]]) else list()
      mix_fit_constrained_k(r, s2, K, sigma_u2, c(top, mix_starts(r, K)[1]))
    }
    if (is.null(best)) return(NULL)
    npar <- if (constrain) 3L * K - 3L else 3L * K - 1L
    best$K <- K; best$bic <- -2 * best$loglik + npar * log(D)
    best
  })
  fits <- Filter(Negate(is.null), fits)
  bic <- vapply(fits, `[[`, numeric(1), "bic")
  chosen <- fits[[which.min(bic)]]
  ord <- order(chosen$m)
  list(K = chosen$K, p = chosen$p[ord], m = chosen$m[ord], v = chosen$v[ord], loglik = chosen$loglik,
       bic = data.frame(K = vapply(fits, `[[`, integer(1), "K"), loglik = vapply(fits, `[[`, numeric(1), "loglik"),
                        bic = bic),
       constrained = constrain, sigma_u2 = sigma_u2)
}

# Posterior of each sampled area's effect: component probabilities, means and standard deviations, each D x K.
area_mixture_posterior <- function(mix, r, s2) {
  K <- mix$K
  ld <- matrix(mix_logdens(r, s2, mix$p, mix$m, mix$v), ncol = K)
  prob <- exp(ld - apply(ld, 1, max)); prob <- prob / rowSums(prob)
  b <- vapply(seq_len(K), function(k) mix$v[k] / (mix$v[k] + s2), numeric(length(r)))
  b <- matrix(b, ncol = K)
  mean <- vapply(seq_len(K), function(k) mix$m[k] + b[, k] * (r - mix$m[k]), numeric(length(r)))
  sd <- vapply(seq_len(K), function(k) sqrt(mix$v[k] * (1 - b[, k])), numeric(length(r)))
  list(prob = prob, mean = matrix(mean, ncol = K), sd = matrix(sd, ncol = K))
}

# Draw a component for each row of a probability matrix with one uniform per row.
draw_component <- function(prob) {
  u <- stats::runif(nrow(prob))
  cp <- prob %*% upper.tri(diag(ncol(prob)), diag = TRUE)
  pmin(1L + rowSums(cp < u), ncol(prob))
}

# n draws from the fitted mixture (out-of-sample areas, superpopulation area effects).
draw_mixture_marginal <- function(mix, n) {
  if (n == 0L) return(numeric(0))
  k <- draw_component(matrix(mix$p, nrow = n, ncol = mix$K, byrow = TRUE))
  stats::rnorm(n, mix$m[k], sqrt(mix$v[k]))
}

# One draw of each sampled area's effect from its posterior.
draw_mixture_posterior <- function(post) {
  k <- draw_component(post$prob)
  i <- cbind(seq_len(nrow(post$prob)), k)
  stats::rnorm(nrow(post$prob), post$mean[i], post$sd[i])
}
