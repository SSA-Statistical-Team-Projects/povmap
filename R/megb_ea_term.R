# Internal: the EA term of the megb bootstrap truth (boot_truth = "ea", the default since 14 Dec 2026).
#
# The bootstrap world draws each area's truth as the booster prediction plus an area effect. Without
# the EA term it leaves out how much each census EA (a population row, or the rows that share an
# ea_id) deviates from the model. That deviation averages away in areas with many EAs, but not in an
# area with one or a few. With the EA term, every replicate gives each census EA an error a_j with
# variance sigma_a^2, and the area truth adds the population-weighted mean of its EAs' errors. The
# added variance is sigma_a^2 times the sum of the squared EA population shares.
#
# A sampled EA (a sample row whose ea_id is in the population) already carries an EA-level error in the
# replicate's sample draw, e*_j. Its a_j is drawn from its distribution given e*_j,
#   a_j = lambda_j (e*_j - m_j) + sqrt(sigma_a^2 - lambda_j^2 v_j) z_j,  lambda_j = min(1, sigma_a^2 / v_j),
# with m_j and v_j the mean and variance of row j's sample errors across the replicates (each sampled EA
# draws from its own area's residuals, whose spread differs from area to area). Then Var(a_j) = sigma_a^2
# and Cov(a_j, e*_j) = min(sigma_a^2, v_j) for every sampled EA, and the EA error is counted once. The sample
# draws, the point fit and the replicate estimates are unchanged. Only the truth changes.
#
# sigma_a^2 is the between-EA variance net of the sampling noise of each sample row's direct value
# (ea_noise_var, s_j^2, for example a pooled household variance over the EA's household count). It is
# estimated after the fit, by maximum likelihood, from the booster residuals r_j = y_j - f(x_j)
# (out-of-fold when the fit kept them) under r_j = mu + u_d + e_j, Var(u_d) = sigma_u^2,
# Var(e_j) = sigma_a^2 + s_j^2. The survey weights are not used here, as in the research fit ("pooled I"),
# whose error variance dropped them. (Weights w_j, rescaled to mean 1 within each area, give
# Var(e_j) = (sigma_a^2 + s_j^2) / w_j.)

# Profile log-likelihood (ML) of the random-intercept model above, for given variances.
.megb_ea_loglik <- function(sigma_u2, sigma_a2, r, s2, w, f) {
  v  <- (sigma_a2 + s2) / w
  A  <- as.numeric(tapply(1 / v, f, sum))
  Bv <- as.numeric(tapply(r / v, f, sum))
  Q  <- as.numeric(tapply(r^2 / v, f, sum))
  cc <- sigma_u2 / (1 + sigma_u2 * A)
  q11 <- sum(A - cc * A^2)
  qr1 <- sum(Bv - cc * A * Bv)
  qrr <- sum(Q - cc * Bv^2)
  mu  <- qr1 / q11
  logdet <- sum(log(v)) + sum(log1p(sigma_u2 * A))
  list(ll = -0.5 * (logdet + qrr - 2 * mu * qr1 + mu^2 * q11), mu = mu)
}

# ML estimate of sigma_a^2 (and sigma_u^2, mu). r: booster residuals; dom: area of each row; s2: the
# rows' sampling-noise variances (>= 0); w: weights (NULL = 1), rescaled to mean 1 within each area.
.megb_ea_sigma2 <- function(r, dom, s2, w = NULL) {
  r <- as.numeric(r); s2 <- as.numeric(s2); f <- factor(as.character(dom))
  if (length(s2) == 1L) s2 <- rep(s2, length(r))
  if (length(s2) != length(r) || anyNA(r) || any(!is.finite(s2)) || any(s2 < 0))
    stop("ea_noise_var must give one finite, non-negative value per sample row.")
  if (is.null(w)) w <- rep(1, length(r))
  w <- as.numeric(w)
  ws <- as.numeric(tapply(w, f, sum))[as.integer(f)]; wn <- as.numeric(table(f))[as.integer(f)]
  w <- ifelse(ws > 0, w * wn / ws, 1)
  w[!(w > 0)] <- 1e-8
  vr <- stats::var(r)
  if (!is.finite(vr) || vr <= 0) return(list(sigma_a2 = 0, sigma_u2 = 0, mu = mean(r), convergence = 0L))
  lo <- 1e-8 * vr
  nll <- function(p) -.megb_ea_loglik(p[1] * vr, p[2] * vr, r, s2, w, f)$ll
  start <- c(0.2, max(0.5 - mean(s2) / vr, 0.05))
  opt <- stats::optim(start, nll, method = "L-BFGS-B", lower = c(0, lo / vr), upper = c(10, 10))
  sa2 <- opt$par[2] * vr; su2 <- opt$par[1] * vr
  if (sa2 <= 2 * lo) sa2 <- 0
  list(sigma_a2 = sa2, sigma_u2 = su2,
       mu = .megb_ea_loglik(su2, max(sa2, lo), r, s2, w, f)$mu, convergence = opt$convergence)
}

# Internal: the sigma^2 of a back-transformation built by .megb_make_corrected_bt (through a clip wrapper
# too), or NULL when it has none.
.megb_bt_sigma2 <- function(bt) {
  if (is.null(bt)) return(NULL)
  e <- environment(bt)
  if (!is.null(e) && exists(".sigma2", envir = e, inherits = FALSE)) return(get(".sigma2", envir = e))
  if (!is.null(e) && exists(".eav", envir = e, inherits = FALSE)) return(get(".eav", envir = e))
  if (!is.null(attr(bt, "unclipped"))) return(.megb_bt_sigma2(attr(bt, "unclipped")))
  if (!is.null(e) && exists("bt", envir = e, inherits = FALSE) && is.function(get("bt", envir = e)))
    return(.megb_bt_sigma2(get("bt", envir = e)))
  NULL
}

# Internal: everything the bootstrap needs for the EA term, built once in mse_megb() before the replicates.
#  sigma_a2: the EA variance; pop_ea: index of each population row's EA (1..n_ea); n_ea: number of census EAs;
#  smp_match: for each sample row, its census EA index (NA when the row has no ea_id or its EA is not in the
#  population); e_smp: the sample errors (rows x replicates), whose row means and variances give each
#  sampled EA's m_j, v_j and lambda_j (a single pool_sd for all when fewer than 2 replicates); re_shift: the change to the
#  back-transformation's variance term for the truth cells (the EA part is drawn explicitly).
.megb_ea_setup <- function(sigma_a2, n_pop, pop_ea_id, smp_ea_id, pool_sd, corrected_bt, e_smp = NULL) {
  if (is.null(pop_ea_id)) {
    pop_ea <- seq_len(n_pop); ea_lev <- NULL
  } else {
    ea_lev <- sort(unique(as.character(pop_ea_id)))
    pop_ea <- match(as.character(pop_ea_id), ea_lev)
  }
  n_ea <- if (is.null(ea_lev)) n_pop else length(ea_lev)
  smp_match <- NULL
  if (!is.null(smp_ea_id) && !is.null(ea_lev)) {
    ids <- as.character(smp_ea_id)
    if (anyDuplicated(ids[!is.na(ids)]))
      stop("ea_id: each sampled EA must be one sample row (an EA-level model). Some ea_id values repeat in smp_data.")
    smp_match <- match(ids, ea_lev)
  }
  n_smp <- length(smp_ea_id)
  if (!is.null(e_smp) && NCOL(e_smp) >= 2L) {
    m_row <- rowMeans(e_smp); v_row <- apply(e_smp, 1, stats::var)
  } else {
    m_row <- rep(0, n_smp); v_row <- rep(if (is.finite(pool_sd)) pool_sd^2 else 0, n_smp)
  }
  lam_row <- ifelse(v_row > 0, pmin(1, sigma_a2 / v_row), 0)
  sd_row  <- sqrt(pmax(sigma_a2 - lam_row^2 * v_row, 0))
  lambda  <- if (n_smp) mean(lam_row) else 0
  re_shift <- 0
  if (isTRUE(attr(corrected_bt, "uses_re_var")) && sigma_a2 > 0) {
    s2bt <- .megb_bt_sigma2(corrected_bt)
    re_shift <- if (is.numeric(s2bt) && length(s2bt) == 1L && is.finite(s2bt)) -min(sigma_a2, s2bt) else 0
  }
  list(sigma_a2 = sigma_a2, pop_ea = pop_ea, n_ea = n_ea, smp_match = smp_match, lambda = lambda,
       m_row = m_row, lam_row = lam_row, sd_row = sd_row, re_shift = re_shift, n_matched = if (is.null(smp_match)) 0L else sum(!is.na(smp_match)))
}

# Internal: the EA errors of every population row in replicate b. e_b: the replicate's sample errors e*
# (sample row order of smp_match). Draws from the RNG stream the caller has set.
.megb_ea_draw <- function(ea, e_b) {
  a <- stats::rnorm(ea$n_ea, sd = sqrt(ea$sigma_a2))
  if (ea$n_matched > 0L) {
    m <- which(!is.na(ea$smp_match))
    a[ea$smp_match[m]] <- ea$lam_row[m] * (e_b[m] - ea$m_row[m]) + ea$sd_row[m] * stats::rnorm(length(m))
  }
  a[ea$pop_ea]
}

# Internal: checks of megb()'s EA arguments against the input data.
.megb_check_ea_args <- function(ea_noise_var, ea_id, ea_var, smp_data, pop_data) {
  if (!is.null(ea_noise_var)) {
    if (is.character(ea_noise_var)) {
      if (length(ea_noise_var) != 1L || !ea_noise_var %in% names(smp_data))
        stop("ea_noise_var must name a column of smp_data, or be a single number.")
      v <- smp_data[[ea_noise_var]]
      if (!is.numeric(v) || any(!is.finite(v[!is.na(v)])) || any(v < 0, na.rm = TRUE))
        stop("ea_noise_var: the column must be numeric, finite and non-negative.")
    } else if (!(is.numeric(ea_noise_var) && length(ea_noise_var) == 1L && is.finite(ea_noise_var) && ea_noise_var >= 0)) {
      stop("ea_noise_var must name a column of smp_data, or be a single non-negative number.")
    }
  }
  if (!is.null(ea_id)) {
    if (!is.character(ea_id) || length(ea_id) != 1L || !ea_id %in% names(smp_data) || !ea_id %in% names(pop_data))
      stop("ea_id must name a column that is in both smp_data and pop_data.")
  }
  if (!is.null(ea_var) && !(is.numeric(ea_var) && length(ea_var) == 1L && is.finite(ea_var) && ea_var >= 0))
    stop("ea_var must be a single non-negative number.")
  invisible(TRUE)
}

# Internal: the EA columns attached to the bootstrap's sample and population data, from the framework's
# data (same rows, same order, as the weights). EA ids become integer codes shared by both data sets.
.megb_ea_columns <- function(fwk, ea_noise_var, ea_id, n_smp, n_pop) {
  if (nrow(fwk$smp_data) != n_smp || nrow(fwk$pop_data) != n_pop)
    stop("boot_truth = \"ea\": the bootstrap data do not line up with the input rows. Set boot_truth = \"area\".")
  smp_s2 <- if (is.null(ea_noise_var)) NULL
            else if (is.character(ea_noise_var)) as.numeric(fwk$smp_data[[ea_noise_var]])
            else rep(as.numeric(ea_noise_var), n_smp)
  smp_id <- pop_id <- NULL
  if (!is.null(ea_id)) {
    pid <- as.character(fwk$pop_data[[ea_id]]); sid <- as.character(fwk$smp_data[[ea_id]])
    lev <- sort(unique(c(pid, sid)))
    pop_id <- match(pid, lev); smp_id <- match(sid, lev)
    if (anyNA(pop_id)) stop("ea_id has missing values in pop_data.")
  }
  list(smp_s2 = smp_s2, smp_id = smp_id, pop_id = pop_id)
}
