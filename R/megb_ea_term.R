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
  ## the three tapply(., f, sum) of earlier versions in one compiled pass, the same sums to the last bit
  G  <- group_sums_cpp(cbind(1 / v, r / v, r^2 / v), as.integer(f), nlevels(f))
  A  <- G[, 1]
  Bv <- G[, 2]
  Q  <- G[, 3]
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
#
# Pseudo-EAs (megb(ea_size = ) or megb(ea_count = ), 18-19 Dec 2026). pop_ea_m, when given, is the number of EAs m_k of each population
# row's unit (constant within a unit). ea_id then names population units that may hold several EAs (for example
# Ethiopia's Kebeles), and each unit k counts as m_k equal EAs. A sample row linked to unit k is one of those EAs,
# so several sample rows may share a unit id, and m_k is raised to the number n_k of sample rows linked to k.
# The unit's error is the mean of its m_k EA errors,
#   A_k = (sum of the linked sample rows' a_j + sqrt(sigma_a^2 (m_k - n_k)) z_k) / m_k,
# which is what splitting the unit into m_k equal EA rows gives for the area mean. Its share s_k of the area then
# adds sigma_a^2 s_k^2 / m_k to the truth's variance, in place of sigma_a^2 s_k^2. The back-transformation keeps
# the within-unit part sigma_a^2 (1 - 1/m_k) in its variance term (re_shift is per population row).
# scale_pop and scale_smp (boot_var_model = "predicted", R/megb_var_model.R): factors of sigma_a^2 for the population
# and the sample rows. An EA of several population rows has the mean of its rows' factors. NULL: 1 everywhere.
.megb_ea_setup <- function(sigma_a2, n_pop, pop_ea_id, smp_ea_id, pool_sd, corrected_bt, e_smp = NULL,
                           pop_ea_m = NULL, scale_pop = NULL, scale_smp = NULL) {
  pseudo <- !is.null(pop_ea_m)
  if (pseudo && is.null(pop_ea_id)) stop("ea_size needs ea_id.")
  if (is.null(pop_ea_id)) {
    pop_ea <- seq_len(n_pop); ea_lev <- NULL
  } else {
    ea_lev <- .megb_sort(unique(as.character(pop_ea_id)))
    pop_ea <- match(as.character(pop_ea_id), ea_lev)
  }
  n_ea <- if (is.null(ea_lev)) n_pop else length(ea_lev)
  smp_match <- NULL
  if (!is.null(smp_ea_id) && !is.null(ea_lev)) {
    ids <- as.character(smp_ea_id)
    if (!pseudo && anyDuplicated(ids[!is.na(ids)]))
      stop("ea_id: each sampled EA must be one sample row (an EA-level model). Some ea_id values repeat in smp_data. ",
           "If the population rows are units larger than EAs (for example Kebeles), give ea_size.")
    smp_match <- match(ids, ea_lev)
  }
  unit_m <- unit_n <- NULL
  if (pseudo) {
    pop_ea_m <- as.numeric(pop_ea_m)
    if (length(pop_ea_m) != n_pop || anyNA(pop_ea_m) || any(pop_ea_m < 1))
      stop("ea_size: every population unit needs at least one EA.")
    unit_m <- as.numeric(tapply(pop_ea_m, factor(pop_ea, levels = seq_len(n_ea)), max))
    unit_n <- if (is.null(smp_match)) rep(0, n_ea) else tabulate(smp_match[!is.na(smp_match)], nbins = n_ea)
    unit_m <- pmax(unit_m, unit_n)
  }
  n_smp <- length(smp_ea_id)
  if (!is.null(e_smp) && NCOL(e_smp) >= 2L) {
    m_row <- rowMeans(e_smp); v_row <- apply(e_smp, 1, stats::var)
  } else {
    m_row <- rep(0, n_smp); v_row <- rep(if (is.finite(pool_sd)) pool_sd^2 else 0, n_smp)
  }
  sa_row  <- if (is.null(scale_smp)) sigma_a2 else sigma_a2 * scale_smp
  sa_ea   <- if (is.null(scale_pop)) sigma_a2
             else if (is.null(ea_lev)) sigma_a2 * scale_pop
             else sigma_a2 * as.numeric(tapply(scale_pop, factor(pop_ea, levels = seq_len(n_ea)), mean))
  lam_row <- ifelse(v_row > 0, pmin(1, sa_row / v_row), 0)
  sd_row  <- sqrt(pmax(sa_row - lam_row^2 * v_row, 0))
  lambda  <- if (n_smp) mean(lam_row) else 0
  re_shift <- 0
  if (isTRUE(attr(corrected_bt, "uses_re_var")) && sigma_a2 > 0) {
    s2bt <- .megb_bt_sigma2(corrected_bt)
    if (is.numeric(s2bt) && length(s2bt) == 1L && is.finite(s2bt))
      re_shift <- if (pseudo) -pmin(sigma_a2 / unit_m[pop_ea], s2bt) else -min(sigma_a2, s2bt)
  }
  list(sigma_a2 = sigma_a2, sigma_a2_ea = sa_ea, pop_ea = pop_ea, n_ea = n_ea, smp_match = smp_match, lambda = lambda,
       m_row = m_row, lam_row = lam_row, sd_row = sd_row, re_shift = re_shift,
       n_matched = if (is.null(smp_match)) 0L else sum(!is.na(smp_match)),
       pseudo = pseudo, unit_m = unit_m, unit_n = unit_n)
}

# Internal: the EA error of every population unit (pseudo-EAs), from z, one standard normal per unit, and the
# sampled EAs' errors a_rows (sample rows in the order of smp_match, ignored for unlinked rows). Callers draw z
# before a_rows, in the order of the plain path, so a unit with one EA and at most one linked sample row gets
# exactly the error it gets without ea_size.
.megb_ea_unit_errors <- function(ea, sigma_a2, z, a_rows) {
  a <- z * sqrt(sigma_a2 * (ea$unit_m - ea$unit_n))
  if (ea$n_matched > 0L) {
    m <- which(!is.na(ea$smp_match))
    a <- a + .megb_ea_tabsum(ea$smp_match[m], a_rows[m], ea$n_ea)
  }
  a / ea$unit_m
}
.megb_ea_tabsum <- function(idx, x, n) {
  out <- numeric(n); s <- rowsum(x, idx); out[as.integer(rownames(s))] <- s[, 1]; out
}

# Internal: the EA errors of every population row in replicate b. e_b: the replicate's sample errors e*
# (sample row order of smp_match). Draws from the RNG stream the caller has set.
.megb_ea_draw <- function(ea, e_b) {
  if (!isTRUE(ea$pseudo)) {
    a <- stats::rnorm(ea$n_ea, sd = sqrt(ea$sigma_a2_ea))
    if (ea$n_matched > 0L) {
      m <- which(!is.na(ea$smp_match))
      a[ea$smp_match[m]] <- ea$lam_row[m] * (e_b[m] - ea$m_row[m]) + ea$sd_row[m] * stats::rnorm(length(m))
    }
    return(a[ea$pop_ea])
  }
  z <- stats::rnorm(ea$n_ea)
  a_rows <- numeric(length(ea$lam_row))
  if (ea$n_matched > 0L) {
    m <- which(!is.na(ea$smp_match))
    a_rows[m] <- ea$lam_row[m] * (e_b[m] - ea$m_row[m]) + ea$sd_row[m] * stats::rnorm(length(m))
  }
  .megb_ea_unit_errors(ea, ea$sigma_a2_ea, z, a_rows)[ea$pop_ea]
}

# Internal: checks of megb()'s EA arguments against the input data.
.megb_check_ea_args <- function(ea_noise_var, ea_id, ea_var, smp_data, pop_data, ea_size = NULL, ea_count = NULL) {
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
  if (!is.null(ea_size)) {
    if (is.null(ea_id)) stop("ea_size needs ea_id, the population units that hold the EAs.")
    if (is.character(ea_size)) {
      if (length(ea_size) != 1L || !ea_size %in% names(pop_data))
        stop("ea_size must name a column of pop_data, or be a single positive number.")
      v <- pop_data[[ea_size]]
      if (!is.numeric(v) || anyNA(v) || any(!is.finite(v)) || any(v <= 0))
        stop("ea_size: the column must be numeric, finite and positive in every population row.")
      if (any(tapply(v, as.character(pop_data[[ea_id]]), function(z) diff(range(z))) > 1e-8 * max(v)))
        stop("ea_size: the column must be constant within each ea_id unit.")
    } else if (!(is.numeric(ea_size) && length(ea_size) == 1L && is.finite(ea_size) && ea_size > 0)) {
      stop("ea_size must name a column of pop_data, or be a single positive number.")
    }
  }
  if (!is.null(ea_count)) {
    if (!is.null(ea_size)) stop("Give ea_size or ea_count, not both.")
    if (is.null(ea_id)) stop("ea_count needs ea_id, the population units that hold the EAs.")
    if (!is.character(ea_count) || length(ea_count) != 1L || !ea_count %in% names(pop_data))
      stop("ea_count must name a column of pop_data.")
    v <- pop_data[[ea_count]]
    if (!is.numeric(v) || anyNA(v) || any(!is.finite(v)) || any(v < 1) || any(abs(v - round(v)) > 1e-8))
      stop("ea_count: the column must hold whole numbers of at least 1 in every population row.")
    if (any(tapply(v, as.character(pop_data[[ea_id]]), function(z) diff(range(z))) > 0))
      stop("ea_count: the column must be constant within each ea_id unit.")
  }
  invisible(TRUE)
}

# Internal: the number of EAs of each population row's unit, m_k = max(1, round(N_k / ea_size_k)), where N_k is the
# unit's population (the sum of its rows' pop_weights, or its row count without them). Raised later, in
# .megb_ea_setup, to the unit's number of linked sample rows.
.megb_ea_unit_m <- function(pop_id, pop_w, ea_size_row) {
  if (is.null(pop_w)) pop_w <- rep(1, length(pop_id))
  N_k <- as.numeric(tapply(as.numeric(pop_w), factor(pop_id), sum))[as.integer(factor(pop_id))]
  pmax(1, round(N_k / as.numeric(ea_size_row)))
}

# Internal: the EA columns attached to the bootstrap's sample and population data, from the framework's
# data (same rows, same order, as the weights). EA ids become integer codes shared by both data sets.
.megb_ea_columns <- function(fwk, ea_noise_var, ea_id, n_smp, n_pop, ea_size = NULL, pop_weights = NULL,
                             ea_count = NULL) {
  if (nrow(fwk$smp_data) != n_smp || nrow(fwk$pop_data) != n_pop)
    stop("boot_truth = \"ea\": the bootstrap data do not line up with the input rows. Set boot_truth = \"area\".")
  smp_s2 <- if (is.null(ea_noise_var)) NULL
            else if (is.character(ea_noise_var)) as.numeric(fwk$smp_data[[ea_noise_var]])
            else rep(as.numeric(ea_noise_var), n_smp)
  smp_id <- pop_id <- NULL
  if (!is.null(ea_id)) {
    pid <- as.character(fwk$pop_data[[ea_id]]); sid <- as.character(fwk$smp_data[[ea_id]])
    lev <- .megb_sort(unique(c(pid, sid)))
    pop_id <- match(pid, lev); smp_id <- match(sid, lev)
    if (anyNA(pop_id)) stop("ea_id has missing values in pop_data.")
    n_unlinked <- sum(is.na(sid) | !sid %in% pid)
    if (n_unlinked > 0L)
      message("megb(): ", n_unlinked, " of ", n_smp, " sample rows have no ea_id match in pop_data. ",
              "Their EA errors are drawn independently of the truth.")
  }
  pop_m <- NULL
  if (!is.null(ea_size)) {
    size_row <- if (is.character(ea_size)) fwk$pop_data[[ea_size]] else rep(as.numeric(ea_size), n_pop)
    pw <- if (!is.null(pop_weights) && length(fwk$pop_weights_vec) == n_pop) fwk$pop_weights_vec
          else if (!is.null(pop_weights) && pop_weights %in% names(fwk$pop_data)) fwk$pop_data[[pop_weights]] else NULL
    pop_m <- .megb_ea_unit_m(pop_id, pw, size_row)
  } else if (!is.null(ea_count)) {
    pop_m <- round(as.numeric(fwk$pop_data[[ea_count]]))   # the frame's EA count of each row's unit
  }
  list(smp_s2 = smp_s2, smp_id = smp_id, pop_id = pop_id, pop_m = pop_m)
}
