# Variance estimation for direct estimates from clustered household surveys.
# These functions implement the linearized (ultimate cluster) variance, the
# rescaled cluster bootstrap and the smoothing for domains with one PSU that
# are used by direct() when var_method is "linearized" or "cluster_bootstrap".


# Indicators that are means of a household level variable, for which the
# linearized variance is available. Returns NULL for other indicators.
dir_linear_variable <- function(indicator_name, y, threshold) {
  if (indicator_name == "Mean") {
    return(y)
  }
  if (indicator_name == "Head_Count") {
    return(as.numeric(y < threshold))
  }
  if (indicator_name == "Poverty_Gap") {
    return((y < threshold) * (threshold - y) / threshold)
  }
  NULL
}


# Resolves the variance method from the arguments of direct().
dir_resolve_var_method <- function(var, var_method, HT, cluster) {
  if (!isTRUE(var)) {
    return("none")
  }
  if (isTRUE(HT)) {
    if (!is.null(var_method) && var_method != "HT") {
      stop(strwrap(prefix = " ", initial = "",
                   "HT = TRUE can only be combined with var_method = 'HT' or
                   var_method = NULL."))
    }
    if (!is.null(cluster)) {
      warning(strwrap(prefix = " ", initial = "",
                      "The Horvitz-Thompson variance treats households as
                      sampled independently. The cluster argument is ignored.
                      Use var_method = 'linearized' to account for
                      clustering."), call. = FALSE)
    }
    return("HT")
  }
  if (!is.null(var_method)) {
    return(var_method)
  }
  if (!is.null(cluster)) {
    return("linearized")
  }
  warning(strwrap(prefix = " ", initial = "",
                  "No cluster (PSU) variable was supplied. The variance is
                  estimated by a household level bootstrap that ignores
                  clustering and can understate the variance of estimates from
                  clustered surveys. Supply cluster to use the linearized
                  variance, or set var_method = 'bootstrap' to keep the
                  household level bootstrap without this warning."),
          call. = FALSE)
  "bootstrap"
}


# Builds the cells used for variance estimation. A cell is a stratum within a
# domain. If a stratum within a domain holds only one PSU, the strata of that
# domain are collapsed in cell and psu, so the domain forms a single cell. The
# cells before collapsing are kept in cell_full and psu_full. They are used by
# the smoothing of single PSU strata in dir_strata_smoothed().
dir_design_cells <- function(domain, cluster, strata) {
  domain <- as.character(domain)
  cluster <- as.character(cluster)
  if (is.null(strata)) {
    strata <- rep("1", length(domain))
  }
  strata <- as.character(strata)
  cell <- paste(domain, strata, sep = ":_:")
  psu <- paste(domain, strata, cluster, sep = ":_:")
  cell_full <- cell
  psu_full <- psu
  n_psu_cell <- tapply(psu, cell, function(p) length(unique(p)))
  lonely <- n_psu_cell[cell] < 2
  collapse_dom <- unique(domain[lonely])
  collapse <- domain %in% collapse_dom
  cell[collapse] <- domain[collapse]
  psu[collapse] <- paste(domain[collapse], cluster[collapse], sep = ":_:")
  n_psu_dom <- tapply(psu, domain, function(p) length(unique(p)))
  list(cell = cell, psu = psu, n_psu_dom = n_psu_dom,
       cell_full = cell_full, psu_full = psu_full, stratum = strata,
       lonely_cells = any(n_psu_cell < 2),
       collapsed_domains = setdiff(collapse_dom,
                                   names(n_psu_dom)[n_psu_dom < 2]))
}


# Linearized variance of the weighted mean of x in each domain. The PSUs are
# treated as sampled with replacement within each cell (ultimate cluster
# approximation). With correction = "standard", the squared deviations of the
# PSU totals from their cell mean are multiplied by m / (m - 1). This is the
# usual estimator, as in the survey package. With correction = "cr2", each
# squared deviation gets the CR2 factor of dir_cr2_coef() under the working
# model cr2_model. Returns a named vector over the levels of domain, with the
# attribute "cr2_fallback" that names the domains where the CR2 factor could
# not be formed and m / (m - 1) was used.
dir_linearized_var <- function(x, w, domain, cell, psu,
                               correction = "cr2",
                               cr2_model = "equal",
                               by_cell = FALSE) {
  dom_levels <- levels(domain)
  dom_chr <- as.character(domain)
  W <- tapply(w, domain, sum)[dom_chr]
  xbar <- (tapply(w * x, domain, sum) / tapply(w, domain, sum))[dom_chr]
  z <- as.vector(w * (x - xbar) / W)
  t_psu <- tapply(z, psu, sum)
  w_psu <- as.vector(tapply(w, psu, sum)[names(t_psu)])
  first <- match(names(t_psu), psu)
  psu_cell <- cell[first]
  psu_dom <- dom_chr[first]
  out <- stats::setNames(rep(NA_real_, length(dom_levels)), dom_levels)
  cell_levels <- unique(psu_cell)
  out_cell <- stats::setNames(rep(NA_real_, length(cell_levels)), cell_levels)
  fallback <- character(0)
  for (d in unique(psu_dom)) {
    k <- which(psu_dom == d)
    if (length(k) < 2) next
    t <- as.vector(t_psu[k])
    h <- psu_cell[k]
    m_h <- as.vector(table(h)[h])
    dev <- t - stats::ave(t, h)
    # A cell with one PSU has a deviation of zero and contributes nothing.
    g <- ifelse(m_h > 1, m_h / pmax(m_h - 1, 1), 0)
    part <- g * dev^2
    if (correction == "cr2") {
      p_cr2 <- dir_cr2_parts(a = w_psu[k] / sum(w_psu[k]), h = h, dev = dev,
                             model = cr2_model)
      if (is.null(p_cr2)) {
        fallback <- c(fallback, d)
      } else {
        part <- p_cr2
      }
    }
    out[d] <- sum(part)
    out_cell[unique(h)] <- tapply(part, h, sum)[unique(h)]
  }
  if (by_cell) out <- out_cell
  attr(out, "cr2_fallback") <- fallback
  out
}


# CR2 corrections for the linearized variance of one domain (Bell and
# McCaffrey, 2002). The PSU totals of the linearized variable are
# t = (I - a 1') t0, where a holds the PSU shares of the domain weight and t0
# are independent PSU totals, t0_c = a_c (ybar_c - mu). The deviations from
# the cell means are r = C t, where C centers within cells. Under a working
# model var(t0_k) = phi_k, the expected squared deviation of PSU c is
# (M phi)_c with M = (C (I - a 1'))^2, squared element by element.
#
# Working model "equal": every PSU mean ybar_c has the same variance sigma^2,
# so phi = sigma^2 a^2. The weight corrected variance pools sigma^2 over the
# PSUs of the domain, sigma2_hat = sum(r_c^2 / a_c) / sum((M a^2)_c / a_c), and
# gives each PSU the part sigma2_hat a_c^2. Without strata,
# sum(r_c^2 / a_c) = sum(a_c (ybar_c - ybar)^2) and sum((M a^2)_c / a_c) =
# 1 - sum(a^2), so the variance is sigma2_hat sum(a^2) with
# sigma2_hat = sum(a_c (ybar_c - ybar)^2) / (1 - sum(a^2)). It is unbiased
# under the working model. With two PSUs it equals the CR2 estimator with
# factors phi_c / (M phi)_c.
#
# Working model "inverse_share": the variance of ybar_c is proportional to
# 1 / a_c, so phi = a, as when households are independent with equal
# variance. Each PSU gets the CR2 factor g_c = phi_c / (M phi)_c, which makes
# g_c r_c^2 unbiased for var(t0_c). Without strata g_c = 1 / (1 - a_c).
#
# With equal shares and one cell, both give m / (m - 1). A PSU that is alone
# in its cell has a deviation of zero. It gets a part of zero and is smoothed
# separately. Returns the part of each PSU, or NULL if the correction cannot
# be formed, which happens only if every deviation is zero by construction.
dir_cr2_parts <- function(a, h, dev, model = "equal") {
  m <- length(a)
  phi <- if (model == "equal") a^2 else a
  if (length(unique(h)) == 1) {
    # One cell: (M phi)_c = (1 - a_c)^2 phi_c + a_c^2 (sum(phi) - phi_c).
    denom <- (1 - a)^2 * phi + a^2 * (sum(phi) - phi)
  } else {
    C <- diag(m) - outer(h, h, "==") / as.vector(table(h)[h])
    B <- diag(m) - outer(a, rep(1, m))
    denom <- as.vector(((C %*% B)^2) %*% phi)
  }
  alone <- as.vector(table(h)[h]) < 2
  if (!any(!alone) || any(!is.finite(denom[!alone])) ||
      any(denom[!alone] <= 1e-12 * max(phi))) {
    return(NULL)
  }
  part <- rep(0, m)
  if (model == "equal") {
    sigma2 <- sum(dev[!alone]^2 / a[!alone]) / sum(denom[!alone] / a[!alone])
    part[!alone] <- sigma2 * a[!alone]^2
  } else {
    part[!alone] <- phi[!alone] / denom[!alone] * dev[!alone]^2
  }
  part
}


# Sum of the squared PSU shares of the domain weight, for each domain.
dir_share_sq <- function(w, domain, psu) {
  w_psu <- tapply(w, psu, sum)
  dom_psu <- as.character(domain)[match(names(w_psu), psu)]
  W <- tapply(w, domain, sum)[dom_psu]
  tapply(as.vector((w_psu / W)^2),
         factor(dom_psu, levels = levels(domain)), sum)
}


# Household level variance of the weighted mean of x in each domain. The
# households are treated as independent draws and the deviations are centered
# on the domain mean.
dir_household_var <- function(x, w, domain) {
  W <- tapply(w, domain, sum)[as.character(domain)]
  xbar <- (tapply(w * x, domain, sum) /
             tapply(w, domain, sum))[as.character(domain)]
  z <- w * (x - xbar) / W
  n <- tapply(z, domain, length)
  s <- tapply(z^2, domain, sum)
  ifelse(n > 1, n / (n - 1) * s, NA_real_)
}


# Rescaled bootstrap multipliers (Rao and Wu, 1988). In each cell with m units,
# m - 1 units are drawn with replacement and each drawn unit receives the
# multiplier (number of draws) * m / (m - 1). Units in cells with one unit
# keep a multiplier of one. Returns a matrix with one row per unit and B
# columns.
dir_rescaled_multipliers <- function(unit_cell, B) {
  n_unit <- length(unit_cell)
  mult <- matrix(1, nrow = n_unit, ncol = B)
  idx_by_cell <- split(seq_len(n_unit), unit_cell)
  for (idx in idx_by_cell) {
    m <- length(idx)
    if (m < 2) next
    for (b in seq_len(B)) {
      draws <- idx[sample.int(m, m - 1, replace = TRUE)]
      counts <- tabulate(match(draws, idx), nbins = m)
      mult[idx, b] <- counts * m / (m - 1)
    }
  }
  mult
}


# Bootstrap variance of an indicator in each domain from replicate weights.
# mult has one row per household and one column per replicate.
dir_replicate_var <- function(direct_estimator, y, w, domain, mult, threshold,
                              X_calib, totals) {
  dom_levels <- levels(domain)
  B <- ncol(mult)
  idx_by_dom <- split(seq_along(y), domain)
  reps <- matrix(NA_real_, nrow = B, ncol = length(dom_levels))
  for (b in seq_len(B)) {
    wb <- w * mult[, b]
    if (!is.null(X_calib)) {
      pos <- wb > 0
      g <- tryCatch(suppressWarnings(
        calibWeights(X_calib[pos, , drop = FALSE], wb[pos], totals)),
        error = function(e) NULL)
      if (is.null(g)) next
      wb[pos] <- g * wb[pos]
    }
    thr <- threshold
    if (inherits(thr, "function")) {
      pos <- wb > 0
      thr <- thr(y[pos], wb[pos])
    }
    reps[b, ] <- vapply(idx_by_dom, function(i) {
      i <- i[wb[i] > 0]
      if (length(i) == 0) return(NA_real_)
      direct_estimator(y = y[i], weights = wb[i], threshold = thr)
    }, numeric(1))
  }
  list(var = apply(reps, 2, var, na.rm = TRUE),
       n_success = colSums(!is.na(reps)))
}


# Within PSU household variance of the weighted mean of x in each domain. It
# is computed like dir_household_var(), but each household is centered on the
# weighted mean of its own PSU. It measures the variation within PSUs only.
# The degrees of freedom are corrected for the number of PSU means.
dir_within_psu_var <- function(x, w, domain, psu) {
  W <- tapply(w, domain, sum)[as.character(domain)]
  xbar <- (tapply(w * x, psu, sum) / tapply(w, psu, sum))[psu]
  z <- as.vector(w * (x - xbar) / W)
  n <- tapply(z, domain, length)
  m <- tapply(psu, domain, function(p) length(unique(p)))
  s <- tapply(z^2, domain, sum)
  # Centering on m PSU means uses m degrees of freedom. With one PSU this
  # equals the factor n / (n - 1) of dir_household_var().
  ifelse(n > m, n / (n - m) * s, NA_real_)
}


# Pooled multipliers for the smoothing of domains with one PSU. Over the
# domains with two or more PSUs in a group, the multiplier is the sum of the
# clustered variances divided by the sum of the reference variances. Groups
# without such domains use the ratio over all groups.
dir_pooled_ratio <- function(v_clust, v_ref, n_psu, group) {
  group <- as.character(unname(group))
  groups <- unique(group)
  ok <- n_psu >= 2 & is.finite(v_clust) & is.finite(v_ref) & v_ref > 0
  overall <- if (any(ok)) sum(v_clust[ok]) / sum(v_ref[ok]) else NA_real_
  by_group <- vapply(groups, function(g) {
    sel <- ok & group == g
    if (any(sel)) sum(v_clust[sel]) / sum(v_ref[sel]) else overall
  }, numeric(1))
  n_used <- vapply(groups, function(g) sum(ok & group == g), numeric(1))
  names(by_group) <- names(n_used) <- groups
  list(pooled = unname(by_group[group]), by_group = by_group,
       n_used = n_used, overall = overall)
}


# Pooled between PSU variance for the smoothing of domains with one PSU. In a
# domain with two or more PSUs, the clustered variance minus the within PSU
# variance estimates the between PSU variance times the sum of the squared PSU
# shares of the domain weight. Within a group, the pooled between PSU variance
# is the sum of these differences divided by the sum of the squared shares,
# over the domains with two or more PSUs. A domain with one PSU has a share of
# one, so its variance is its household level variance plus the pooled value.
#
# groups is a data frame with one row per domain and one column per level of
# deff_group, from the finest to the coarsest. A pooled value is accepted if
# the contributing domains hold at least min_psu PSUs and the value is
# positive. Otherwise the next coarser level is tried, and finally all
# domains together. If no level qualifies, the value over all domains is
# used, set to zero if negative. Returns the value and the level used for
# each domain.
dir_pooled_between <- function(v_clust, v_within, share_sq, n_psu, groups,
                               min_psu = 20) {
  if (!is.data.frame(groups)) {
    groups <- data.frame(group = as.character(unname(groups)))
  }
  groups$all <- "all"
  ok <- n_psu >= 2 & is.finite(v_clust) & is.finite(v_within) &
    is.finite(share_sq)
  pool <- function(sel) {
    sel <- sel & ok
    if (!any(sel)) return(c(value = NA_real_, n = 0))
    c(value = sum(v_clust[sel] - v_within[sel]) / sum(share_sq[sel]),
      n = sum(n_psu[sel]))
  }
  n_dom <- length(n_psu)
  value <- rep(NA_real_, n_dom)
  level <- rep(NA_character_, n_dom)
  n_used <- rep(NA_real_, n_dom)
  for (d in seq_len(n_dom)) {
    for (lv in names(groups)) {
      p <- pool(groups[[lv]] == groups[[lv]][d])
      if (lv == "all" || (p[["n"]] >= min_psu && is.finite(p[["value"]]) &&
                          p[["value"]] > 0)) {
        value[d] <- max(0, p[["value"]])
        level[d] <- lv
        n_used[d] <- p[["n"]]
        break
      }
    }
  }
  list(pooled = value, level = level, n_psu_used = n_used)
}


# Linearized variance of the mean, the head count ratio and the poverty gap,
# built cell by cell. A cell is a stratum within a domain, and without strata
# it is the whole domain. Strata are not collapsed.
#
# The domain mean is sum_h S_h ybar_h, where S_h is the share of stratum h in
# the domain weight, or a known population share. The variance is
# sum_h S_h^2 V_h.
#
# A cell with two or more PSUs gets the CR2 variance of its mean with the PSU
# shares a_c of the cell weight, see dir_cr2_parts(). Under the default working
# model "equal" this is the weight corrected variance sigma2_hat sum(a_c^2),
# with sigma2_hat = sum(a_c (ybar_c - ybar_h)^2) / (1 - sum(a_c^2)). With
# lin_correction = "standard", a domain without single PSU cells instead gets
# the usual domain level linearized variance, which matches survey::svyby().
#
# A cell with one PSU gets V_hh + B. V_hh is its household level variance. B
# is the pooled between PSU variance of dir_pooled_between(), built from the
# cells with two or more PSUs, by group of deff_group crossed with the stratum
# label, then by stratum label over all domains (the national value for that
# stratum), then over all cells.
#
# In a one status cell, every household has the same value of the variable, so
# the variance around the cell mean is zero. If center gives a model estimate
# for the cell, the household and PSU deviations are taken from it instead.
# One status cells do not enter the pool for B.
#
# Returns the variance of each domain, the CR2 fallback domains, a table of the
# pooled values by group and stratum, and counts for reporting.
dir_cell_variance <- function(x, w, domain, cells, deff_group,
                              lin_correction = "cr2",
                              smooth_correction = "cr2",
                              cr2_model = "equal", min_psu = 20,
                              single_psu = "smooth", stratum_share = NULL,
                              center = NULL, fpc = NULL,
                              indicator_name = "") {
  dom_levels <- levels(domain)
  cell <- cells$cell_full
  psu <- cells$psu_full
  cell_f <- factor(cell, levels = unique(cell))
  cl <- levels(cell_f)
  first <- match(cl, cell)
  cell_dom <- as.character(domain)[first]
  cell_str <- cells$stratum[first]
  n_cell <- length(cl)
  idx <- split(seq_along(x), cell_f)[cl]
  n_psu_cell <- vapply(idx, function(i) length(unique(psu[i])), numeric(1))
  W_cell <- vapply(idx, function(i) sum(w[i]), numeric(1))
  W_dom <- tapply(w, domain, sum)[cell_dom]
  S <- as.vector(W_cell / W_dom)
  if (!is.null(stratum_share)) {
    S <- as.vector(stratum_share[first])
  }

  # Cell level pieces. center_c is the value the deviations are taken from:
  # the cell mean, or the model estimate in a one status cell.
  one_status <- vapply(idx, function(i) length(unique(x[i])) == 1, logical(1))
  center_c <- vapply(idx, function(i) sum(w[i] * x[i]) / sum(w[i]),
                     numeric(1))
  centered <- rep(FALSE, n_cell)
  if (!is.null(center)) {
    m <- center[first]
    use <- one_status & is.finite(m)
    center_c[use] <- m[use]
    centered <- use
  }
  cell_var <- function(i, ctr, model, correction) {
    # Variance of the cell mean from its PSUs, deviations from ctr.
    p <- psu[i]
    Wc <- tapply(w[i], p, sum)
    a <- as.vector(Wc / sum(w[i]))
    ybar_c <- as.vector(tapply(w[i] * x[i], p, sum) / Wc)
    m_c <- length(a)
    if (m_c < 2) return(NA_real_)
    dev <- a * (ybar_c - ctr)
    if (correction == "standard") {
      return(m_c / (m_c - 1) * sum((dev - mean(dev))^2))
    }
    if (model == "equal") {
      return(sum(a * (ybar_c - ctr)^2) / (1 - sum(a^2)) * sum(a^2))
    }
    parts <- dir_cr2_parts(a, rep(1, m_c), dev, model)
    if (is.null(parts)) NA_real_ else sum(parts)
  }
  hh_var <- function(i, ctr) {
    n <- length(i)
    if (n < 2) return(NA_real_)
    z <- w[i] * (x[i] - ctr) / sum(w[i])
    n / (n - 1) * sum(z^2)
  }
  within_var <- function(i) {
    p <- psu[i]
    n <- length(i)
    m_c <- length(unique(p))
    if (n <= m_c) return(NA_real_)
    xb <- (tapply(w[i] * x[i], p, sum) / tapply(w[i], p, sum))[p]
    z <- w[i] * (x[i] - xb) / sum(w[i])
    n / (n - m_c) * sum(z^2)
  }
  v_hh <- vapply(seq_len(n_cell), function(k) hh_var(idx[[k]], center_c[k]),
                 numeric(1))
  v_cell <- vapply(seq_len(n_cell), function(k) {
    cell_var(idx[[k]], center_c[k], cr2_model, lin_correction)
  }, numeric(1))
  u_pool <- vapply(seq_len(n_cell), function(k) {
    cell_var(idx[[k]], center_c[k], cr2_model, smooth_correction)
  }, numeric(1))
  v_within <- vapply(idx, within_var, numeric(1))
  share_sq <- vapply(idx, function(i) {
    sum((tapply(w[i], psu[i], sum) / sum(w[i]))^2)
  }, numeric(1))

  # Pool for B. One status cells carry no information on it.
  gd <- deff_group[match(cell_dom, dom_levels), , drop = FALSE]
  groups <- data.frame(lapply(gd, function(g) paste(g, cell_str,
                                                    sep = " x ")),
                       check.names = FALSE, stringsAsFactors = FALSE)
  groups$stratum <- cell_str
  pool_n <- ifelse(one_status, 1, n_psu_cell)
  between <- dir_pooled_between(v_clust = ifelse(one_status, NA, u_pool),
                                v_within = v_within, share_sq = share_sq,
                                n_psu = pool_n, groups = groups,
                                min_psu = min_psu)
  single <- n_psu_cell < 2
  if (single_psu == "smooth") {
    v_single <- v_hh + between$pooled
  } else {
    v_single <- rep(NA_real_, n_cell)
  }

  # A centered one status cell, with any number of PSUs, gets the household
  # level variance around the model estimate plus the pooled between PSU
  # variance times its sum of squared PSU shares. With one PSU this is
  # v_single.
  v_cell[centered] <- (v_hh + between$pooled * share_sq)[centered]
  uses_b <- (single & single_psu == "smooth") | centered

  # Finite population correction. f is the share of the cell's PSUs that
  # were sampled. The two stage estimator keeps the between PSU part with the
  # factor 1 - f and the within PSU (second stage) part in full,
  # V = (1 - f) U + f W, where U is the with replacement variance of the cell
  # and W its within PSU variance (Cochran, 1977, 11.24). A single PSU cell, or
  # a centered cell, has V_hh + (1 - f) B sum(a^2). Without a within PSU
  # variance (one household per PSU), W is taken as zero.
  if (!is.null(fpc)) {
    f_c <- fpc[first]
    w_c <- ifelse(is.finite(v_within), v_within, 0)
    multi <- !single & !centered
    v_cell[multi] <- ((1 - f_c) * v_cell + f_c * w_c)[multi]
    v_cell[centered] <- (v_hh + (1 - f_c) * between$pooled * share_sq)[centered]
    if (single_psu == "smooth") {
      v_single <- v_hh + (1 - f_c) * between$pooled
    }
  }

  # Combine. With lin_correction = "standard", domains without single PSU
  # cells keep the domain level variance. With fpc, every domain uses the
  # cell level variance.
  part <- ifelse(single, S^2 * v_single, S^2 * v_cell)
  v <- as.vector(tapply(part, factor(cell_dom, levels = dom_levels), sum))
  fallback <- character(0)
  if (lin_correction == "standard" && is.null(fpc)) {
    lv <- dir_linearized_var(x, w, domain, cell, psu,
                             correction = "standard")
    # Domains with a single PSU cell or a centered cell keep the cell level
    # variance. The others match survey::svyby.
    dom_single <- unique(cell_dom[single | centered])
    keep <- !(dom_levels %in% dom_single)
    v[keep] <- as.vector(lv[dom_levels])[keep]
  }
  finite_x <- vapply(idx, function(i) all(is.finite(x[i]) &
                                             is.finite(w[i])), logical(1))
  bad <- !single & is.na(v_cell) & finite_x & lin_correction == "cr2"
  if (any(bad)) fallback <- unique(cell_dom[bad])

  finest <- groups[[1]]
  deff <- dir_pooled_ratio(v_clust = ifelse(one_status, NA, u_pool),
                           v_ref = v_hh, n_psu = n_psu_cell, group = finest)
  deff1 <- dir_pooled_ratio(v_clust = ifelse(one_status, NA, u_pool),
                            v_ref = v_within, n_psu = n_psu_cell,
                            group = finest)
  keep_row <- !duplicated(finest)
  table <- data.frame(deff_group = as.character(gd[[1]])[keep_row],
                      stratum = cell_str[keep_row],
                      indicator = indicator_name,
                      between_var = between$pooled[keep_row],
                      pool_level = between$level[keep_row],
                      n_psu_pooled = between$n_psu_used[keep_row],
                      deff = unname(deff$by_group[finest[keep_row]]),
                      deff1 = unname(deff1$by_group[finest[keep_row]]),
                      stringsAsFactors = FALSE)
  first_level <- names(groups)[1]
  counts <- data.frame(
    indicator = indicator_name,
    cells = n_cell,
    single_psu_cells = sum(single),
    single_cells_national_B = sum(uses_b & between$level != first_level),
    single_cells_zero_B = sum(uses_b & between$pooled == 0, na.rm = TRUE),
    one_status_cells = sum(one_status),
    one_status_centered = sum(centered),
    cr2_fallback = length(fallback),
    stringsAsFactors = FALSE)
  list(v = v, fallback = fallback, table = table, counts = counts)
}


# Main function. Returns, for one indicator, a list of the same shape as
# direct_variance(): the point estimates plus varByDomain and varMethod.
direct_variance_cluster <- function(direct_estimator,
                                    indicator_name,
                                    indicator,
                                    y_vec,
                                    weights_vec,
                                    domain,
                                    design_cells,
                                    var_method,
                                    single_psu,
                                    deff_group,
                                    threshold,
                                    multipliers,
                                    X_calib,
                                    totals,
                                    B,
                                    lin_correction = "cr2",
                                    smooth_correction = "cr2",
                                    cr2_model = "equal",
                                    smooth_min_psu = 20,
                                    stratum_share = NULL,
                                    center = NULL,
                                    fpc = NULL) {
  if (!is.data.frame(deff_group)) {
    deff_group <- data.frame(group = as.character(unname(deff_group)))
  }
  dom_levels <- levels(domain)
  n_psu <- as.vector(design_cells$n_psu_dom[dom_levels])
  thr_point <- threshold
  if (inherits(thr_point, "function")) {
    thr_point <- thr_point(y_vec, weights_vec)
  }
  x_lin <- dir_linear_variable(indicator_name, y_vec, thr_point)
  use_lin <- var_method == "linearized" && !is.null(x_lin)
  n_success <- rep(B, length(dom_levels))

  cr2_fallback <- character(0)
  if (use_lin) {
    # Filled in by dir_cell_variance() below.
    v_clust <- rep(NA_real_, length(dom_levels))
    method <- "linearized"
  } else {
    rv <- dir_replicate_var(direct_estimator = direct_estimator, y = y_vec,
                            w = weights_vec, domain = domain,
                            mult = multipliers$psu, threshold = threshold,
                            X_calib = X_calib, totals = totals)
    v_clust <- rv$var
    n_success <- rv$n_success
    method <- "cluster_bootstrap"
  }
  v_clust[n_psu < 2] <- NA_real_

  deff_table <- NULL
  single <- n_psu < 2
  counts <- NULL
  if (use_lin) {
    sm <- dir_cell_variance(x = x_lin, w = weights_vec, domain = domain,
                            cells = design_cells, deff_group = deff_group,
                            lin_correction = lin_correction,
                            smooth_correction = smooth_correction,
                            cr2_model = cr2_model, min_psu = smooth_min_psu,
                            single_psu = single_psu,
                            stratum_share = stratum_share,
                            center = center[[indicator_name]],
                            fpc = fpc,
                            indicator_name = indicator_name)
    v_clust <- sm$v
    cr2_fallback <- union(cr2_fallback, sm$fallback)
    if (any(single) || isTRUE(design_cells$lonely_cells) ||
        sm$counts$one_status_centered > 0) {
      deff_table <- sm$table
    }
    counts <- sm$counts
  } else if (any(single) && single_psu == "smooth") {
    psu <- design_cells$psu
    if (!is.null(x_lin)) {
      v_hh <- as.vector(dir_household_var(x_lin, weights_vec,
                                          domain)[dom_levels])
      v_within <- as.vector(dir_within_psu_var(x_lin, weights_vec, domain,
                                               psu)[dom_levels])
    } else {
      boot_hh <- function(mult) {
        dir_replicate_var(direct_estimator = direct_estimator, y = y_vec,
                          w = weights_vec, domain = domain, mult = mult,
                          threshold = threshold, X_calib = X_calib,
                          totals = totals)$var
      }
      v_hh <- boot_hh(multipliers$household)
      v_within <- boot_hh(multipliers$within_psu)
    }
    share_sq <- as.vector(dir_share_sq(weights_vec, domain, psu)[dom_levels])
    # The pooled between PSU variance uses the linearized variance with
    # smooth_correction, which can differ from the reported lin_correction.
    v_pool <- v_clust
    if (use_lin && smooth_correction != lin_correction) {
      lv <- dir_linearized_var(x = x_lin, w = weights_vec, domain = domain,
                               cell = design_cells$cell,
                               psu = design_cells$psu,
                               correction = smooth_correction,
                               cr2_model = cr2_model)
      cr2_fallback <- union(cr2_fallback, attr(lv, "cr2_fallback"))
      v_pool <- as.vector(lv[dom_levels])
      v_pool[n_psu < 2] <- NA_real_
    }
    between <- dir_pooled_between(v_clust = v_pool, v_within = v_within,
                                  share_sq = share_sq, n_psu = n_psu,
                                  groups = deff_group, min_psu = smooth_min_psu)
    if (any(single & between$pooled == 0, na.rm = TRUE)) {
      warning(strwrap(prefix = " ", initial = "",
                      paste0("For ", indicator_name, ", the pooled between PSU
                             variance is zero even over all domains. Single
                             PSU domains get only their household level
                             variance.")), call. = FALSE)
    }
    finest <- as.character(unname(deff_group[[1]]))
    deff <- dir_pooled_ratio(v_clust = v_pool, v_ref = v_hh, n_psu = n_psu,
                             group = finest)
    deff1 <- dir_pooled_ratio(v_clust = v_pool, v_ref = v_within,
                              n_psu = n_psu, group = finest)
    v_clust[single] <- v_hh[single] + between$pooled[single]
    first <- !duplicated(finest)
    deff_table <- data.frame(deff_group = finest[first],
                             stratum = NA_character_,
                             indicator = indicator_name,
                             between_var = between$pooled[first],
                             pool_level = between$level[first],
                             n_psu_pooled = between$n_psu_used[first],
                             deff = unname(deff$by_group[finest[first]]),
                             deff1 = unname(deff1$by_group[finest[first]]))
  }

  indicator$varByDomain <- data.frame(Domain = dom_levels, var = v_clust)
  indicator$var <- NA_real_
  indicator$varMethod <- method
  indicator$n_success <- n_success
  indicator$cr2_fallback <- cr2_fallback
  indicator$counts <- counts
  indicator$deff <- deff_table
  indicator
}


# Sampling fraction of PSUs in each domain by stratum cell, from the fpc
# variable of direct(). Values above one are population numbers of PSUs in
# the cell. Values in (0, 1] are sampling fractions. The two kinds cannot be
# mixed. The value must be constant within each cell. Returns the fraction
# for each household.
dir_fpc_fraction <- function(v, cells) {
  v <- as.numeric(v)
  cell <- cells$cell_full
  ok <- tapply(v, cell, function(x) !anyNA(x) && length(unique(x)) == 1)
  if (!all(ok)) {
    stop(strwrap(prefix = " ", initial = "",
                 "fpc must be constant and not missing within each stratum of
                 each domain."), call. = FALSE)
  }
  if (any(v <= 0)) {
    stop("fpc must be positive.", call. = FALSE)
  }
  m <- tapply(cells$psu_full, cell, function(p) length(unique(p)))[cell]
  if (all(v <= 1)) {
    f <- v
  } else if (all(v >= 1)) {
    if (any(v < m)) {
      stop(strwrap(prefix = " ", initial = "",
                   "fpc gives fewer population PSUs than were sampled in some
                   stratum of a domain."), call. = FALSE)
    }
    f <- as.vector(m / v)
  } else {
    stop(strwrap(prefix = " ", initial = "",
                 "fpc must hold either population numbers of PSUs (all at
                 least one) or sampling fractions (all at most one)."),
         call. = FALSE)
  }
  as.vector(f)
}
