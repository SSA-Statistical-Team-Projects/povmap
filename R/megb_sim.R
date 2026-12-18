# Internal: simulation-based uncertainty for megb (uncertainty = "simulation", opt-in, 17 Dec 2026).
#
# The bootstrap (uncertainty = "bootstrap") builds a world, draws a sample and a truth from it, refits, and reads
# the MSE from the replicate errors. The simulation instead draws the area means themselves, given the sample, with
# the parameters drawn too. The reported variance is the variance of the draws. Each replication r
#
#  1. draws the fixed part. The sample's PSUs are resampled with replacement within each area (as many PSUs as the
#     area has), and every tree's leaves are refitted on the point fit's last EM target (the outcome minus the
#     point fit's area effect), with the survey weights times the PSU counts. The trees stay as fitted. The booster
#     part of each area follows the point estimate (fold model that held the area out for predict_sampled =
#     "crossfit", mean of the fold models for predict_unsampled = "foldmean", the full booster otherwise).
#  2. draws the variance components. They are estimated, by maximum likelihood, from the out-of-fold residuals
#     under the drawn fixed part, on a resample of whole sampled areas (each drawn area counts as a new area). With the EA term (boot_truth = "ea") the model is the
#     one of the J3 bootstrap, Var(e_j) = sigma_a^2 + s_j^2 (R/megb_ea_term.R), and sigma_a^2 is kept fixed when
#     ea_var is given. Without it the model is the point fit's, Var(e_j) = sigma_e^2 / w_j.
#  3. draws the area effects. A sampled area's u_d is drawn from its distribution given the ORIGINAL sample's
#     residuals under the drawn fixed part and variances, with precisions w_j / Var(e_j) (w_j the rescaled survey
#     weights, as in the point fit). An unsampled area's u_d is drawn from N(0, sigma_u^2).
#  4. draws the EA errors (EA term only). Every census EA gets a_j ~ N(0, sigma_a^2). A sampled EA (its ea_id is in
#     the population) is drawn given its own residual instead, a_j | u_d ~ N(lambda_j (r_j - u_d),
#     lambda_j s_j^2), lambda_j = sigma_a^2 / (sigma_a^2 + s_j^2). The area mean adds the population-weighted mean
#     of its EAs' errors, so the added variance is sigma_a^2 times the sum of the squared EA shares, as in J3.
#
# The draw of the area mean is the population-weighted mean of booster part + u_d + EA error. Point estimates are
# unchanged. Each replication has its own seed, so the result does not depend on the number of workers.
# Transformation "no" only: the area mean is then linear in the leaf values and the leaf aggregation is exact.

# Setup, once per fit. Arguments as in mse_megb(), after its domain sort.
.megb_sim_setup <- function(Y, smp_data, pop_data, dom_name, domains, pop_dom_idx, pw_pop, w, sort_smp,
                            cov_names, model, fold_fit, unit_pred_smp, gb_smp, predict_sampled,
                            predict_unsampled, ea_mode, ea_var, psu, gradient_params) {
  if (is.null(fold_fit) || is.null(fold_fit$fold_models))
    stop("uncertainty = \"simulation\" needs the fit's fold models (megb keeps them when mse = TRUE).")
  n <- length(Y); D <- length(domains)
  X_smp <- as.matrix(smp_data[, cov_names, drop = FALSE])
  X_pop <- as.matrix(pop_data[, cov_names, drop = FALSE])
  bst <- .megb_boot_trees(model$boosting)
  nr <- if (inherits(bst, "megb_forest")) NA_integer_ else tryCatch(
    xgboost::xgb.get.num.boosted.rounds(bst),
    error = function(e) {
      k <- gradient_params$nrounds; if (is.null(k)) k <- gradient_params$nround
      if (is.null(k)) stop("Could not determine the booster's number of rounds.")
      k
    })
  cfp <- identical(predict_sampled, "crossfit")
  cfu <- identical(predict_unsampled, "foldmean")
  d_smp <- as.character(smp_data[[dom_name]])
  CFB <- .megb_fold_boot_setup(fold_fit, X_smp, sort_smp, d_smp, X_pop, pop_dom_idx, domains, pw_pop,
                               use_leaf = TRUE, predict = cfp, predict_unsampled = cfu)
  # The full booster is needed for the areas the fold models do not cover.
  covered <- c(if (cfp) CFB$pos_all, if (cfu) CFB$posU)
  need_full <- length(setdiff(seq_len(D), covered)) > 0L
  # The point fit's last EM target: the outcome minus its area effect (unit_pred_smp - gb_smp).
  target <- Y - (unit_pred_smp - gb_smp)
  # PSUs: rows that share a PSU id within an area are drawn together. One PSU per row without ids.
  psu_key <- if (is.null(psu)) seq_len(n) else paste(d_smp, as.character(psu), sep = "\r")
  if (anyNA(psu_key)) stop("psu: the sample has missing PSU ids.")
  psu_f <- match(psu_key, unique(psu_key))
  psu_dom <- d_smp[match(seq_len(max(psu_f)), psu_f)]
  psu_by_dom <- split(seq_len(max(psu_f)), factor(psu_dom, levels = unique(psu_dom)))
  wl <- if (is.null(w)) rep(1, n) else as.numeric(w)
  ea <- NULL
  if (ea_mode) {
    s2 <- smp_data$.megb_ea_s2
    if (is.null(s2) || length(s2) != n) {
      if (is.null(ea_var)) stop("boot_truth = \"ea\" needs ea_noise_var or ea_var.")
      s2 <- rep(0, n)
    }
    es <- .megb_ea_setup(0, n_pop = nrow(pop_data), pop_ea_id = pop_data$.megb_ea_id,
                         smp_ea_id = smp_data$.megb_ea_id, pool_sd = 1, corrected_bt = NULL,
                         pop_ea_m = pop_data$.megb_ea_m)
    ea <- list(s2 = as.numeric(s2), pop_ea = es$pop_ea, n_ea = es$n_ea, smp_match = es$smp_match,
               n_matched = es$n_matched, pseudo = es$pseudo, unit_m = es$unit_m, unit_n = es$unit_n,
               fixed = if (is.null(ea_var)) NULL else as.numeric(ea_var))
  }
  list(X_smp = X_smp, X_pop = X_pop, bst = bst, nr = nr,
       L_full = if (inherits(bst, "megb_forest")) fastmegb::megb_leaf_index(bst, X_smp) else NULL,
       LA = if (need_full) .megb_leaf_aggregator(bst, X_pop, pop_dom_idx, D, pw = pw_pop) else NULL,
       CFB = CFB, cfp = cfp, cfu = cfu, need_full = need_full, target = target, Y = Y, w = w, wl = wl,
       d_smp = d_smp, dom_i = match(d_smp, domains), rows_by_dom = unname(split(seq_len(n), factor(d_smp, levels = unique(d_smp)))), psu_f = psu_f, psu_by_dom = psu_by_dom,
       domains = domains, pop_dom_idx = pop_dom_idx, pw_pop = pw_pop, ea = ea)
}

# ML fit of r = mu + u_d + e_j, Var(u_d) = sigma_u^2, Var(e_j) = sigma_a^2 + s2_j, with sigma_a^2 fixed.
.megb_sim_su2 <- function(r, dom, s2, sigma_a2) {
  f <- factor(dom); w <- rep(1, length(r)); vr <- stats::var(r)
  if (!is.finite(vr) || vr <= 0) return(list(sigma_u2 = 0, mu = mean(r)))
  v_floor <- max(sigma_a2, 1e-8 * vr)
  nll <- function(su) -.megb_ea_loglik(su, v_floor, r, s2, w, f)$ll
  su <- stats::optimize(nll, c(0, 10 * vr))$minimum
  list(sigma_u2 = su, mu = .megb_ea_loglik(su, v_floor, r, s2, w, f)$mu)
}

# One replication (draws from the RNG stream the caller set). Returns the area means (in `domains` order) and the
# drawn variance components.
.megb_sim_rep <- function(S) {
  n <- length(S$Y); D <- length(S$domains)
  # 1. PSU resample within areas, and the leaf refresh on it
  cnt_psu <- tabulate(unlist(lapply(S$psu_by_dom, function(p) p[sample.int(length(p), length(p), replace = TRUE)]),
                             use.names = FALSE), nbins = max(S$psu_f))
  cnt <- cnt_psu[S$psu_f]
  w_r <- (if (is.null(S$w)) 1 else S$w) * cnt
  cfr <- .megb_fold_boot_step(S$CFB, S$X_smp, S$X_pop, S$target, w_r, refresh = TRUE, use_leaf = TRUE,
                              predict = S$cfp, predict_unsampled = S$cfu)
  F <- rep(NA_real_, D)
  if (S$need_full) {
    gbf <- .megb_refresh(S$bst, S$X_smp, S$target, w_r, S$nr, S$L_full)
    F <- .megb_leaf_domain_means(S$LA, gbf)$weighted
  }
  if (S$cfp) F[S$CFB$pos_all] <- cfr$weighted
  if (S$cfu && length(S$CFB$posU)) F[S$CFB$posU] <- cfr$u_weighted
  # 2. variance components on a resample of whole sampled areas (all their rows, residuals from this draw's fixed
  # part). A drawn area counts once per draw, as a new area. Resampling PSUs within areas here would make copies of
  # a PSU look like neighbours in one area and bias sigma_u^2 up.
  res <- S$Y - cfr$oof
  ad <- S$rows_by_dom[sample.int(length(S$rows_by_dom), length(S$rows_by_dom), replace = TRUE)]
  idx <- unlist(ad, use.names = FALSE)
  dlab <- rep.int(seq_along(ad), lengths(ad))
  if (!is.null(S$ea)) {
    s2 <- S$ea$s2
    if (is.null(S$ea$fixed)) {
      vf <- .megb_ea_sigma2(res[idx], dlab, s2[idx])
      sa2 <- vf$sigma_a2
    } else {
      sa2 <- S$ea$fixed
      vf <- .megb_sim_su2(res[idx], dlab, s2[idx], sa2)
    }
    su2 <- max(vf$sigma_u2, 0); sa2 <- max(sa2, 0); mu <- vf$mu   # the optimiser can return -1e-17 at the bound
    v_row <- pmax(sa2 + s2, 1e-12 * max(stats::var(res), 1e-12))
    se2 <- NA_real_
  } else {
    wi <- S$wl[idx]
    wi <- wi * ave(rep(1, length(idx)), dlab, FUN = length) / ave(wi, dlab, FUN = sum)
    ri <- .megb_ri(res[idx], dlab, wi, REML = FALSE)
    su2 <- ri$sigma_u^2; se2 <- ri$sigma^2; mu <- ri$intercept; sa2 <- 0
    v_row <- rep(max(se2, 1e-12), n)
  }
  # 3. area effects given the original sample
  p <- S$wl / v_row
  A <- .megb_dom_sum(S$dom_i, p, D)
  Bv <- .megb_dom_sum(S$dom_i, p * (res - mu), D)
  u_var <- su2 / (1 + su2 * A)
  u <- su2 * Bv / (1 + su2 * A) + sqrt(u_var) * stats::rnorm(D)
  theta <- F + u
  # 4. EA errors
  if (!is.null(S$ea) && sa2 > 0) {
    if (isTRUE(S$ea$pseudo)) {
      # pseudo-EAs (ea_size): each unit's error is the mean of its m_k EA errors, the linked sampled EAs among them
      z <- stats::rnorm(S$ea$n_ea)
      a_rows <- numeric(n)
      m <- if (is.null(S$ea$smp_match)) integer(0) else which(!is.na(S$ea$smp_match))
      if (length(m)) {
        lam <- sa2 / (sa2 + S$ea$s2[m])
        a_rows[m] <- lam * (res[m] - mu - u[S$dom_i[m]]) + sqrt(lam * S$ea$s2[m]) * stats::rnorm(length(m))
      }
      a <- .megb_ea_unit_errors(S$ea, sa2, z, a_rows)
    } else {
      a <- stats::rnorm(S$ea$n_ea, sd = sqrt(sa2))
      m <- if (is.null(S$ea$smp_match)) integer(0) else which(!is.na(S$ea$smp_match))
      if (length(m)) {
        lam <- sa2 / (sa2 + S$ea$s2[m])
        a[S$ea$smp_match[m]] <- lam * (res[m] - mu - u[S$dom_i[m]]) +
          sqrt(lam * S$ea$s2[m]) * stats::rnorm(length(m))
      }
    }
    theta <- theta + .megb_agg_dom(a[S$ea$pop_ea], S$pop_dom_idx, S$pw_pop)
  }
  list(theta = theta, sigma_u2 = su2, sigma_e2 = se2, sigma_a2 = sa2)
}

# All replications, sequentially or on `cores` PSOCK workers (same draws either way: one seed per replication).
.megb_sim_draws <- function(S, R, seed, cores = 0) {
  seeds <- .megb_replicate_seeds(seed, R)
  run <- function(i) tryCatch(.megb_with_seed(seeds[i], .megb_sim_rep(S)),
                              error = function(e) list(theta = NULL, fail = conditionMessage(e)))
  if (!is.null(cores) && cores > 1) {
    cl <- .megb_make_cluster(cores)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterCall(cl, .megb_par_init, serialize(S, NULL), .megb_pkg_id())
    message("simulation uncertainty: ", R, " replications on ", cores, " workers")
    out <- parallel::parLapplyLB(cl, seq_len(R), .megb_sim_par_run, seeds = seeds, chunk.size = 2L)
  } else {
    out <- vector("list", R)
    for (i in seq_len(R)) {
      if (i %% max(1L, R %/% 10L) == 0L) message("simulation uncertainty: replication ", i, " of ", R)
      out[[i]] <- run(i)
    }
  }
  ok <- !vapply(out, function(o) is.null(o$theta), NA)
  if (!any(ok)) stop("uncertainty = \"simulation\": every replication failed (", out[[1]]$fail, ").")
  if (!all(ok))
    warning("uncertainty = \"simulation\": ", sum(!ok), " of ", R, " replications failed and are dropped (",
            paste(utils::head(unique(vapply(out[!ok], `[[`, "", "fail")), 3L), collapse = " | "), ").", call. = FALSE)
  out <- out[ok]
  list(theta = do.call(cbind, lapply(out, `[[`, "theta")),
       sigma_u2 = vapply(out, `[[`, 0, "sigma_u2"), sigma_e2 = vapply(out, `[[`, 0, "sigma_e2"),
       sigma_a2 = vapply(out, `[[`, 0, "sigma_a2"), n_failed = sum(!ok))
}
.megb_sim_par_run <- function(i, seeds) {
  S <- get("S", envir = .megb_par_env)
  tryCatch(.megb_with_seed(seeds[i], .megb_sim_rep(S)),
           error = function(e) list(theta = NULL, fail = conditionMessage(e)))
}
