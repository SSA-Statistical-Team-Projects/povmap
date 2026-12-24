# Internal: simulation-based uncertainty for xgb() (bootstrap_method = "simulation", opt-in, 17 Dec 2026).
#
# The xgb() analogue of megb(uncertainty = "simulation") (R/megb_sim.R). The residual bootstrap draws residuals
# into the census predictions. The simulation instead draws the area means themselves, given the sample, with the
# model and the variance components drawn too. Each replication r
#
#  1. draws the fixed part. The sample's PSUs (rows without psu) are resampled with replacement within each area,
#     and the leaf values of every booster are refreshed on the resample with xgboost's "refresh" updater (the
#     trees keep their shapes). A sampled area's fixed part comes from the fold booster that held its area out,
#     so that it carries none of the area's own effect. An unsampled area's comes from the point fit's boosters
#     (the first booster only when n_bag > 1, since 1.0.8.9031: bagging applies to the point estimate). Each draw is the point prediction plus (refresh on the resample minus refresh on the
#     original sample), so a refresh that merely recomputes the leaves on all rows adds no shift.
#  2. draws the variance components on a resample of whole sampled areas, by maximum likelihood, from the
#     out-of-fold residuals under the drawn fixed part. With ea_noise_var the model is that of the J3 bootstrap,
#     Var(e_j) = sigma_a^2 + s_j^2 (R/megb_ea_term.R). Without it, Var(e_j) = sigma_e^2 / w_j and there is no EA
#     term.
#  3. draws the area effects. A sampled area's u_d is drawn given its out-of-fold residuals. An unsampled area's
#     is drawn from N(0, sigma_u^2).
#  4. draws the EA errors (with ea_noise_var only). Every census cell gets a_j ~ N(0, sigma_a^2). A sampled cell is
#     drawn given its own residual, a_j | u_d ~ N(lambda_j (r_j - mu - u_d), lambda_j s_j^2), lambda_j =
#     sigma_a^2 / (sigma_a^2 + s_j^2).
#
# Steps 1, 3 and 4 above describe the conditional draws (sim_condition = TRUE). The default since 1.0.8.9029 is
# unconditional (sim_condition = FALSE). Every domain is then drawn like an unsampled one. Its fixed part comes from
# the point fit's boosters, and u_d and a_j are drawn from N(0, sigma_u^2) and N(0, sigma_a^2) without using the
# domain's residuals. The fold boosters still give the out-of-fold residuals for step 2. Unsampled domains get the
# same draws under both settings, because the random numbers are taken in the same order.
#
# The area mean is the population-weighted mean over its cells of the fixed part + u_d + a_j, back-transformed
# cell by cell for "arcsin". The point estimate is xgb()'s. The reported variance is the mean squared deviation of
# the draws from it, and the interval is the draws' percentile interval.

.xgb_check_sim <- function(bootstrap_type, benchmark, configs, transformation, interval_scale, boot_estimates,
                           area_pool, sub_pool, area_deflate, sub_deflate, pool_tune, explicit_pools, gb) {
  bad <- function(...) stop("bootstrap_method = \"simulation\" ", ..., call. = FALSE)
  if (bootstrap_type != "residual") bad("replaces the residual bootstrap: leave bootstrap_type = \"residual\".")
  if (!is.null(benchmark)) bad("has no benchmarking yet. Leave benchmark NULL.")
  if (!is.null(configs)) bad("fits a single configuration. Leave configs NULL.")
  if (!transformation %in% c("no", "arcsin")) bad("is implemented for transformation \"no\" and \"arcsin\".")
  if (interval_scale != "natural") bad("forms its own interval. Leave interval_scale at \"natural\".")
  if (isTRUE(boot_estimates)) bad("keeps xgb()'s point estimate. Leave boot_estimates FALSE.")
  if ((explicit_pools[["area_pool"]] && area_pool != "in_sample") || (explicit_pools[["sub_pool"]] && sub_pool != "in_sample") ||
      isTRUE(area_deflate) || isTRUE(sub_deflate) || !is.null(pool_tune))
    bad("uses no residual pools. Leave area_pool, sub_pool, area_deflate, sub_deflate and pool_tune unset.")
  if (gb$engine != "xgboost" || !is.null(gb$early_stopping_rounds))
    bad("refreshes xgboost leaves with a fixed number of rounds: use gbm_engine = \"xgboost\" and early_stopping_rounds = NULL.")
  invisible(TRUE)
}

# Leaf refresh of one xgboost booster on rows `rows` with weights w (zero weights allowed). Returns the booster.
.xgb_refresh <- function(bst, X, y, w, params, nrounds) {
  p <- params
  p$subsample <- NULL; p$colsample_bytree <- NULL; p$colsample_bylevel <- NULL; p$colsample_bynode <- NULL
  p$tree_method <- NULL
  p <- utils::modifyList(p, list(process_type = "update", updater = "refresh", refresh_leaf = TRUE,
                                 verbosity = 0, nthread = 1))
  xgboost::xgb.train(params = p, data = xgboost::xgb.DMatrix(X, label = y, weight = w, nthread = 1), nrounds = nrounds,
                     xgb_model = bst, verbose = 0)
}

# Setup, once per fit. boosters: a list of the point fit's xgboost boosters (xgb() passes the first one only). X_smp, y_t, w_train:
# the training rows, transformed outcome and training weights of the point fit. dom_smp, cell_smp: each row's
# domain and census cell. X_pop, dom_pop, cell_pop, pw_pop: the census cells. hat_pop: the point fit's
# (bagged) cell predictions on the model scale. s2: per-row EA noise variance or NULL. psu: per-row PSU id or NULL.
# condition: TRUE draws sampled domains given their residuals, FALSE (the default of xgb()) draws them like unsampled
# domains.
.xgb_sim_setup <- function(boosters, params, nrounds, X_smp, y_t, w_train, w_dom, dom_smp, cell_smp,
                           X_pop, dom_pop, cell_pop, pw_pop, hat_pop, transformation, folds, s2, psu, domains_out,
                           condition = FALSE) {
  condition <- isTRUE(condition)
  X_smp <- as.matrix(X_smp); storage.mode(X_smp) <- "double"
  X_pop <- as.matrix(X_pop); storage.mode(X_pop) <- "double"
  n <- nrow(X_smp)
  dom_smp <- as.character(dom_smp); dom_pop <- as.character(dom_pop)
  sampled <- unique(dom_smp)
  ## fold boosters: domain folds, one booster per fold on the other folds' rows
  K <- as.integer(folds)
  ug <- sampled
  if (length(ug) < 2L) stop("bootstrap_method = \"simulation\" needs at least 2 sampled domains.", call. = FALSE)
  K <- min(K, length(ug))
  fd <- sample(rep_len(seq_len(K), length(ug)))
  fold_of_dom <- stats::setNames(fd, ug)
  fold_row <- as.integer(fold_of_dom[dom_smp])
  pop_samp <- dom_pop %in% sampled
  fold_pop <- ifelse(pop_samp, as.integer(fold_of_dom[dom_pop]), NA_integer_)
  p1 <- params; p1$nthread <- 1
  fold_bst <- lapply(seq_len(K), function(k) {
    tr <- fold_row != k
    xgboost::xgb.train(params = p1, data = xgboost::xgb.DMatrix(X_smp[tr, , drop = FALSE], label = y_t[tr], weight = w_train[tr]),
                       nrounds = nrounds, verbose = 0)
  })
  ## point predictions of the fold boosters (held-out rows and held-out cells) and their refresh on all rows
  oof0 <- numeric(n); popf0 <- rep(NA_real_, nrow(X_pop))
  ref_oof <- numeric(n); ref_pop <- rep(NA_real_, nrow(X_pop))
  for (k in seq_len(K)) {
    tr <- fold_row != k; ho <- which(fold_row == k); hp <- which(fold_pop == k)
    oof0[ho] <- stats::predict(fold_bst[[k]], X_smp[ho, , drop = FALSE])
    popf0[hp] <- stats::predict(fold_bst[[k]], X_pop[hp, , drop = FALSE])
    rb <- .xgb_refresh(fold_bst[[k]], X_smp[tr, , drop = FALSE], y_t[tr], w_train[tr], params, nrounds)
    ref_oof[ho] <- stats::predict(rb, X_smp[ho, , drop = FALSE])
    ref_pop[hp] <- stats::predict(rb, X_pop[hp, , drop = FALSE])
  }
  ## cells drawn from the point fit's boosters and their refresh on all rows: the unsampled cells, or all cells
  ## when the draws are unconditional
  up <- if (condition) which(!pop_samp) else seq_len(nrow(X_pop))
  ref_full <- if (length(up)) Reduce(`+`, lapply(boosters, function(b)
    stats::predict(.xgb_refresh(b, X_smp, y_t, w_train, params, nrounds), X_pop[up, , drop = FALSE]))) / length(boosters) else numeric(0)
  ## PSUs within domains
  psu_key <- if (is.null(psu)) seq_len(n) else paste(dom_smp, as.character(psu), sep = "\r")
  if (anyNA(psu_key)) stop("psu: the sample has missing PSU ids.", call. = FALSE)
  psu_f <- match(psu_key, unique(psu_key))
  psu_dom <- dom_smp[match(seq_len(max(psu_f)), psu_f)]
  psu_by_dom <- unname(split(seq_len(max(psu_f)), factor(psu_dom, levels = unique(psu_dom))))
  ## EA term: one sample row per census cell
  ea <- NULL
  if (!is.null(s2)) {
    m <- match(as.character(cell_smp), as.character(cell_pop))
    if (anyDuplicated(m[!is.na(m)]))
      stop("ea_noise_var: the EA term needs one sample row per census cell (sub_domains must be EAs).", call. = FALSE)
    ea <- list(s2 = as.numeric(s2), smp_cell = m)
  }
  doms <- unique(c(sampled, unique(dom_pop)))
  ## base of the draws on the model scale: the fold booster for sampled domains' cells when conditioning, else the point fit
  base_pop <- as.numeric(hat_pop); if (condition) base_pop[pop_samp] <- popf0[pop_samp]
  list(condition = condition, cell_pop = as.character(cell_pop), cell_smp = as.character(cell_smp), s2_raw = s2,
       base_pop = base_pop, boosters = boosters, fold_bst = fold_bst, K = K, fold_row = fold_row, fold_pop = fold_pop,
       params = params, nrounds = nrounds, X_smp = X_smp, X_pop = X_pop, y_t = y_t, w_train = w_train,
       w_dom = as.numeric(w_dom), dom_smp = dom_smp, up = up, hat_pop = as.numeric(hat_pop), popf0 = popf0,
       oof0 = oof0, ref_oof = ref_oof, ref_pop = ref_pop, ref_full = ref_full,
       psu_f = psu_f, psu_by_dom = psu_by_dom, rows_by_dom = unname(split(seq_len(n), factor(dom_smp, levels = unique(dom_smp)))),
       dom_pop = dom_pop, pw_pop = as.numeric(pw_pop), transformation = transformation, ea = ea,
       domains_out = as.character(domains_out))
}

# One replication (draws from the current RNG stream). Returns the area means in domains_out order and the
# drawn variance components.
.xgb_sim_rep <- function(S) {
  n <- length(S$y_t)
  ## 1. fixed part
  cnt_psu <- tabulate(unlist(lapply(S$psu_by_dom, function(p) p[sample.int(length(p), length(p), replace = TRUE)]),
                             use.names = FALSE), nbins = max(S$psu_f))
  w_r <- S$w_train * cnt_psu[S$psu_f]
  oof <- S$oof0; Fc <- S$hat_pop
  for (k in seq_len(S$K)) {
    tr <- S$fold_row != k; ho <- which(S$fold_row == k); hp <- which(S$fold_pop == k)
    rb <- .xgb_refresh(S$fold_bst[[k]], S$X_smp[tr, , drop = FALSE], S$y_t[tr], w_r[tr], S$params, S$nrounds)
    oof[ho] <- S$oof0[ho] + stats::predict(rb, S$X_smp[ho, , drop = FALSE]) - S$ref_oof[ho]
    if (S$condition) Fc[hp] <- S$popf0[hp] + stats::predict(rb, S$X_pop[hp, , drop = FALSE]) - S$ref_pop[hp]
  }
  if (length(S$up)) {
    rf <- Reduce(`+`, lapply(S$boosters, function(b)
      stats::predict(.xgb_refresh(b, S$X_smp, S$y_t, w_r, S$params, S$nrounds), S$X_pop[S$up, , drop = FALSE]))) / length(S$boosters)
    Fc[S$up] <- S$hat_pop[S$up] + rf - S$ref_full
  }
  ## 2. variance components on a resample of whole sampled areas
  res <- S$y_t - oof
  ad <- S$rows_by_dom[sample.int(length(S$rows_by_dom), length(S$rows_by_dom), replace = TRUE)]
  idx <- unlist(ad, use.names = FALSE)
  dlab <- rep.int(seq_along(ad), lengths(ad))
  if (!is.null(S$ea)) {
    vf <- .megb_ea_sigma2(res[idx], dlab, S$ea$s2[idx])
    sa2 <- max(vf$sigma_a2, 0); se2 <- NA_real_
    v_row <- pmax(sa2 + S$ea$s2, 1e-12 * max(stats::var(res), 1e-12))
    wl <- rep(1, n)
  } else {
    vf <- .megb_ea_sigma2(res[idx], dlab, 0, S$w_dom[idx])
    se2 <- max(vf$sigma_a2, 1e-12); sa2 <- 0
    v_row <- rep(se2, n); wl <- S$w_dom
  }
  su2 <- max(vf$sigma_u2, 0); mu <- vf$mu
  ## 3. area effects (sampled given the out-of-fold residuals when conditioning, the rest from N(0, sigma_u^2))
  doms <- S$domains_out
  di <- match(S$dom_smp, doms)
  p <- wl / v_row
  ok <- !is.na(di) & S$condition
  A <- .megb_dom_sum(di[ok], p[ok], length(doms))
  Bv <- .megb_dom_sum(di[ok], (p * (res - mu))[ok], length(doms))
  u <- su2 * Bv / (1 + su2 * A) + sqrt(su2 / (1 + su2 * A)) * stats::rnorm(length(doms))
  z <- Fc + u[match(S$dom_pop, doms)]
  ## 4. EA errors
  if (!is.null(S$ea) && sa2 > 0) {
    a <- stats::rnorm(length(z), sd = sqrt(sa2))
    m <- if (S$condition) which(!is.na(S$ea$smp_cell)) else integer(0)
    if (length(m)) {
      lam <- sa2 / (sa2 + S$ea$s2[m])
      a[S$ea$smp_cell[m]] <- lam * (res[m] - mu - u[di[m]]) + sqrt(lam * S$ea$s2[m]) * stats::rnorm(length(m))
    }
    z <- z + a
  }
  if (S$transformation == "arcsin") z <- sin(pmin(pmax(z, 0), asin(1)))^2
  s <- rowsum(z * S$pw_pop, S$dom_pop, reorder = FALSE); wsum <- rowsum(S$pw_pop, S$dom_pop, reorder = FALSE)
  theta <- as.numeric((s / wsum)[doms, 1])
  list(theta = theta, sigma_u2 = su2, sigma_e2 = se2, sigma_a2 = sa2, mu = mu)
}

# All replications, one seed each, sequentially or on `cores` PSOCK workers. Each replication sets its own
# seed and the refreshes draw no random numbers, so the draws are the same either way, for any number of workers.
.xgb_sim_draws <- function(S, R, seed, cores = 1) {
  seeds <- .megb_replicate_seeds(seed, R)
  cores <- if (is.null(cores) || !is.numeric(cores) || is.na(cores[1])) 1L else min(as.integer(cores[1]), R)
  if (cores > 1L) {
    ## the workers start with one OpenMP thread each (see the serial branch)
    old_omp <- Sys.getenv("OMP_NUM_THREADS", NA)
    Sys.setenv(OMP_NUM_THREADS = "1")
    cl <- tryCatch(.megb_make_cluster(cores), finally = if (is.na(old_omp)) Sys.unsetenv("OMP_NUM_THREADS") else
      Sys.setenv(OMP_NUM_THREADS = old_omp))
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterCall(cl, .megb_par_init, serialize(S, NULL), .megb_pkg_id())
    message("xgb() simulation intervals: ", R, " replications on ", cores, " workers")
    out <- parallel::parLapplyLB(cl, seq_len(R), .xgb_sim_par_run, seeds = seeds, chunk.size = 2L)
  } else {
    ## xgboost copies each booster before its refresh with the process's default OpenMP thread count, all cores,
    ## although the refresh itself runs on one thread, and the waiting threads keep spinning. One thread for the
    ## replications made them about 1.4 times faster on 4 cores. Results do not depend on it.
    old_omp <- omp_default_threads_cpp(1L)
    on.exit(omp_default_threads_cpp(old_omp), add = TRUE)
    out <- vector("list", R)
    for (i in seq_len(R)) out[[i]] <- .megb_with_seed(seeds[i], .xgb_sim_rep(S))
  }
  list(theta = do.call(cbind, lapply(out, `[[`, "theta")),
       sigma_u2 = vapply(out, `[[`, 0, "sigma_u2"), sigma_e2 = vapply(out, `[[`, 0, "sigma_e2"),
       sigma_a2 = vapply(out, `[[`, 0, "sigma_a2"), mu = vapply(out, `[[`, 0, "mu"))
}
.xgb_sim_par_run <- function(i, seeds) .megb_with_seed(seeds[i], .xgb_sim_rep(get("S", envir = .megb_par_env)))

# Diagnostic detail, returned in sim_diag$detail with sim_detail = TRUE. On the model scale. cells holds each census
# cell's domain, id, population weight and the base of the draws (the out-of-domain fold booster for sampled domains
# when conditioning, the point fit otherwise). rows holds each sample row's domain, cell id, transformed outcome,
# out-of-fold prediction and noise variance (NA without ea_noise_var).
.xgb_sim_detail <- function(S) {
  list(cells = data.frame(domain = S$dom_pop, cell = S$cell_pop, pop_weight = S$pw_pop, base = S$base_pop,
                          stringsAsFactors = FALSE),
       rows = data.frame(domain = S$dom_smp, cell = S$cell_smp, y_t = S$y_t, oof = S$oof0,
                         s2 = if (is.null(S$s2_raw)) NA_real_ else S$s2_raw, stringsAsFactors = FALSE))
}
