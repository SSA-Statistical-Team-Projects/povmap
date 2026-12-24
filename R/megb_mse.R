# Internal: parametric bootstrap MSE for megb_em
#' @importFrom purrr map
#' @importFrom furrr future_map furrr_options
#' @importFrom future plan multisession multicore sequential
#' @importFrom dplyr group_by summarise

.megb_dom_sum <- function(idx, v, n) { out <- numeric(n); r <- rowsum(v, idx); out[as.integer(rownames(r))] <- r[, 1]; out }

mse_megb <- function(Y, X, dom_name, smp_data, model, error_sd, pop_data,
                     B, initial_random_effects, ErrorTolerance, MaxIterations,
                     cov_names, gradient_params = list(), formula_random_effects,
                     bootstrap_cores, seed, gbm_engine,
                     unit_pred_smp, gb_smp = NULL, unit_preds,
                     bootstrap_refit = "leaves_only",
                     corrected_bt = NULL,
                     benchmark_fn = NULL,
                     smp_weights_col = NULL,
                     weightedBS = TRUE,
                     pop_weights_vec = NULL,
                     cv_folds        = getOption("megb.cv_folds", "domain"),
                     early_stopping  = getOption("megb.early_stopping", TRUE),
                     cv_nfold        = getOption("megb.cv_nfold", 10L),
                     fold_fit        = NULL,
                     predict_sampled = "full",
                     predict_unsampled = "full",
                     bench_star = NULL,
                     boot_area_var = "centred",
                     boot_truth = "area",
                     boot_var_model = "constant",
                     ea_var = NULL,
                     boot_synthetic = FALSE,
                     em_stop = "plateau",
                     em_combine = "average",
                     uncertainty = "bootstrap",
                     psu = NULL,
                     bag_bootstrap = "first",
                     refit_var = NULL,
                     ...) {
  # refit_var (boot_var_model = "predicted" with the leaves_only bootstrap): the variance across replicates of each area's
  #   refitted booster prediction, which .megb_refit_var() takes out of the drawn area effects. NULL: a first pass of the same
  #   bootstrap estimates it here, with nothing taken out. FALSE: this call is that first pass.
  if (is.null(refit_var) && identical(boot_var_model, "predicted") && identical(uncertainty, "bootstrap") &&
      identical(bootstrap_refit, "leaves_only") && .megb_fm_engine(gbm_engine)) {
    # Every argument as given, before anything below changes it. The random number state is restored, so both passes use the
    # same draws. The first pass needs no benchmark and no EA term. 50 replicates are enough: with 100, the MSE of an area moved
    # by 1% or less in most settings, against about 20% between two seeds.
    first <- c(mget(setdiff(names(formals()), "...")), list(...))
    first[c("benchmark_fn", "bench_star")] <- list(NULL)
    first$boot_truth <- "area"; first$boot_synthetic <- TRUE; first$refit_var <- FALSE
    first$B <- max(2L, min(B, as.integer(getOption("povmap.boot_refit_B", 50L))))
    message("First bootstrap pass, for the variance that refitting the booster adds to each area")
    first <- .megb_keep_rng(do.call(mse_megb, first))
    refit_var <- stats::setNames(apply(first$synth_boot_orig, 1, stats::var, na.rm = TRUE), first$domains)
    rm(first)
  }
  # boot_synthetic = TRUE (MEGB_BOOT_FIX_PREREG_v8_final.md, option A): also return, for every replicate, the cross-fitted SYNTHETIC area prediction on the
  # reporting scale (booster part only, no area effect, the back-transform of an unsampled area), so that the MSE of the synthetic prediction of the sampled
  # areas can be read from the same replicates. Nothing else changes (estimates, MSE and intervals are bit-identical to boot_synthetic = FALSE).
  if (isTRUE(boot_synthetic) && !identical(bootstrap_refit, "leaves_only"))
    stop("boot_synthetic = TRUE needs bootstrap_refit = \"leaves_only\".")
  # bench_star (bench_target = "truth"): list(dom_group, dom_w, draws, lo, hi), see .megb_target_star(). Each replicate is
  #   benchmarked to its own target, the simulated truth of the benchmark group plus the drawn target error. The target
  #   travels with the replicate's data as attribute "bm_target" and is read by benchmark_fn; NULL leaves every path as before.
  # fold_fit (leaves_only, xgboost; .megb_fold_fit()): the fold models of the
  #   final EM iteration, the sample rows each held out (in the fit's row order),
  #   their out-of-fold predictions and, with domain folds, their domains. In each
  #   replicate every fold model's leaves are refreshed on its own training rows,
  #   and the random effects are re-estimated by ML from those fold models'
  #   out-of-fold residuals, as the point estimate's are (em_gb_lmm). Until
  #   3 Oct 2026 they came from the refreshed full booster's in-sample residuals
  #   by REML, which a booster that has seen the replicate's own rows can absorb.
  # predict_sampled / predict_unsampled (megb()'s): with "crossfit", each sampled
  #   domain's replicate booster part comes from its refreshed fold model; with
  #   "foldmean", each unsampled domain's is the average of the refreshed fold
  #   models; as in the point estimate. The full-refit bootstrap
  #   (bootstrap_refit = "full") predicts each replicate the same way from that
  #   replicate's own fold models.
  # Every leaf refresh uses the rescaled survey weights the booster was trained
  # with (unweighted until 3 Oct 2026).
  # smp_weights_col: name of a column on smp_data containing observation
  #   weights. Pulling weights from a column (rather than passing a vector)
  #   guarantees row alignment under any sorting / subsetting smp_data
  #   undergoes within this function. When NULL (or the column doesn't exist),
  #   the bootstrap operates as if all observations are equally weighted.
  # weightedBS: when TRUE and smp_weights_col is supplied, residual sampling
  #   (both level-1 in block_sample and level-2 for u_d* draws) uses
  #   probabilities proportional to weights. Mirrors xgb's weightedBS arg.

  # smp_weights_vec is extracted from the column AFTER the domain sort below
  # to guarantee alignment with smp_data row order.

  # The bootstrap world is centred on the fit the point estimate predicts with
  # (5 Oct 2026). With predict_sampled = "crossfit" each sampled domain is
  # predicted by the fold model that held it out, and so is the bootstrap truth
  # tau* (unit_preds' gb_pop is the composed booster part). Until 5 Oct 2026 y*
  # was centred on the full booster's in-sample fit (gb_smp) and its residual
  # pool taken around that fit plus the random effect, while tau* and every
  # replicate's prediction were cross-fitted. Now y* is centred on the fold
  # models' out-of-fold predictions, and the residual pool is taken around them
  # plus the point fit's random effect (unchanged). All bootstrap_refit options
  # build their replicates from this world.
  if (identical(predict_sampled, "crossfit")) {
    oof <- model$oof_prediction
    if (is.null(gb_smp) || is.null(unit_pred_smp) || is.null(oof) ||
        length(oof) != length(gb_smp) || anyNA(oof))
      stop("predict_sampled = \"crossfit\": the bootstrap needs the fit's out-of-fold ",
           "predictions, one per sample row.")
    unit_pred_smp <- unit_pred_smp - gb_smp + oof   # out-of-fold fit + the random effect
    gb_smp        <- oof
  }
  # Held-out (cross-fitted) booster prediction for the area deviations d_i of
  # boot_area_var = "centred_mm" (MEGB_BOOT_FIX_PREREG_v4.md, section 10): the
  # fold model that held the area out, whatever predict_sampled is. NULL when
  # the fit kept no fold models; "centred_mm" then stops.
  gb_cf <- if (identical(predict_sampled, "crossfit")) gb_smp else model$oof_prediction
  if (!is.null(gb_cf) && (length(gb_cf) != length(Y) || anyNA(gb_cf))) gb_cf <- NULL

  # Function-scoped definition so any branch that references collect_diag has
  # it in scope; branches that don't use it just leave it FALSE.
  collect_diag <- !is.null(getOption("povmap.leaves_only.diag_env"))

  # The bootstrap is an EBLUP-style parametric residual bootstrap, refit on
  # the *original* smp_data (with bootstrapped y) — not on a pop_data subsample.
  # Refitting on a pop subsample (the previous behaviour) made each bootstrap
  # GB train on a different X distribution than the original GB and pushed
  # error_sd_boot far below the original error_sd, inflating prediction MSE.

  # Sort smp_data and pop_data by domain so the per-domain block samplers,
  # tapply aggregation, and sample_ui all operate on consistent orderings.
  # Byte order unless options(fastmegb.portable = FALSE), so the bootstrap rows
  # are in the same order on every computer.
  .ord <- function(x) if (isTRUE(getOption("fastmegb.portable", TRUE))) order(x, method = "radix") else order(x)
  sort_smp <- .ord(as.character(smp_data[[dom_name]]))
  smp_data <- smp_data[sort_smp, , drop = FALSE]
  Y        <- Y[sort_smp]
  if (!is.null(unit_pred_smp))   unit_pred_smp   <- unit_pred_smp[sort_smp]
  if (!is.null(gb_smp))          gb_smp          <- gb_smp[sort_smp]
  if (!is.null(gb_cf))           gb_cf           <- gb_cf[sort_smp]
  # povmap.boot_ea.hh_row (+ .hh_row_y): per-row household-noise variances in the input order of smp_data; checked against Y and sorted like the rows (opt-in, default off)
  options(povmap.boot_ea.hh_row_sorted = NULL); .hrp <- getOption("povmap.boot_ea.hh_row"); .hry <- getOption("povmap.boot_ea.hh_row_y")
  if (is.numeric(.hrp) && is.null(names(.hrp))) {
    if (length(.hrp) != length(sort_smp) || length(.hry) != length(sort_smp) || any(!is.finite(.hrp)) || max(abs(Y - .hry[sort_smp])) > 1e-8) stop("povmap.boot_ea.hh_row must have one finite value per sample row, with povmap.boot_ea.hh_row_y equal to the response in the same order")
    options(povmap.boot_ea.hh_row_sorted = .hrp[sort_smp])
  }
  # Re-extract weights from the (now-sorted) column to guarantee alignment.
  smp_weights_vec <- if (!is.null(smp_weights_col) &&
                         smp_weights_col %in% colnames(smp_data)) {
    as.numeric(smp_data[[smp_weights_col]])
  } else NULL

  # Defensive: if for any reason the extracted vector still doesn't match the
  # smp_data row count, disable weighting rather than crash.
  if (!is.null(smp_weights_vec) && length(smp_weights_vec) != nrow(smp_data)) {
    warning("smp_weights_col '", smp_weights_col, "' length (",
            length(smp_weights_vec), ") != nrow(smp_data) (",
            nrow(smp_data), "). Disabling weighted bootstrap.")
    smp_weights_vec <- NULL
  }

  # Rescale weights WITHIN each domain (Pfeffermann scaling), matching the
  # original fit in em_gb_lmm so the bootstrap LMM refits and weighted residual
  # sampling use the same weight treatment. Weights sum to the domain sample
  # size (average 1) within each domain. smp_data is already domain-sorted above.
  if (!is.null(smp_weights_vec)) {
    if (any(is.na(smp_weights_vec))) {
      warning("smp_weights had ", sum(is.na(smp_weights_vec)),
              " NA values; replacing with 0 before rescaling.")
      smp_weights_vec[is.na(smp_weights_vec)] <- 0
    }
    dom  <- as.character(smp_data[[dom_name]])
    dsum <- ave(smp_weights_vec, dom, FUN = function(z) sum(z, na.rm = TRUE))
    dn   <- ave(smp_weights_vec, dom, FUN = length)
    keep <- is.finite(dsum) & dsum > 0
    smp_weights_vec[keep]  <- smp_weights_vec[keep] * dn[keep] / dsum[keep]
    smp_weights_vec[!keep] <- 1
  }

  sort_pop   <- .ord(as.character(pop_data[[dom_name]]))
  pop_data   <- pop_data[sort_pop, , drop = FALSE]
  unit_preds <- unit_preds[sort_pop, , drop = FALSE]

  # Per-cell population weights aligned to the (now domain-sorted) pop rows, i.e.
  # to gb_pop_vec / pop_dom_idx below. Same vector the point estimate aggregates
  # with (megb.R:380). When absent or mis-sized, fall back to unweighted means so
  # behaviour is unchanged.
  pw_pop <- if (!is.null(pop_weights_vec) &&
                length(pop_weights_vec) == nrow(pop_data)) {
    as.numeric(pop_weights_vec)[sort_pop]
  } else {
    if (!is.null(pop_weights_vec))
      warning("pop_weights_vec length (", length(pop_weights_vec),
              ") != nrow(pop_data) (", nrow(pop_data),
              "); bootstrap domain aggregation falls back to unweighted.")
    NULL
  }
  # Population-weighted (or unweighted-fallback) domain mean of per-cell values,
  # matching megb.R:380's sum(v*pw)/sum(pw). Used at every per-cell aggregation
  # site so the bootstrap mirrors the point estimate's weighting as well as order.
  agg_dom <- function(v) {
    if (is.null(pw_pop)) as.numeric(tapply(v, pop_dom_idx, mean))
    else as.numeric(tapply(v * pw_pop, pop_dom_idx, sum) /
                    tapply(pw_pop,      pop_dom_idx, sum))
  }

  # Fixed-effect-only predictors (GB output, *not* GB + BLUP). Falling back to
  # the combined predictions would re-introduce the area-effect double counting
  # the comment chain in the prior version warned about.
  if (!is.null(unit_preds$gb_pop)) {
    gb_pop_vec <- unit_preds$gb_pop
  } else {
    warning("unit_preds lacks a 'gb_pop' column; falling back to combined ",
            "unit predictions. Bootstrap MSE will be inflated.")
    gb_pop_vec <- unit_preds$unit_preds
  }
  if (is.null(gb_smp)) {
    warning("gb_smp not supplied; falling back to combined unit_pred_smp. ",
            "Bootstrap will inject a doubled area effect into y_star_smp.")
    gb_smp <- unit_pred_smp
  }

  domains  <- as.character(unique(pop_data[[dom_name]]))     # alphabetical after sort
  in_samp  <- domains %in% as.character(unique(smp_data[[dom_name]]))
  n_d_pop  <- as.numeric(table(pop_data[[dom_name]]))        # row counts in domain order
  n_d_smp_tab <- table(smp_data[[dom_name]])
  # n_d_smp aligned to `domains`: zero for OOS domains
  n_d_smp <- as.numeric(n_d_smp_tab[match(domains, names(n_d_smp_tab))])
  n_d_smp[is.na(n_d_smp)] <- 0

  # uncertainty = "simulation" (R/megb_sim.R): draws of the area means given the sample, with parameter draws;
  # none of the bootstrap below runs.
  if (identical(uncertainty, "simulation")) {
    S <- .megb_sim_setup(Y, smp_data, pop_data, dom_name, domains,
                         pop_dom_idx = match(as.character(pop_data[[dom_name]]), domains), pw_pop = pw_pop,
                         w = smp_weights_vec, sort_smp = sort_smp, cov_names = cov_names, model = model,
                         fold_fit = fold_fit, unit_pred_smp = unit_pred_smp, gb_smp = gb_smp,
                         predict_sampled = predict_sampled, predict_unsampled = predict_unsampled,
                         ea_mode = identical(boot_truth, "ea"), ea_var = ea_var,
                         psu = if (is.null(psu)) NULL else smp_data[[psu]], gradient_params = gradient_params)
    sim <- .megb_sim_draws(S, B, seed, bootstrap_cores)
    sim$domains <- domains
    if (!is.null(benchmark_fn))
      sim$theta_bench <- apply(sim$theta, 2, function(th) as.numeric(benchmark_fn(th, smp_data, domains)))
    return(list(simulation = sim, domains = domains))
  }

  ran_obj  <- ran_comp(
    Y = Y, smp_data = smp_data, unit_pred_smp = unit_pred_smp,
    error_sd = error_sd, dom_name = dom_name,
    cov_names = cov_names, model = model,
    weights = smp_weights_vec,
    boot_area_var = boot_area_var, gb_smp = gb_cf, weightedBS = weightedBS
  )
  if (!is.null(.de <- getOption("povmap.boot_area_var.diag_env")) && is.environment(.de)) {   # test hook, no effect when unset
    .de$gb_cf <- gb_cf; .de$gb_smp <- gb_smp; .de$Y <- Y; .de$dom <- as.character(smp_data[[dom_name]])
  }
  .bam <- c(list(mode = boot_area_var, n_pool = length(ran_obj$pool_res)), ran_obj$area_mm)
  ran_effs <- ran_obj$ran_effs
  gb_res   <- ran_obj$gb_res
  smp_data <- ran_obj$smp_data
  area_w   <- ran_obj$area_w  # per-domain summed weights (or NULL)

  # ── y_star at SMP level: y_star_smp = gb_smp + u_d*[d, b] + e_ij*[i, b] ──
  # u_d* is sampled with replacement once per area per iteration, then
  # broadcast to each smp unit in that domain. e_ij* is block-sampled from
  # gb_res at smp size per domain.
  smp_pred_mat <- matrix(gb_smp, nrow = length(gb_smp), ncol = B)

  # Block sample residuals at SMP size: pass smp_data as the size reference
  # so block_sample yields sum(smp_data[d] == d) draws per in-sample domain.
  block_sample_e_smp <- function(x) {
    block_sample(domains = domains, in_samp = in_samp, smp_data = smp_data,
                 dom_name = dom_name, pop_data = smp_data, gb_res = gb_res,
                 weights = smp_weights_vec, weightedBS = weightedBS,
                 pool = ran_obj$pool_res, pool_w = ran_obj$pool_w)
  }

  # u_d* sampler: one fresh draw per domain per iteration, length D.
  # When weightedBS + smp_weights_vec are supplied, sample with probability
  # proportional to area-summed weights (matching xgb's pop_area_d treatment).
  ud_prob <- if (!is.null(area_w) && isTRUE(weightedBS)) area_w / sum(area_w) else NULL
  sample_ud <- function(x) sample(ran_effs, size = length(domains), replace = TRUE,
                                  prob = ud_prob)

  e_smp    <- apply(matrix(NA, nrow = length(gb_smp), ncol = B), 2, block_sample_e_smp)
  # nested-b consistency (opt-in, default off): e* drawn at the nested sampling-error variance of the area mean
  .es <- .megb_ea_e_scale(smp_data[[dom_name]], smp_weights_vec, ran_obj$area_mm$pool_sd)
  if (!is.null(.es)) e_smp <- e_smp * .es
  # EA effects drawn per sampled EA (opt-in, default off; options(povmap.boot_ea.eta_draw = TRUE), needs povmap.boot_ea.var, .hh, .n_pop): the sample row's error is
  # eta_j* + h_j*, eta_j* ~ N(0, ea_var) (own RNG stream, global stream restored) and h_j* the residual-pool draw rescaled to variance hh. The sampled EAs' eta enters the area
  # truth too (summed / N_d, added to u* below), so the world's direct estimate and truth share them and the truth averages over all N_d EAs.
  eta_smp <- NULL; eta_smp_dom <- NULL
  if (isTRUE(getOption("povmap.boot_ea.eta_draw", FALSE))) {
    .ev <- getOption("povmap.boot_ea.var"); .hv <- getOption("povmap.boot_ea.hh"); .ps <- ran_obj$area_mm$pool_sd
    .hr <- getOption("povmap.boot_ea.hh_row_sorted"); .hrow <- is.numeric(.hr) && length(.hr) == length(gb_smp)   # per-EA household-noise variances (see megb_mse_auxiliar.R); replaces the scalar hh
    if (.hrow) { .vr <- .hr; .hv <- 1 }
    if (!(is.numeric(.ev) && is.numeric(.hv) && is.finite(.ev) && is.finite(.hv) && is.finite(.ps) && .ps > 0)) stop("povmap.boot_ea.eta_draw needs povmap.boot_ea.var and .hh")
    .had2 <- exists(".Random.seed", envir = globalenv(), inherits = FALSE); if (.had2) .old_seed2 <- get(".Random.seed", envir = globalenv())
    set.seed(as.integer(getOption("povmap.boot_ea.seed", 1L)) + 1000003L)
    eta_smp <- matrix(stats::rnorm(length(gb_smp) * B, sd = sqrt(.ev)), nrow = length(gb_smp), ncol = B)
    if (.had2) assign(".Random.seed", .old_seed2, envir = globalenv()) else rm(".Random.seed", envir = globalenv())
    e_smp <- e_smp * (if (.hrow) sqrt(.vr) else sqrt(.hv)) / .ps + eta_smp
    eta_smp_dom <- match(as.character(smp_data[[dom_name]]), domains)
  }
  u_d_star <- apply(matrix(NA, nrow = length(domains), ncol = B), 2, sample_ud)
  # district effects in the world (opt-in, default off; options(povmap.boot_area_var.district = <tau^2>, povmap.boot_area_var.district_len = 3)): a_g* ~ N(0, tau^2) per district
  # (the first district_len characters of the area label), added to every area's u* (sample and truth). Own RNG stream, global stream restored.
  .tau2 <- getOption("povmap.boot_area_var.district")
  if (!is.null(getOption("povmap.boot_area_var.district_cap")) && !is.null(.bam$tau2_used)) .tau2 <- .bam$tau2_used
  if (is.numeric(.tau2) && length(.tau2) == 1L && is.finite(.tau2) && .tau2 > 0) {
    .gl <- substr(as.character(domains), 1L, as.integer(getOption("povmap.boot_area_var.district_len", 3L))); .gu <- unique(.gl)
    .had3 <- exists(".Random.seed", envir = globalenv(), inherits = FALSE); if (.had3) .old_seed3 <- get(".Random.seed", envir = globalenv())
    set.seed(as.integer(getOption("povmap.boot_ea.seed", 1L)) + 2000003L)
    .ag <- matrix(stats::rnorm(length(.gu) * B, sd = sqrt(.tau2)), nrow = length(.gu), ncol = B)
    if (.had3) assign(".Random.seed", .old_seed3, envir = globalenv()) else rm(".Random.seed", envir = globalenv())
    u_d_star <- u_d_star + .ag[match(.gl, .gu), , drop = FALSE]
  }
  # test/diagnostic hook: options(povmap.boot_area_var.diag_env = <environment>) receives the drawn u* (no effect when unset)
  .bav_env <- getOption("povmap.boot_area_var.diag_env")
  if (is.environment(.bav_env)) .bav_env$u_d_star <- u_d_star

  # boot_var_model = "predicted" (R/megb_var_model.R): the area effects, like the EA errors below, get a variance that
  # follows the predicted level. The draws above are multiplied by a factor per area, so no random number changes.
  vmod <- NULL
  if (identical(boot_var_model, "predicted")) {
    if (is.null(smp_data$.megb_ea_s2)) stop("boot_var_model = \"predicted\" needs ea_noise_var.")
    vmod <- .megb_var_model(Y = Y, f_smp = if (!is.null(gb_cf)) gb_cf else gb_smp, f_pop = gb_pop_vec,
                            s2 = smp_data$.megb_ea_s2, smp_dom = match(as.character(smp_data[[dom_name]]), domains),
                            pop_dom = match(as.character(pop_data[[dom_name]]), domains), pw = pw_pop,
                            area_w = if (isTRUE(weightedBS)) area_w else NULL)
    if (is.numeric(refit_var)) {
      rv <- .megb_refit_var(vmod$u_factor, mean(ran_effs^2), refit_var[domains])
      vmod$u_factor <- rv$u_factor
      .bam$refit_var <- rv[c("removed_share", "n_floor")]
    }
    u_d_star <- u_d_star * vmod$u_factor
  }

  # Map u_d* to smp-row level via domain index.
  smp_dom_idx <- match(as.character(smp_data[[dom_name]]), domains)
  u_smp       <- u_d_star[smp_dom_idx, , drop = FALSE]
  smp_data$gb_res <- NULL

  y_star_smp <- smp_pred_mat + u_smp + e_smp
  # test hook, no effect when unset: options(povmap.boot_synthetic.perturb = list(domain = <label>, delta = <number>)) adds delta to the replicate response of one
  # area (every replicate), to check that its cross-fitted synthetic prediction does not depend on its own replicate data
  .pt <- getOption("povmap.boot_synthetic.perturb")
  if (is.list(.pt) && !is.null(.pt$domain))
    y_star_smp[as.character(smp_data[[dom_name]]) == as.character(.pt$domain), ] <- y_star_smp[as.character(smp_data[[dom_name]]) == as.character(.pt$domain), ] + .pt$delta

  # ── tau_star at POP level (analytical) ──
  # tau_star_d[b] = mean over pop_d of (gb_pop + u_d*[d, b]) ≈ gb_pop_d_mean + u_d*[d, b]
  # The within-domain mean of e_ij* averages to ≈ 0 for typical pop sizes, so
  # we don't materialise pop-level e — saves memory and avoids extra noise.
  pop_dom_idx   <- match(as.character(pop_data[[dom_name]]), domains)
  gb_pop_d_mean <- as.numeric(tapply(gb_pop_vec, pop_dom_idx, mean))
  # EA-level effect of the unsampled EAs in the world truth (NOT upstream, opt-in, default off = unchanged): options(povmap.boot_ea.var, povmap.boot_ea.n_pop, povmap.boot_ea.seed).
  # eta_star[d, b] ~ N(0, sigma_eta^2 (N_d - n_d) / N_d^2), n_d = 0 for unsampled areas; drawn from its own RNG stream (the global stream is restored), so the other draws are unchanged.
  eta_star <- NULL; .ea_var <- getOption("povmap.boot_ea.var")
  if (is.numeric(.ea_var) && length(.ea_var) == 1L && is.finite(.ea_var) && .ea_var >= 0 && !identical(getOption("povmap.boot_ea.truth"), FALSE)) {   # povmap.boot_ea.truth = FALSE: b adjustment only (diagnostic)
    .npm <- getOption("povmap.boot_ea.n_pop"); N_d <- as.numeric(.npm[domains]); if (anyNA(N_d)) stop("povmap.boot_ea.n_pop misses some domains")
    sd_eta <- sqrt(.ea_var * pmax(N_d - n_d_smp, 0)) / N_d
    .had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE); if (.had) .old_seed <- get(".Random.seed", envir = globalenv())
    set.seed(as.integer(getOption("povmap.boot_ea.seed", 1L)))
    eta_star <- matrix(stats::rnorm(length(domains) * B), nrow = length(domains), ncol = B) * sd_eta
    if (.had) assign(".Random.seed", .old_seed, envir = globalenv()) else rm(".Random.seed", envir = globalenv())
    u_d_star <- u_d_star + eta_star
    if (!is.null(eta_smp)) {   # sampled EAs' eta: part of the truth too, summed over the area's sampled EAs / N_d
      .es_sum <- matrix(0, nrow = length(domains), ncol = B)
      for (b_ in seq_len(B)) .es_sum[, b_] <- .megb_dom_sum(eta_smp_dom, eta_smp[, b_], length(domains))
      u_d_star <- u_d_star + .es_sum / N_d
    }
  }
  tau_star      <- gb_pop_d_mean + u_d_star    # broadcasts: D × B (transformed scale)

  # ── EA term of the truth (boot_truth = "ea", see R/megb_ea_term.R) ──
  # Each replicate draws an error for every census EA and adds the population-weighted mean of the area's
  # EA errors to its truth. Sampled EAs (ea_id) share their error with the replicate's sample draw e*.
  # Own RNG stream (seed + 3000017), the global stream is restored, so every other draw is unchanged.
  ea_term <- NULL
  if (identical(boot_truth, "ea")) {
    if (!is.null(getOption("povmap.boot_ea.var")) || isTRUE(getOption("povmap.boot_ea.eta_draw", FALSE)))
      stop("boot_truth = \"ea\" adds the EA term itself. Set boot_truth = \"area\" to use the povmap.boot_ea.* options.")
    if (!is.null(vmod)) {
      ea_fit <- vmod; sigma_a2 <- vmod$sigma_a2
    } else if (is.null(ea_var)) {
      s2_row <- smp_data$.megb_ea_s2
      if (is.null(s2_row) || length(s2_row) != length(Y))
        stop("boot_truth = \"ea\" needs ea_noise_var or ea_var.")
      r_ea <- Y - (if (!is.null(gb_cf)) gb_cf else gb_smp)
      ea_fit <- .megb_ea_sigma2(r_ea, smp_data[[dom_name]], s2_row)   # unweighted, as the research fit (pooled I)
      sigma_a2 <- ea_fit$sigma_a2
    } else {
      ea_fit <- NULL; sigma_a2 <- as.numeric(ea_var)
    }
    ea_term <- .megb_ea_setup(sigma_a2, n_pop = nrow(pop_data), pop_ea_id = pop_data$.megb_ea_id, smp_ea_id = smp_data$.megb_ea_id,
                              pool_sd = ran_obj$area_mm$pool_sd, corrected_bt = corrected_bt, e_smp = e_smp,
                              pop_ea_m = pop_data$.megb_ea_m, scale_pop = vmod$scale_pop, scale_smp = vmod$scale_smp)
    .bam$ea_term <- list(sigma_a2 = sigma_a2, source = if (is.null(ea_fit)) "ea_var" else "estimated",
                         sigma_u2_ea_fit = if (is.null(ea_fit)) NA_real_ else ea_fit$sigma_u2,
                         n_ea_pop = if (ea_term$pseudo) sum(ea_term$unit_m) else ea_term$n_ea,
                         n_sampled_ea_matched = ea_term$n_matched,
                         n_sampled_ea_unlinked = length(Y) - ea_term$n_matched,
                         n_units_pop = if (ea_term$pseudo) ea_term$n_ea else NA_integer_,
                         ea_mode = if (ea_term$pseudo) "pseudo_ea" else "ea_id",
                         lambda_mean = ea_term$lambda)
    if (!is.null(vmod)) .bam$ea_term <- c(.bam$ea_term, list(var_exponent = vmod$b, var_basis = vmod$basis))
    if (!(sigma_a2 > 0)) ea_term <- NULL
  }

  # ── tau_star on the ORIGINAL scale: per-cell back-transform, then aggregate ──
  # Mirror the reported point estimate's order exactly (megb.R: corrected_bt is
  # applied to each population cell's transformed prediction, then the cells are
  # aggregated to the domain). Previously the original-scale truth was formed by
  # back-transforming the already-aggregated transformed mean (apply(tau_star, 2,
  # corrected_bt) in .mse_megb_collate), i.e. aggregate-then-back-transform, which
  # is Jensen-biased relative to the point estimate for internally heterogeneous
  # domains. Here ONLY the aggregation order changes: the same corrected_bt (with
  # the original fit's sigma^2_e), the same area-term draws u_d_star (drawn for
  # every domain, sampled or not: the truth carries an area effect everywhere), and
  # the point estimate's population-weighted domain aggregation (agg_dom) are used.
  # Column b pairs with replicate iteration b downstream (keep_orig indexing).
  # opt-in corrected back-transform (povmap.boot_ea.bt): u* and eta* are drawn, so the world truth averages only over the EA spread around eta*, variance ea_var (1 - 1/N_d):
  # re_truth = -ea_var / N_d shifts the bt's V = ea_var + re_var to that value. 0 (no effect) when the option is off or the bt is plain.
  re_truth <- 0
  if (isTRUE(getOption("povmap.boot_ea.bt", FALSE)) && is.numeric(.ea_var) && length(.ea_var) == 1L && is.finite(.ea_var) && .ea_var >= 0) {
    .npm_t <- getOption("povmap.boot_ea.n_pop"); N_t <- as.numeric(.npm_t[domains]); if (anyNA(N_t)) stop("povmap.boot_ea.n_pop misses some domains")
    re_truth <- -.ea_var / N_t[pop_dom_idx]
  }
  tau_star_orig_pc <- NULL
  if (!is.null(ea_term)) {
    # One replicate at a time, so no population-by-B matrix is kept: the EA errors of replicate b enter the
    # transformed-scale truth (weighted domain mean) and the original-scale truth (per cell, then aggregated).
    # The back-transformation's variance term drops sigma_a^2 (re_shift), since that part is now drawn.
    .had4 <- exists(".Random.seed", envir = globalenv(), inherits = FALSE); if (.had4) .old_seed4 <- get(".Random.seed", envir = globalenv())
    set.seed((if (is.null(seed)) 1L else as.integer(seed)) + 3000017L)
    ea_add <- matrix(0, nrow = length(domains), ncol = B)
    if (!is.null(corrected_bt)) tau_star_orig_pc <- matrix(NA_real_, nrow = length(domains), ncol = B)
    for (b in seq_len(B)) {
      a_b <- .megb_ea_draw(ea_term, e_smp[, b])
      ea_add[, b] <- agg_dom(a_b)
      if (!is.null(corrected_bt))
        tau_star_orig_pc[, b] <- agg_dom(corrected_bt(gb_pop_vec + u_d_star[pop_dom_idx, b] + a_b, re_truth + ea_term$re_shift))
    }
    if (.had4) assign(".Random.seed", .old_seed4, envir = globalenv()) else rm(".Random.seed", envir = globalenv())
    tau_star <- tau_star + ea_add
  } else if (!is.null(corrected_bt)) {
    tau_star_orig_pc <- vapply(seq_len(B), function(b) {
      cell_orig <- corrected_bt(gb_pop_vec + u_d_star[pop_dom_idx, b], re_truth)
      agg_dom(cell_orig)
    }, numeric(length(domains)))
  }

  # bench_target = "truth": the target of replicate b is the simulated provincial truth plus its drawn error
  bm_target <- NULL
  if (!is.null(bench_star)) {
    if (is.null(tau_star_orig_pc))
      stop("bench_target = \"truth\" needs the original-scale bootstrap truth, which needs a back-transformation function.")
    bm_target <- .megb_target_star(tau_star_orig_pc, domains, bench_star$dom_group, bench_star$dom_w,
                                   bench_star$draws, bench_star$lo, bench_star$hi,
                                   dist = if (is.null(bench_star$dist)) "normal" else bench_star$dist, se = bench_star$se)
    # diagnostic (no effect when unset): options(povmap.diag.range_file = <path>) appends the share of replicate targets / truths / domain truths outside [0,1] or at the logit-raking boundary
    if (!is.null(getOption("povmap.diag.range_file"))) {
      eps <- 1e-7; tp <- tau_star_orig_pc
      cat(sprintf("rep_targets,n=%d,le0=%.6f,le_eps=%.6f,ge1=%.6f,ge_1meps=%.6f,min=%.4f,max=%.4f\n", length(bm_target), mean(bm_target < 0), mean(bm_target <= eps), mean(bm_target > 1), mean(bm_target >= 1 - eps), min(bm_target), max(bm_target)),
          file = getOption("povmap.diag.range_file"), append = TRUE)
      cat(sprintf("rep_truth_ward,n=%d,lt0=%.6f,gt1=%.6f,min=%.4f,max=%.4f\n", length(tp), mean(tp < 0), mean(tp > 1), min(tp), max(tp)), file = getOption("povmap.diag.range_file"), append = TRUE)
    }
  }

  # ── Bootstrap "samples" are the original smp_data with y_star injected ──
  # No subsampling: each iter sees the same smp X distribution as the original
  # fit, which keeps gb_pop_boot ≈ gb_pop on average and (crucially) keeps
  # error_sd_boot in line with the original error_sd.
  boots_sample <- vector(mode = "list", length = B)
  for (i in seq_len(B)) {
    bs                <- smp_data
    bs$y_star         <- y_star_smp[, i]
    if (!is.null(bm_target)) attr(bs, "bm_target") <- bm_target[, i]
    boots_sample[[i]] <- bs
  }

  # ── Branch: lmm_only / leaves_only / full bootstrap refit ───────────────────
  # bootstrap_refit = "lmm_only": treat the gradient booster as fixed
  # across iterations and refit only the linear mixed model on bootstrap
  # residuals r = u_d* + e_smp* = y_star_smp - gb_smp. This is the standard
  # EBLUP parametric bootstrap (Prasad–Rao, Hall–Maiti, Pfeffermann–Tiller),
  # which yields the textbook leading-order MSE g_1 = γ_d σ_e² / n_d. It
  # isolates random-effect uncertainty, runs an order of magnitude faster than
  # refitting the booster each iteration, and avoids contaminating MSE with
  # GB-fit drift.
  if (bootstrap_refit == "lmm_only") {
    lmm_formula <- stats::as.formula(paste0("r ~ 1 + ", formula_random_effects))
    # newdata for predicting per-domain BLUPs (one row per domain, in `domains`
    # order). predict() with allow.new.levels=TRUE returns the fixed-effect
    # intercept for OOS levels, so re_per_d - fe = u_d_boot (zero for OOS).
    newdat_d <- stats::setNames(
      data.frame(domains, stringsAsFactors = FALSE), dom_name
    )
    if (is.factor(smp_data[[dom_name]])) {
      newdat_d[[dom_name]] <- factor(domains, levels = levels(smp_data[[dom_name]]))
    }
    boots_models <- vector("list", B)
    fit_data     <- smp_data       # we just append/overwrite the `r` column
    for (i in seq_len(B)) {
      if (i %% max(1L, B %/% 10L) == 0L)
        message("LMM-only bootstrap iteration ", i, " of ", B)

      # Residual = y_star_smp - gb_smp = u_smp[, i] + e_smp[, i] (saves an add).
      fit_data$r <- u_smp[, i] + e_smp[, i]
      if (!is.null(smp_weights_vec)) fit_data$.megb_w <- smp_weights_vec

      lmer_boot <- tryCatch(
        .megb_ri(fit_data$r, fit_data[[dom_name]], smp_weights_vec, REML = TRUE, dom_name = dom_name),
        error = function(e) NULL
      )
      if (is.null(lmer_boot)) {
        boots_models[[i]] <- list(
          Mean_boot = NULL, Mean_boot_orig = NULL, Mean_boot_bench = NULL,
          error_sd_boot = NA_real_, ran_eff_sd_boot = NA_real_
        )
        next
      }

      re_per_d <- stats::predict(lmer_boot, newdata = newdat_d,
                                 allow.new.levels = TRUE)
      fe_boot  <- as.numeric(lme4::fixef(lmer_boot))[1]   # intercept
      u_d_boot <- as.numeric(re_per_d) - fe_boot   # length D, 0 for OOS

      mean_boot_t    <- gb_pop_d_mean + u_d_boot   # transformed aggregate (mse path)
      # Original scale: per-cell back-transform then aggregate (mirror point
      # estimate). lmm_only holds the booster fixed, so the per-cell fixed part is
      # the original gb_pop_vec; only u_d_boot is re-estimated this iteration.
      mean_boot_orig <- if (!is.null(corrected_bt)) {
        # the replicate's own conditional random-effect variance, as the point estimate uses
        cell_orig_boot <- corrected_bt(gb_pop_vec + u_d_boot[pop_dom_idx],
                                       .megb_re_var(corrected_bt, lmer_boot, domains)[pop_dom_idx])
        agg_dom(cell_orig_boot)
      } else mean_boot_t

      mean_boot_bench <- if (!is.null(benchmark_fn)) {
        bs_for_bench <- smp_data
        bs_for_bench$y_star <- gb_smp + fit_data$r   # = y_star_smp[, i]
        if (!is.null(bm_target)) attr(bs_for_bench, "bm_target") <- bm_target[, i]
        benchmark_fn(mean_boot_orig, bs_for_bench, domains)
      } else NULL

      ran_sd <- as.data.frame(lme4::VarCorr(lmer_boot))$sdcor[1]
      err_sd <- stats::sigma(lmer_boot)

      boots_models[[i]] <- list(
        Mean_boot       = mean_boot_t,
        Mean_boot_orig  = mean_boot_orig,
        Mean_boot_bench = mean_boot_bench,
        error_sd_boot   = err_sd,
        ran_eff_sd_boot = ran_sd
      )
    }

    # Skip the full-refit machinery below.
    return(.mse_megb_collate(
      boots_models = boots_models, tau_star = tau_star, pop_data = pop_data,
      dom_name = dom_name, corrected_bt = corrected_bt,
      benchmark_fn = benchmark_fn, domains = domains, error_sd = error_sd,
      tau_star_orig_pc = tau_star_orig_pc, boot_area_mm = .bam
    ))
  }

  if (bootstrap_refit == "leaves_only") {
    if (!.megb_fm_engine(gbm_engine)) {
      warning("bootstrap_refit='leaves_only' currently supports lightgbm and xgboost only; ",
              "falling back to 'full' for gbm_engine='", gbm_engine, "'.")
      # Falls through to the legacy full-refit block below. We DO NOT call
      # the .mse_megb_collate here; control returns to the wider function flow.
    } else {

      # Original booster. With the lightgbm engine, its trees as a fastmegb megb_forest,
      # whose leaves fastmegb::megb_refresh() refits in tree order, as xgboost's refresh
      # updater does (.megb_refresh()).
      orig_booster <- .megb_boot_trees(model$boosting)

      # Refresh updater nrounds: default to the model's original training
      # nrounds (refresh each tree in the ensemble once, in sequence).
      #
      # NOTE: xgboost's refresh updater is cascading - each tree's leaf
      # refresh uses residuals from the previously-refreshed earlier trees,
      # so leaf perturbations compound multiplicatively across the ensemble.
      # A diagnostic sweep (see diagnose_refresh_nrounds_sweep.R) showed
      # that the resulting MSE varies non-monotonically with nrounds: small
      # values under-estimate by failing to capture GB-refit variance
      # (the GB barely moves, the LMM trivially recovers the known u_d*
      # perturbation it was just handed), while large values over-estimate
      # via cascade artifact. The model's original nrounds is the most
      # defensible structural default - it matches what a naive reader of
      # the published REBB procedure (Messer & Schmid 2026) would expect -
      # but the variance estimate it produces may be inflated. Users
      # investigating uncertainty for sparse outcomes should consider this
      # an open methodological question and may wish to override via
      #   options(povmap.leaves_only.refresh_nrounds = N).
      .refresh_n_override <- getOption("povmap.leaves_only.refresh_nrounds")
      if (inherits(orig_booster, "megb_forest") && !is.null(.refresh_n_override))
        warning("options(povmap.leaves_only.refresh_nrounds) applies to the xgboost engine only; ",
                "the lightgbm engine refits every tree.", call. = FALSE)
      orig_nrounds <- if (inherits(orig_booster, "megb_forest")) NA_integer_
      else if (!is.null(.refresh_n_override)) {
        as.integer(.refresh_n_override)
      } else {
        tryCatch(
          xgboost::xgb.get.num.boosted.rounds(orig_booster),
          error = function(e) {
            n <- gradient_params$nround
            if (is.null(n)) n <- gradient_params$nrounds
            if (is.null(n)) stop("Could not determine original nrounds for refresh.")
            n
          }
        )
      }

      # Feature matrices (numeric). cov_names was used by the original fit, so
      # column ordering will match.
      X_smp_mat <- as.matrix(smp_data[, cov_names, drop = FALSE])
      X_pop_mat <- as.matrix(pop_data[, cov_names, drop = FALSE])
      # lightgbm engine: the leaves of the sample rows in the full booster, which
      # every replicate refits.
      L_full <- if (inherits(orig_booster, "megb_forest")) fastmegb::megb_leaf_index(orig_booster, X_smp_mat) else NULL

      # LMM scaffolding (same as lmm_only branch).
      lmm_formula <- stats::as.formula(paste0("r ~ 1 + ", formula_random_effects))
      newdat_d    <- stats::setNames(
        data.frame(domains, stringsAsFactors = FALSE), dom_name
      )
      if (is.factor(smp_data[[dom_name]])) {
        newdat_d[[dom_name]] <- factor(domains, levels = levels(smp_data[[dom_name]]))
      }
      fit_data <- smp_data

      # collect_diag is defined at function scope at the top of mse_megb.
      if (collect_diag) {
        .D <- length(domains)
        gb_pop_d_mean_boot_mat <- matrix(NA_real_, nrow = .D, ncol = B)
        u_d_boot_mat           <- matrix(NA_real_, nrow = .D, ncol = B)
        gb_pop_cell_boot_list  <- vector("list", B)     # per-cell replicate booster predictions (per-cell path only)
        sb2_boot_vec           <- rep(NA_real_, B)      # the replicate's sigma_b*^2
      }
      if (isTRUE(boot_synthetic) && !isFALSE(refit_var) && isTRUE(getOption("povmap.leaves_only.em", FALSE)))
        warning("boot_synthetic = TRUE with options(povmap.leaves_only.em = TRUE): the replicate EM estimates the random effect from all areas, so a fold model's ",
                "training target depends weakly (through the variance components and the intercept) on the held-out area's replicate data; the default single pass is exactly held out.")

      boots_models <- vector("list", B)

      # Survey weights for the leaf refresh: the rescaled smp_weights_vec the
      # booster was trained with, aligned to the domain-sorted sample rows.
      w_ref <- smp_weights_vec

      # Leaf-level aggregation (options(povmap.leaves_only.leaf_aggregate); default
      # TRUE since 28 Sep 2026, FALSE restores per-row prediction). With the identity back-transform every domain mean the
      # replicate needs is linear in the refreshed leaf values, so it is computed
      # from them (.megb_leaf_domain_means) instead of predicting every population
      # row. The sample-row predictions the LMM refit needs are still predicted.
      .use_leaf <- !isFALSE(getOption("povmap.leaves_only.leaf_aggregate", TRUE)) &&
                   (is.null(corrected_bt) || isTRUE(attr(corrected_bt, "identity")))
      if (.use_leaf) {
        LA <- .megb_leaf_aggregator(orig_booster, X_pop_mat, pop_dom_idx,
                                    length(domains), pw = pw_pop)
      }
      if (is.null(fold_fit) || is.null(fold_fit$fold_models))
        stop("the leaves_only bootstrap needs the fit's fold models (megb keeps them when mse = TRUE).")
      .cfp <- identical(predict_sampled, "crossfit")
      .cfu <- identical(predict_unsampled, "foldmean")
      CFB <- .megb_fold_boot_setup(fold_fit, X_smp_mat, sort_smp,
                                   as.character(smp_data[[dom_name]]),
                                   X_pop_mat, pop_dom_idx, domains,
                                   pw_pop, .use_leaf, predict = .cfp,
                                   predict_unsampled = .cfu)

      # megb(tune_bags = "finalists") or bag_bootstrap "rotate"/"all": the replicates use the runs of the EM (each with its
      # own folds, and with "finalists" its own setting) as bag_bootstrap says (.megb_leaf_rep_bags(), megb_mse_parallel.R).
      # With "chosen" and bag_bootstrap = "first" (the default) nothing here changes.
      if (!is.null(model$megb_fit$bag_params) || !identical(bag_bootstrap, "first")) {
        if (collect_diag) warning("options(povmap.leaves_only.diag_env) is filled only with bag_bootstrap = \"first\" and tune_bags = \"chosen\".", call. = FALSE)
        lmm_formula_lean <- lmm_formula; environment(lmm_formula_lean) <- globalenv()
        S <- list(bags = .megb_bag_boot_setup(model$megb_fit, X_smp_mat, X_pop_mat, sort_smp,
                                              as.character(smp_data[[dom_name]]), pop_dom_idx, domains, pw_pop,
                                              .use_leaf, .cfp, .cfu, gradient_params),
                  lmm_w = .megb_ea_lmm_weights(smp_data[[dom_name]], smp_weights_vec),
                  X_smp_mat = X_smp_mat, X_pop_mat = X_pop_mat, y_star_smp = y_star_smp, w_ref = w_ref, fit_data = fit_data,
                  lmm_formula = lmm_formula_lean, use_leaf = .use_leaf, cfp = .cfp, cfu = .cfu, MaxIterations = MaxIterations,
                  ErrorTolerance = ErrorTolerance, unit_pred_smp = unit_pred_smp, gb_smp = gb_smp, newdat_d = newdat_d,
                  pop_dom_idx = pop_dom_idx, pw_pop = pw_pop, corrected_bt = corrected_bt, domains = domains,
                  boot_synthetic = boot_synthetic, benchmark_fn = benchmark_fn, bm_target = bm_target, smp_data = smp_data,
                  bag_mode = bag_bootstrap,
                  opt_em = getOption("povmap.leaves_only.em", FALSE), opt_em_start = getOption("povmap.leaves_only.em_start", "fit"))
        S$pop_batch <- .megb_pop_batch(S)   # decided here, so that the workers follow this session's option
        if (!is.null(bootstrap_cores) && bootstrap_cores > 1) {
          message("leaves_only bootstrap: ", B, " replicates over ", length(S$bags), " runs of the EM on ", bootstrap_cores, " workers")
          boots_models <- .megb_leaf_rep_parallel(B, S, bootstrap_cores)
        } else {
          # Replicates in batches of .megb_pop_batch(S) (1 when the population predictions are not batched); the
          # results do not depend on the batch size.
          nb <- max(1L, S$pop_batch)
          boots_models <- unlist(lapply(split(seq_len(B), ceiling(seq_len(B) / nb)), function(idx) {
            for (i in idx) if (i %% max(1L, B %/% 10L) == 0L) message("leaves_only bootstrap iteration ", i, " of ", B)
            lapply(.megb_leaf_rep_bags_batch(idx, S), function(r) { r$fail <- NULL; r })
          }), recursive = FALSE, use.names = FALSE)
        }
        return(.mse_megb_collate(
          boots_models = boots_models, tau_star = tau_star, pop_data = pop_data,
          dom_name = dom_name, corrected_bt = corrected_bt,
          benchmark_fn = benchmark_fn, domains = domains, error_sd = error_sd,
          tau_star_orig_pc = tau_star_orig_pc, boot_area_mm = .bam
        ))
      }

      # bootstrap_cores > 1: the replicates run on a PSOCK cluster (megb_mse_parallel.R); the replicate draws no random numbers, so the result is the same as the sequential loop below.
      if (!is.null(bootstrap_cores) && bootstrap_cores > 1 && !collect_diag) {
        # the formula's environment is this function's frame (several GB: the census, the replicate data); .megb_oof_re_fit() resets it before use, so send it without
        lmm_formula_lean <- lmm_formula; environment(lmm_formula_lean) <- globalenv()
        S <- list(CFB = CFB, X_smp_mat = X_smp_mat, X_pop_mat = X_pop_mat, y_star_smp = y_star_smp, w_ref = w_ref, fit_data = fit_data, lmm_formula = lmm_formula_lean,
                  smp_weights_vec = smp_weights_vec, use_leaf = .use_leaf, cfp = .cfp, cfu = .cfu, MaxIterations = MaxIterations, ErrorTolerance = ErrorTolerance,
                  unit_pred_smp = unit_pred_smp, gb_smp = gb_smp, orig_booster = orig_booster, orig_nrounds = orig_nrounds, L_full = L_full, LA = if (.use_leaf) LA else NULL,
                  newdat_d = newdat_d, pop_dom_idx = pop_dom_idx, pw_pop = pw_pop, corrected_bt = corrected_bt, domains = domains, boot_synthetic = boot_synthetic,
                  benchmark_fn = benchmark_fn, bm_target = bm_target, smp_data = smp_data,
                  opt_em = getOption("povmap.leaves_only.em", FALSE), opt_em_start = getOption("povmap.leaves_only.em_start", "fit"))
        if (!nzchar(Sys.getenv("OMP_NUM_THREADS")) && is.null(gradient_params$nthread))
          warning("leaves_only bootstrap on ", bootstrap_cores, " workers: OMP_NUM_THREADS is not set and gradient_params has no nthread, so each worker's xgboost may use every core "
                  , "(oversubscription, and multi-threaded sums can change the last digits). Set OMP_NUM_THREADS=1 before the call, or nthread = 1 in gradient_params.", call. = FALSE)
        message("leaves_only bootstrap: ", B, " replicates on ", bootstrap_cores, " workers")
        boots_models <- .megb_leaf_rep_parallel(B, S, bootstrap_cores)
      } else
      for (i in seq_len(B)) {
        if (i %% max(1L, B %/% 10L) == 0L)
          message("leaves_only bootstrap iteration ", i, " of ", B)

        # 1) The leaf refresh. Default: a single pass, a documented approximation
        # to the point fit's EM (5 Oct 2026): every fold model's leaves (on its
        # own training rows) are refreshed once on y* itself, random effect
        # included, and the random effect is fitted once by ML from those fold
        # models' out-of-fold residuals of y*. options(povmap.leaves_only.em =
        # TRUE) runs the point fit's EM with the trees fixed instead: as
        # em_gb_lmm does, start from a random-effect-only fit on y* (or, with
        # options(povmap.leaves_only.em_start = "point"), from the point fit's
        # random effect), then alternate the fold refresh on y* net of the
        # current random effect and the ML random-effect fit, until the
        # log-likelihood changes by less than ErrorTolerance (relative) or after
        # MaxIterations (.megb_em_max_iterations). On the Colombian M19 gate
        # (six outcomes, B = 100) the EM took a median 4 iterations, cost 3.3
        # times the single pass (2.8 with the warm start), and changed coverage
        # by under 0.4 points and mean width by under 0.8 percent, in and out of
        # sample; hence the single pass by default.
        y_i <- y_star_smp[, i]
        em  <- tryCatch(
          .megb_leaf_em(CFB, X_smp_mat, X_pop_mat, y_i, w_ref, fit_data, lmm_formula, .megb_ea_lmm_weights(smp_data[[dom_name]], smp_weights_vec),
                        use_leaf = .use_leaf, predict = .cfp, predict_unsampled = .cfu,
                        max_iterations = if (isFALSE(getOption("povmap.leaves_only.em", FALSE))) 0L else MaxIterations,
                        error_tolerance = ErrorTolerance,
                        start_re = if (identical(getOption("povmap.leaves_only.em_start", "fit"), "point"))
                          unit_pred_smp - gb_smp else NULL),
          error = function(e) { message("  leaf EM failed at iter ", i, ": ", conditionMessage(e)); NULL })
        if (is.null(em)) {
          boots_models[[i]] <- list(
            Mean_boot = NULL, Mean_boot_orig = NULL, Mean_boot_bench = NULL,
            error_sd_boot = NA_real_, ran_eff_sd_boot = NA_real_, em_iterations = NA_integer_
          )
          next
        }
        # the full booster, refreshed on the outcome its fold models saw last (the
        # point fit trains its full booster on the last EM iteration's target)
        gb_refreshed <- tryCatch(
          .megb_refresh(orig_booster, X_smp_mat, em$target, w_ref, orig_nrounds, L_full),
          error = function(e) {
            message("  refresh failed at iter ", i, ": ", conditionMessage(e))
            NULL
          }
        )
        if (is.null(gb_refreshed)) {
          boots_models[[i]] <- list(
            Mean_boot = NULL, Mean_boot_orig = NULL, Mean_boot_bench = NULL,
            error_sd_boot = NA_real_, ran_eff_sd_boot = NA_real_
          )
          next
        }

        # 2) Predict refreshed model on pop and smp.
        if (.use_leaf) {
          LM <- .megb_leaf_domain_means(LA, gb_refreshed)
          gb_pop_boot <- NULL
        } else {
          gb_pop_boot <- as.numeric(.megb_boot_predict(gb_refreshed, X_pop_mat))
        }
        # Out-of-fold random effects: refresh each fold model on its own training
        # rows; its held-out rows give the out-of-fold prediction and, with
        # predict_sampled = "crossfit", its domains' population means replace the
        # full booster's for those domains.
        {
          cfr <- em$cfr
          if (.cfp && .use_leaf) {
            LM$unweighted[CFB$pos_all] <- cfr$unweighted
            LM$weighted[CFB$pos_all]   <- cfr$weighted
          } else if (.cfp) {
            gb_pop_boot[CFB$ip_all] <- cfr$gb_pop
          }
          # predict_unsampled = "foldmean": unsampled domains' booster part is the
          # average of the refreshed fold models
          if (.cfu && length(CFB$posU) && .use_leaf) {
            LM$unweighted[CFB$posU] <- cfr$u_unweighted
            LM$weighted[CFB$posU]   <- cfr$u_weighted
          } else if (.cfu && length(CFB$posU)) {
            gb_pop_boot[CFB$ipU] <- cfr$u_gb_pop
          }
        }

        # 3) Re-estimate the random effects as the point estimate does: ML on the
        # refreshed fold models' out-of-fold residuals.
        lmer_boot <- em$lmer
        if (is.null(lmer_boot)) {
          boots_models[[i]] <- list(
            Mean_boot = NULL, Mean_boot_orig = NULL, Mean_boot_bench = NULL,
            error_sd_boot = NA_real_, ran_eff_sd_boot = NA_real_
          )
          next
        }

        re_per_d <- stats::predict(lmer_boot, newdata = newdat_d,
                                   allow.new.levels = TRUE)
        fe_boot  <- as.numeric(lme4::fixef(lmer_boot))[1]
        u_d_boot <- as.numeric(re_per_d) - fe_boot




        # 4) Per-domain mean from refreshed pop predictions + BLUP.
        gb_pop_d_mean_boot <- if (.use_leaf) LM$unweighted
                              else as.numeric(tapply(gb_pop_boot, pop_dom_idx, mean))
        if (collect_diag) {
          gb_pop_d_mean_boot_mat[, i] <- gb_pop_d_mean_boot
          u_d_boot_mat[, i]           <- u_d_boot
          if (!is.null(gb_pop_boot)) gb_pop_cell_boot_list[[i]] <- gb_pop_boot
          sb2_boot_vec[i] <- as.data.frame(lme4::VarCorr(lmer_boot))$vcov[1]
        }
        mean_boot_t        <- gb_pop_d_mean_boot + u_d_boot   # transformed aggregate (mse path)
        # synthetic area prediction of this replicate on the reporting scale: the booster part (cross-fitted for sampled areas, fold mean for unsampled
        # ones, as refreshed above) back-transformed with the random-effect variance of an UNSAMPLED area (sigma_b^2) and no area effect
        synth_boot <- NULL
        if (isTRUE(boot_synthetic)) {
          synth_boot <- if (!is.null(corrected_bt) && .use_leaf) LM$weighted
                        else if (!is.null(corrected_bt))
                          agg_dom(corrected_bt(gb_pop_boot, .megb_re_var(corrected_bt, lmer_boot, rep(".synthetic.", length(domains)))[pop_dom_idx]))
                        else gb_pop_d_mean_boot
        }
        # Original scale: per-cell back-transform then aggregate (mirror point
        # estimate). Uses this iteration's refreshed per-cell predictions
        # gb_pop_boot and re-estimated u_d_boot; same corrected_bt, same unweighted
        # aggregation. Only the order differs from the previous
        # corrected_bt(aggregate) line.
        mean_boot_orig     <- if (!is.null(corrected_bt) && .use_leaf) {
          # identity back-transform: agg_dom(gb + u_d) = agg_dom(gb) + u_d, since
          # u_d is constant within the domain and the weights sum to one
          LM$weighted + u_d_boot
        } else if (!is.null(corrected_bt)) {
          cell_orig_boot <- corrected_bt(gb_pop_boot + u_d_boot[pop_dom_idx],
                                         .megb_re_var(corrected_bt, lmer_boot, domains)[pop_dom_idx])
          agg_dom(cell_orig_boot)
        } else mean_boot_t

        mean_boot_bench <- if (!is.null(benchmark_fn)) {
          bs_for_bench <- smp_data
          bs_for_bench$y_star <- y_star_smp[, i]
          if (!is.null(bm_target)) attr(bs_for_bench, "bm_target") <- bm_target[, i]
          benchmark_fn(mean_boot_orig, bs_for_bench, domains)
        } else NULL

        ran_sd <- as.data.frame(lme4::VarCorr(lmer_boot))$sdcor[1]
        err_sd <- stats::sigma(lmer_boot)

        boots_models[[i]] <- list(
          Mean_boot       = mean_boot_t,
          Mean_boot_orig  = mean_boot_orig,
          Mean_boot_bench = mean_boot_bench,
          error_sd_boot   = err_sd,
          ran_eff_sd_boot = ran_sd,
          em_iterations   = em$iterations
        )
        if (isTRUE(boot_synthetic)) boots_models[[i]]$Mean_boot_synth <- synth_boot
      }

      if (collect_diag) {
        diag_env <- getOption("povmap.leaves_only.diag_env")
        assign("gb_pop_d_mean_boot_mat", gb_pop_d_mean_boot_mat, envir = diag_env)
        assign("u_d_boot_mat",           u_d_boot_mat,           envir = diag_env)
        assign("gb_pop_cell_boot_list",  gb_pop_cell_boot_list,  envir = diag_env)
        assign("sb2_boot_vec",           sb2_boot_vec,           envir = diag_env)
        assign("domains",                domains,                envir = diag_env)
      }

      return(.mse_megb_collate(
        boots_models = boots_models, tau_star = tau_star, pop_data = pop_data,
        dom_name = dom_name, corrected_bt = corrected_bt,
        benchmark_fn = benchmark_fn, domains = domains, error_sd = error_sd,
        tau_star_orig_pc = tau_star_orig_pc, boot_area_mm = .bam
      ))
    }
  }

  # ── Else: full refit (legacy path, both GB and LMM each iteration) ──────────
  my_estim_f <- function(x, i = 1L) {
    # tune_bags = "finalists": every run's setting ("all"), replicate i's run only ("rotate") or the first ("first").
    # "chosen": one run (it draws new folds in each replicate), or with "all" the point fit's n_bag runs.
    .bp <- if (is.null(.bag_params)) NULL
           else switch(.bag_mode, all = .bag_params, first = .bag_params[1L],
                       rotate = .bag_params[((i - 1L) %% length(.bag_params)) + 1L])
    model_boot <- .megb_point_fit(
      Y                = x$y_star,
      X                = x[, .cov_names, drop = FALSE],
      data             = x,
      dom_name         = .dom_name,
      cov_names        = .cov_names,
      gradient_params  = .gradient_params,
      gbm_engine       = .gbm_engine,
      weights          = .smp_weights_vec,
      cv_folds         = .cv_folds,
      early_stopping   = .early_stopping,
      cv_nfold         = .cv_nfold,
      keep_fold_models = .fold_pred,
      em_maxit         = .max_iterations,
      em_tol           = .error_tolerance,
      em_stop          = .em_stop,
      em_combine       = .em_combine,
      # one run of the EM per replicate, or with tune_bags = "finalists" the point fit's runs with their settings
      n_bag            = if (!is.null(.bp)) length(.bp) else if (identical(.bag_mode, "all")) .n_bag else 1L,
      bag_params       = .bp
    )

    # Each replicate predicts as the point estimate does, from the replicate
    # fit's own fold models under fold-model prediction.
    upp <- .megb_unit_preds(model_boot, .smp_data, .pop_data, .Y, .dom_name, .cov_names,
                            .gbm_engine,
                            predict_sampled   = if (.fold_pred) .predict_sampled else "full",
                            predict_unsampled = if (.fold_pred) .predict_unsampled else "full")$unit_preds
    mean_preds <- upp |>
      dplyr::group_by(dom_name) |>
      dplyr::summarise(Mean = mean(unit_preds)) |>
      as.data.frame()

    mean_boot_t <- mean_preds[, "Mean"]   # transformed aggregate (mse path)

    # Original scale: per-cell back-transform then aggregate (mirror point
    # estimate). The full refit already produces per-cell pop predictions
    # (unit_preds, transformed, incl. the area effect); apply corrected_bt to each
    # cell, then aggregate, instead of back-transforming the aggregated mean.
    if (!is.null(.corrected_bt)) {
      .dom_chr <- as.character(upp$dom_name)
      .re_cv   <- .megb_re_var(.corrected_bt, if (!is.null(model_boot$megb_fit)) model_boot$megb_fit
                                                 else model_boot$effect_model, unique(.dom_chr))
      upp$.cell_orig <- .corrected_bt(upp$unit_preds, .re_cv[match(.dom_chr, unique(.dom_chr))])
      # Population-weighted domain mean (matches megb.R:380); unweighted fallback
      # when no pop weights were supplied. .pw_pop is aligned to .pop_data rows.
      if (!is.null(.pw_pop)) {
        upp$.pw <- .pw_pop
        mo <- upp |>
          dplyr::group_by(dom_name) |>
          dplyr::summarise(.M = sum(.cell_orig * .pw) / sum(.pw)) |>
          as.data.frame()
      } else {
        mo <- upp |>
          dplyr::group_by(dom_name) |>
          dplyr::summarise(.M = mean(.cell_orig)) |>
          as.data.frame()
      }
      mean_boot_orig <- mo$.M[match(mean_preds$dom_name, mo$dom_name)]
    } else {
      mean_boot_orig <- mean_boot_t
    }
    mean_boot_bench <- if (!is.null(.benchmark_fn)) .benchmark_fn(mean_boot_orig, x, as.character(mean_preds$dom_name))
                       else NULL

    list(
      Mean_boot       = mean_boot_t,
      Mean_boot_orig  = mean_boot_orig,
      Mean_boot_bench = mean_boot_bench,
      # Area keys of the three vectors above, in their own order. dplyr::group_by() on a factor returns the groups in LEVEL order, which is the order of the
      # framework's population frame (sampled areas first, then the rest as in the frame), not the alphabetical order of `domains` / tau_star. .mse_megb_collate()
      # puts every replicate vector into the order of `domains` by these keys.
      keys            = as.character(mean_preds$dom_name),
      error_sd_boot   = model_boot$error_sd,
      ran_eff_sd_boot = model_boot$ran_eff_sd
    )
  }
  # Lean environment: prevents furrr from serialising the full mse_megb frame to
  # each worker. Critically, excludes model$boosting (externalptr, non-exportable)
  # and large intermediate matrices (e_ij, u_i, pred_mat, boots_sample, etc.).
  environment(my_estim_f) <- list2env(
    list(
      .cov_names       = cov_names,
      .dom_name        = dom_name,
      .pop_data        = .megb_keep_cols(pop_data, c(dom_name, cov_names)),   # the workers read only the domain and the covariates
      .gradient_params = gradient_params,
      .formula_re      = formula_random_effects,
      .gbm_engine      = gbm_engine,
      .smp_data        = smp_data,
      .Y               = Y,
      .corrected_bt    = corrected_bt,
      .benchmark_fn    = benchmark_fn,
      .smp_weights_vec = smp_weights_vec,
      .pw_pop          = pw_pop,         # per-cell pop weights (sorted pop order), or NULL
      .cv_folds        = cv_folds,       # passed explicitly: parallel workers do not see options()
      .early_stopping  = early_stopping,
      .cv_nfold        = cv_nfold,
      .max_iterations  = MaxIterations,  # the point fit's EM settings (.megb_em_max_iterations)
      .error_tolerance = ErrorTolerance,
      .predict_sampled   = predict_sampled,
      .predict_unsampled = predict_unsampled,
      .fold_pred       = identical(predict_sampled, "crossfit") || identical(predict_unsampled, "foldmean"),
      .em_stop         = em_stop,
      .em_combine      = em_combine,
      .bag_params      = model$megb_fit$bag_params,
      .bag_mode        = bag_bootstrap,
      .n_bag           = max(1L, length(model$megb_fit$bag_iterations))
    ),
    parent = getNamespace("povmap")
  )

  # Each replicate refit gets its own seed, drawn once from `seed`, and runs
  # under the Mersenne-Twister generator. The fits then draw the same random
  # numbers (the cross-validation folds and any xgboost subsampling) in the
  # sequential loop and on any number of workers, so the result does not
  # depend on bootstrap_cores. Before 9 Dec 2026 the sequential loop used one
  # continuing stream and the parallel path furrr's streams, so the two
  # differed.
  rep_seeds <- .megb_replicate_seeds(seed, B)
  # Each replicate runs with this session's fastmegb.portable setting, which
  # multisession workers (Windows) would not otherwise see.
  my_rep_f <- function(i) {
    op <- options(fastmegb.portable = .portable)
    on.exit(options(op))
    .megb_with_seed(.rep_seeds[i], .estim_f(.boots_sample[[i]], i))
  }
  environment(my_rep_f) <- list2env(list(.rep_seeds = rep_seeds, .estim_f = my_estim_f,
                                         .boots_sample = boots_sample,
                                         .portable = isTRUE(getOption("fastmegb.portable", TRUE))),
                                    parent = getNamespace("povmap"))
  if (is.null(bootstrap_cores) || bootstrap_cores <= 1) {
    boots_models <- vector("list", B)
    for (i in seq_len(B)) {
      message("Bootstrap iteration ", i, " of ", B)
      boots_models[[i]] <- my_rep_f(i)
    }
  } else {
    os_type <- Sys.info()[["sysname"]]
    if (os_type == "Windows") {
      future::plan(future::multisession, workers = bootstrap_cores)
    } else {
      future::plan(future::multicore, workers = bootstrap_cores)
    }
    old_max <- getOption("future.globals.maxSize")
    options(future.globals.maxSize = 4 * 1024^3)  # 4 GiB: pop_data can be large
    # furrr's seed = TRUE works with L'Ecuyer-CMRG streams in this session. The caller's generator is restored afterwards,
    # so the session leaves as the sequential loop leaves it (unchanged) and later set.seed() calls draw as before.
    tryCatch(
      boots_models <- .megb_keep_rng(furrr::future_map(
        seq_len(B), my_rep_f,
        .options  = furrr::furrr_options(seed = TRUE),
        .progress = TRUE
      )),
      finally = {
        options(future.globals.maxSize = old_max)
        future::plan(future::sequential)
      }
    )
  }

  .mse_megb_collate(
    boots_models = boots_models, tau_star = tau_star, pop_data = pop_data,
    dom_name = dom_name, corrected_bt = corrected_bt,
    benchmark_fn = benchmark_fn, domains = domains, error_sd = error_sd,
    tau_star_orig_pc = tau_star_orig_pc, boot_area_mm = .bam
  )
}

# Internal: collate per-iteration bootstrap outputs into the matrices and
# summary frames mse_megb returns. Used by both the lmm_only and full paths.
.mse_megb_collate <- function(boots_models, tau_star, pop_data, dom_name,
                              corrected_bt, benchmark_fn, domains, error_sd,
                              tau_star_orig_pc = NULL, boot_area_mm = NULL) {

  # Robust column-bind of per-iteration vectors of length D. Drops iterations
  # whose slot is NULL or whose length disagrees with D (with a warning).
  D <- nrow(tau_star)
  collate_boot <- function(slot) {
    cols <- lapply(boots_models, function(b) {
      v <- b[[slot]]
      if (is.null(v)) return(NULL)
      v <- as.numeric(v)
      if (length(v) != D) return(NULL)
      # Pair by area key, not by row position: a replicate that carries its area keys (the full refit) is put into the order of `domains`, the order of tau_star.
      # Replicates without keys (leaves_only, lmm_only) are built in the order of `domains` by construction.
      if (!is.null(b$keys)) {
        k <- as.character(b$keys)
        if (length(k) != D || anyNA(match(domains, k)))
          stop("megb bootstrap: the area keys of a replicate do not match the domains of the truth (", slot, ").")
        v <- v[match(domains, k)]
      }
      v
    })
    keep <- which(!vapply(cols, is.null, logical(1)))
    n_drop <- length(cols) - length(keep)
    if (n_drop > 0L)
      warning("Dropped ", n_drop, " of ", length(cols),
              " bootstrap iterations with NULL or wrong-length '", slot, "'.")
    if (length(keep) == 0L) return(list(mat = NULL, keep = integer(0)))
    list(mat = do.call(cbind, cols[keep]), keep = keep)
  }

  cb_t    <- collate_boot("Mean_boot")
  cb_orig <- collate_boot("Mean_boot_orig")
  tau_b_t      <- cb_t$mat
  tau_b_orig   <- cb_orig$mat
  keep_orig    <- cb_orig$keep
  if (is.null(tau_b_t))
    stop("All bootstrap iterations failed to return a valid Mean_boot vector.")

  # Only the replicates kept by collate_boot: a dropped replicate must drop its truth column too.
  MSE_estimates <- rowMeans((tau_star[, cb_t$keep, drop = FALSE] - tau_b_t)^2, na.rm = TRUE)
  MSE_estimates <- data.frame(unique(pop_data[dom_name]), Mean = MSE_estimates)
  rownames(MSE_estimates) <- NULL

  tau_star_orig       <- NULL
  tau_star_orig_unb   <- NULL
  tau_b_bench         <- NULL
  tau_star_orig_bench <- NULL
  MSE_bench_estimates <- NULL
  if (!is.null(corrected_bt)) {
    # Prefer the per-cell-then-aggregate truth computed in mse_megb (mirrors the
    # point estimate's back-transform order). Fall back to the legacy
    # aggregate-then-back-transform only if it was not supplied (backward compat).
    tau_star_orig     <- if (!is.null(tau_star_orig_pc)) tau_star_orig_pc
                         else apply(tau_star, 2, corrected_bt)
    tau_star_orig_unb <- tau_star_orig[, keep_orig, drop = FALSE]
  }
  if (!is.null(corrected_bt) && !is.null(benchmark_fn)) {
    cb_bench    <- collate_boot("Mean_boot_bench")
    tau_b_bench <- cb_bench$mat
    if (!is.null(tau_b_bench) && !is.null(tau_star_orig)) {
      tau_star_orig_bench <- tau_star_orig[, cb_bench$keep, drop = FALSE]
      mse_bench_vec <- rowMeans((tau_star_orig_bench - tau_b_bench)^2, na.rm = TRUE)
      MSE_bench_estimates <- data.frame(unique(pop_data[dom_name]), Mean = mse_bench_vec)
      rownames(MSE_bench_estimates) <- NULL
    }
  }

  boot_error_sd        <- sapply(boots_models, getElement, "error_sd_boot")   |> unlist()
  boot_ran_eff_sd_boot <- sapply(boots_models, getElement, "ran_eff_sd_boot") |> unlist()
  boot_em_iterations   <- vapply(boots_models, function(b) if (is.null(b$em_iterations)) NA_integer_ else as.integer(b$em_iterations), integer(1))

  res <- list(
    call                 = match.call(),
    MSE_estimates        = MSE_estimates,
    MSE_bench_estimates  = MSE_bench_estimates,
    tau_b_t              = tau_b_t,
    tau_b_orig           = tau_b_orig,
    tau_b_bench          = tau_b_bench,
    bench_keep           = if (!is.null(benchmark_fn) && exists("cb_bench", inherits = FALSE)) cb_bench$keep else NULL,
    tau_star             = tau_star,
    tau_star_orig        = tau_star_orig,
    tau_star_orig_unb    = tau_star_orig_unb,
    tau_star_orig_bench  = tau_star_orig_bench,
    domains              = domains,
    boot_error_sd        = boot_error_sd,
    boot_ran_eff_sd_boot = boot_ran_eff_sd_boot,
    boot_em_iterations   = boot_em_iterations,
    error_sd_input       = error_sd
  )
  # boot_area_var != "legacy": the moment estimator and the pool size (NULL, so absent, for "legacy": legacy output is unchanged)
  if (!is.null(boot_area_mm)) res$boot_area_mm <- boot_area_mm
  # boot_synthetic = TRUE: D x B' matrix of the replicate synthetic predictions (reporting scale), columns paired with tau_star_orig_unb
  if (any(vapply(boots_models, function(b) !is.null(b$Mean_boot_synth), logical(1)))) {
    cb_syn <- collate_boot("Mean_boot_synth")
    synth <- matrix(NA_real_, nrow = D, ncol = length(keep_orig))
    if (!is.null(cb_syn$mat)) { j <- match(cb_syn$keep, keep_orig); ok <- !is.na(j); synth[, j[ok]] <- cb_syn$mat[, ok, drop = FALSE] }
    res$synth_boot_orig <- synth
  }
  res
}


# One seed per bootstrap replicate, drawn from `seed` on a stream of its own.
# The caller's random number state is left unchanged. With seed = NULL the
# seeds are drawn from the current state.
.megb_replicate_seeds <- function(seed, B) {
  if (is.null(seed)) return(sample.int(.Machine$integer.max, B))
  .megb_with_seed(as.integer(seed) + 7919L, sample.int(.Machine$integer.max, B))
}

# Evaluates expr and restores the caller's generator kind and state afterwards.
.megb_keep_rng <- function(expr) {
  kind <- RNGkind()
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (had) old <- get(".Random.seed", envir = globalenv())
  on.exit({
    RNGkind(kind[1], kind[2], kind[3])
    if (had) assign(".Random.seed", old, envir = globalenv())
    else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
      rm(".Random.seed", envir = globalenv())
  }, add = TRUE)
  expr
}

# Evaluates expr after set.seed(s) under R's default generators, and restores
# the caller's generator kind and state afterwards. The default kinds are set
# explicitly because a parallel worker may run under L'Ecuyer-CMRG.
.megb_with_seed <- function(s, expr) .megb_keep_rng({
  set.seed(s, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  expr
})
