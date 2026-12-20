# Parallel leaves_only bootstrap (branch megb-speed-bootstrap off 2913cc9).
#
# The leaves_only replicate loop of mse_megb() draws no random numbers (y_star_smp, the bootstrap truth and the benchmark target draws
# are all made before the loop), and every replicate depends only on its column of y_star_smp and on objects built once per fit. The
# replicates are therefore independent and give the same numbers in any order on any worker.
#
# .megb_leaf_rep() is a copy of the loop body in mse_megb() (the sequential loop there is untouched and stays the default), with
# `next` turned into return() and the options read in the main process passed in S. mse_megb() calls .megb_leaf_rep_parallel()
# when bootstrap_refit = "leaves_only", bootstrap_cores > 1 and no diagnostic environment is set. Bit-identity of the two paths is
# tested in tests/testthat/test-megb-parallel-bootstrap.R.

.megb_par_env <- new.env(parent = emptyenv())

# domain mean of a cell-level vector (the mse_megb() agg_dom closure, standalone so that no function frame is serialised)
.megb_agg_dom <- function(v, pop_dom_idx, pw_pop) {
  if (is.null(pw_pop)) as.numeric(tapply(v, pop_dom_idx, mean))
  else as.numeric(tapply(v * pw_pop, pop_dom_idx, sum) / tapply(pw_pop, pop_dom_idx, sum))
}

.megb_leaf_rep <- function(i, S) {
  CFB <- S$CFB; X_smp_mat <- S$X_smp_mat; X_pop_mat <- S$X_pop_mat; y_star_smp <- S$y_star_smp
  w_ref <- S$w_ref; fit_data <- S$fit_data; lmm_formula <- S$lmm_formula; smp_weights_vec <- S$smp_weights_vec
  .use_leaf <- S$use_leaf; .cfp <- S$cfp; .cfu <- S$cfu; MaxIterations <- S$MaxIterations; ErrorTolerance <- S$ErrorTolerance
  unit_pred_smp <- S$unit_pred_smp; gb_smp <- S$gb_smp; orig_booster <- S$orig_booster; orig_nrounds <- S$orig_nrounds; L_full <- S$L_full
  LA <- S$LA; newdat_d <- S$newdat_d; pop_dom_idx <- S$pop_dom_idx; pw_pop <- S$pw_pop; corrected_bt <- S$corrected_bt
  domains <- S$domains; boot_synthetic <- S$boot_synthetic; benchmark_fn <- S$benchmark_fn; bm_target <- S$bm_target; smp_data <- S$smp_data
  agg_dom <- function(v) .megb_agg_dom(v, pop_dom_idx, pw_pop)

  fail <- NULL   # why this replicate came back empty (the sequential loop only message()s it; workers' messages are lost, so it is returned and reported by the caller)
  y_i <- y_star_smp[, i]
  em  <- tryCatch(
    .megb_leaf_em(CFB, X_smp_mat, X_pop_mat, y_i, w_ref, fit_data, lmm_formula, smp_weights_vec,
                  use_leaf = .use_leaf, predict = .cfp, predict_unsampled = .cfu,
                  max_iterations = if (isFALSE(S$opt_em)) 0L else MaxIterations,
                  error_tolerance = ErrorTolerance,
                  start_re = if (identical(S$opt_em_start, "point")) unit_pred_smp - gb_smp else NULL),
    error = function(e) { fail <<- paste0("leaf EM failed at iter ", i, ": ", conditionMessage(e)); message("  ", fail); NULL })
  if (is.null(em))
    return(list(Mean_boot = NULL, Mean_boot_orig = NULL, Mean_boot_bench = NULL,
                error_sd_boot = NA_real_, ran_eff_sd_boot = NA_real_, em_iterations = NA_integer_, fail = fail))
  gb_refreshed <- tryCatch(
    .megb_refresh(orig_booster, X_smp_mat, em$target, w_ref, orig_nrounds, L_full),
    error = function(e) { fail <<- paste0("refresh failed at iter ", i, ": ", conditionMessage(e)); message("  ", fail); NULL })
  if (is.null(gb_refreshed))
    return(list(Mean_boot = NULL, Mean_boot_orig = NULL, Mean_boot_bench = NULL,
                error_sd_boot = NA_real_, ran_eff_sd_boot = NA_real_, fail = fail))
  if (.use_leaf) {
    LM <- .megb_leaf_domain_means(LA, gb_refreshed)
    gb_pop_boot <- NULL
  } else {
    gb_pop_boot <- as.numeric(.megb_boot_predict(gb_refreshed, X_pop_mat))
  }
  {
    cfr <- em$cfr
    if (.cfp && .use_leaf) {
      LM$unweighted[CFB$pos_all] <- cfr$unweighted
      LM$weighted[CFB$pos_all]   <- cfr$weighted
    } else if (.cfp) {
      gb_pop_boot[CFB$ip_all] <- cfr$gb_pop
    }
    if (.cfu && length(CFB$posU) && .use_leaf) {
      LM$unweighted[CFB$posU] <- cfr$u_unweighted
      LM$weighted[CFB$posU]   <- cfr$u_weighted
    } else if (.cfu && length(CFB$posU)) {
      gb_pop_boot[CFB$ipU] <- cfr$u_gb_pop
    }
  }
  lmer_boot <- em$lmer
  if (is.null(lmer_boot))
    return(list(Mean_boot = NULL, Mean_boot_orig = NULL, Mean_boot_bench = NULL,
                error_sd_boot = NA_real_, ran_eff_sd_boot = NA_real_, fail = paste0("no random-effect fit at iter ", i)))
  re_per_d <- stats::predict(lmer_boot, newdata = newdat_d, allow.new.levels = TRUE)
  fe_boot  <- as.numeric(lme4::fixef(lmer_boot))[1]
  u_d_boot <- as.numeric(re_per_d) - fe_boot
  gb_pop_d_mean_boot <- if (.use_leaf) LM$unweighted
                        else as.numeric(tapply(gb_pop_boot, pop_dom_idx, mean))
  mean_boot_t        <- gb_pop_d_mean_boot + u_d_boot
  synth_boot <- NULL
  if (isTRUE(boot_synthetic)) {
    synth_boot <- if (!is.null(corrected_bt) && .use_leaf) LM$weighted
                  else if (!is.null(corrected_bt))
                    agg_dom(corrected_bt(gb_pop_boot, .megb_re_var(corrected_bt, lmer_boot, rep(".synthetic.", length(domains)))[pop_dom_idx]))
                  else gb_pop_d_mean_boot
  }
  mean_boot_orig     <- if (!is.null(corrected_bt) && .use_leaf) {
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
  out <- list(Mean_boot = mean_boot_t, Mean_boot_orig = mean_boot_orig, Mean_boot_bench = mean_boot_bench,
              error_sd_boot = err_sd, ran_eff_sd_boot = ran_sd, em_iterations = em$iterations)
  if (isTRUE(boot_synthetic)) out$Mean_boot_synth <- synth_boot
  out
}

.megb_pkg_id <- function() {
  d <- utils::packageDescription("povmap")
  sha <- d$RemoteSha
  list(povmap_version = as.character(d$Version), remote_sha = if (is.null(sha)) NA_character_ else as.character(sha),
       povmap_lib = normalizePath(dirname(find.package("povmap")), winslash = "/", mustWork = FALSE),
       xgboost_version = as.character(utils::packageVersion("xgboost")),
       fastmegb_lib = normalizePath(getNamespaceInfo(loadNamespace("fastmegb"), "path"), winslash = "/", mustWork = FALSE),
       fastmegb_version = as.character(getNamespaceVersion(loadNamespace("fastmegb"))),
       lightgbm_version = tryCatch(as.character(utils::packageVersion("lightgbm")), error = function(e) NA_character_))
}

# Runs on every worker: stop unless it loaded the same povmap (version, RemoteSha, library), fastmegb (version, library), xgboost
# and lightgbm versions as the main process, then keep the per-fit state.
# A worker starts a fresh R session, so a user-level .Rprofile that changes .libPaths() can put another povmap build there.
.megb_par_init <- function(S, expect) {
  got <- .megb_pkg_id()
  if (!identical(got, expect)) {
    fmt <- function(z) sprintf("povmap %s (RemoteSha %s) from %s, fastmegb %s from %s, xgboost %s, lightgbm %s", z$povmap_version,
                               z$remote_sha, z$povmap_lib, z$fastmegb_version, z$fastmegb_lib, z$xgboost_version, z$lightgbm_version)
    stop("leaves_only bootstrap: a worker loaded a different build than the main process.
  main  : ", fmt(expect), "
  worker: ", fmt(got),
         "
Set R_LIBS / R_PROFILE_USER so that the workers see the same library first.", call. = FALSE)
  }
  assign("S", if (is.raw(S)) unserialize(S) else S, envir = .megb_par_env)
  invisible(NULL)
}
.megb_par_run  <- function(i) {
  S <- get("S", envir = .megb_par_env)
  if (is.null(S$bags)) .megb_leaf_rep(i, S) else .megb_leaf_rep_bags(i, S)   # bags: tune_bags = "finalists"
}

# Start the PSOCK cluster, retrying after a short pause: makeCluster() can fail on a busy machine when the port it picked is taken (seen once in testing).
.megb_make_cluster <- function(cores, tries = 3L, pause = 5) {
  err <- NULL
  for (a in seq_len(tries)) {
    cl <- tryCatch(parallel::makeCluster(cores), error = function(e) e)
    if (!inherits(cl, "error")) return(cl)
    err <- cl
    if (a < tries) {   # jitter from the clock, not from the RNG: the main session's random-number stream must not move
      wait <- pause * (0.5 + as.numeric(Sys.time()) %% 1)
      message("leaves_only bootstrap: cluster start failed (", conditionMessage(err), "); retrying in ", round(wait, 1), " s"); Sys.sleep(wait)
    }
  }
  stop(err)
}

# Run the B replicates on `cores` PSOCK workers (each gets S once) and return the list in replicate order.
# The workers inherit the environment of this process (R_LIBS, R_PROFILE_USER, OMP_NUM_THREADS), so they load the same povmap and
# xgboost builds; set OMP_NUM_THREADS = 1 first for single-threaded refreshes, as the sequential default does.
.megb_leaf_rep_parallel <- function(B, S, cores) {
  if (isTRUE(getOption("povmap.leaves_only.par_diag", FALSE)))   # serialised size of each object every worker receives
    message("leaves_only bootstrap, MB sent to each worker: ", paste(names(S), round(vapply(S, function(x) length(serialize(x, NULL)), 0) / 1e6, 1), collapse = ", "))
  cl <- .megb_make_cluster(cores)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  # S goes as one raw vector, serialised once here. Sending the list itself made R serialise it again for every worker
  # straight into the socket, which crashed (segfault in serialize()) in a cloud build with xgboost 3.1.2.
  parallel::clusterCall(cl, .megb_par_init, serialize(S, NULL), .megb_pkg_id())
  # An error that the replicate does not catch stops the whole call here, as it stops the sequential loop; the error text comes from the worker.
  res <- parallel::parLapplyLB(cl, seq_len(B), .megb_par_run, chunk.size = 2L)
  failed <- vapply(res, function(r) is.null(r$Mean_boot), NA)
  if (any(failed)) {   # the sequential loop message()s these; a worker's messages never reach the console, so say it here
    msgs <- vapply(res[failed], function(r) if (is.null(r$fail)) "no message" else as.character(r$fail), "")
    shown <- utils::head(unique(msgs), 5L)
    warning("leaves_only bootstrap: ", sum(failed), " of ", length(res), " replicates failed on the workers and are dropped from the MSE (replicates ",
            paste(utils::head(which(failed), 10L), collapse = ", "), if (sum(failed) > 10L) ", ...", "). Messages: ", paste(shown, collapse = " | "),
            if (length(unique(msgs)) > 5L) " | ..." else "", call. = FALSE)
  }
  lapply(res, function(r) { r$fail <- NULL; r })
}

# ── bag_bootstrap "rotate" / "all", or tune_bags = "finalists": the runs of the EM in the leaves_only bootstrap ──────────
# The point fit's n_bag runs (bags) of the EM each draw their own folds, and with megb(tune_bags = "finalists") each has its
# own tuned setting. The point estimate averages the runs. With bag_bootstrap = "rotate" replicate i uses run
# ((i - 1) mod n_bag) + 1 only, at the cost of a single-run bootstrap; "first" uses run 1 (as the default path does). With
# "all", for every run it refreshes that run's trees (the last kept iterate's full booster and fold models) on y*, fits that
# run's random effect from its fold models' out-of-fold residuals, and the runs are combined as the point estimate combines
# them. The booster parts and the random effects are averaged over the runs, the variance components too (the fit's
# sigma_u^2 and sigma_e^2 are member averages), and the back transformation is applied after averaging. With "chosen" and
# bag_bootstrap = "first" (the default) none of this runs.
# The per-run pieces the replicate needs, built once per fit. fit: the fastmegb fit (megb_model$megb_fit).
.megb_bag_boot_setup <- function(fit, X_smp_mat, X_pop_mat, sort_smp, d_smp, pop_dom_idx, domains, pw_pop,
                                 use_leaf, cfp, cfu, gradient_params) {
  n_run <- length(fit$bag_iterations)
  refresh_n <- getOption("povmap.leaves_only.refresh_nrounds")
  lapply(seq_len(n_run), function(b) {
    m <- fit$members[fit$member_bags == b]
    m <- m[[length(m)]]
    ob <- .megb_boot_trees(m$booster)
    nr <- if (inherits(ob, "megb_forest")) NA_integer_
          else if (!is.null(refresh_n)) as.integer(refresh_n)
          else tryCatch(xgboost::xgb.get.num.boosted.rounds(ob), error = function(e) {
            p <- if (!is.null(fit$bag_params)) fit$bag_params[[b]] else fit$params; n <- if (!is.null(p$nrounds)) p$nrounds else p$nround
            if (is.null(n)) stop("Could not determine original nrounds for refresh.")
            n
          })
    if (is.null(m$fold_models))
      stop("the leaves_only bootstrap needs the fit's fold models (megb keeps them when mse = TRUE).")
    ff <- list(fold_models = m$fold_models, fold_rows = m$fold_rows, fold_domains = m$fold_domains,
               oof_prediction = m$oof)
    list(orig_booster = ob, orig_nrounds = nr,
         L_full = if (inherits(ob, "megb_forest")) fastmegb::megb_leaf_index(ob, X_smp_mat) else NULL,
         LA = if (use_leaf) .megb_leaf_aggregator(ob, X_pop_mat, pop_dom_idx, length(domains), pw = pw_pop) else NULL,
         CFB = .megb_fold_boot_setup(ff, X_smp_mat, sort_smp, d_smp, X_pop_mat, pop_dom_idx, domains, pw_pop,
                                     use_leaf, predict = cfp, predict_unsampled = cfu))
  })
}

# One replicate over all runs. S: as for .megb_leaf_rep(), with bags (from .megb_bag_boot_setup()) and lmm_w (the weights
# of the random-effect fits, as the sequential default passes them).
.megb_leaf_rep_bags <- function(i, S) {
  X_smp_mat <- S$X_smp_mat; X_pop_mat <- S$X_pop_mat; y_star_smp <- S$y_star_smp; w_ref <- S$w_ref
  .use_leaf <- S$use_leaf; .cfp <- S$cfp; .cfu <- S$cfu; pop_dom_idx <- S$pop_dom_idx; pw_pop <- S$pw_pop
  corrected_bt <- S$corrected_bt; domains <- S$domains; newdat_d <- S$newdat_d
  agg_dom <- function(v) .megb_agg_dom(v, pop_dom_idx, pw_pop)
  empty <- function(msg) {
    message("  ", msg)
    list(Mean_boot = NULL, Mean_boot_orig = NULL, Mean_boot_bench = NULL,
         error_sd_boot = NA_real_, ran_eff_sd_boot = NA_real_, em_iterations = NA_integer_, fail = msg)
  }
  y_i <- y_star_smp[, i]
  # bag_bootstrap = "rotate": replicate i uses run ((i - 1) mod n_bag) + 1 only; "all": every run, averaged; "first": run 1
  runs <- switch(S$bag_mode, rotate = ((i - 1L) %% length(S$bags)) + 1L, all = seq_along(S$bags), first = 1L)
  parts <- vector("list", length(runs))
  for (j in seq_along(runs)) {
    b <- runs[j]
    bg <- S$bags[[b]]; CFB <- bg$CFB
    em <- tryCatch(
      .megb_leaf_em(CFB, X_smp_mat, X_pop_mat, y_i, w_ref, S$fit_data, S$lmm_formula, S$lmm_w,
                    use_leaf = .use_leaf, predict = .cfp, predict_unsampled = .cfu,
                    max_iterations = if (isFALSE(S$opt_em)) 0L else S$MaxIterations,
                    error_tolerance = S$ErrorTolerance,
                    start_re = if (identical(S$opt_em_start, "point")) S$unit_pred_smp - S$gb_smp else NULL),
      error = function(e) e)
    if (inherits(em, "error")) return(empty(paste0("leaf EM failed at iter ", i, ", run ", b, ": ", conditionMessage(em))))
    gb_ref <- tryCatch(.megb_refresh(bg$orig_booster, X_smp_mat, em$target, w_ref, bg$orig_nrounds, bg$L_full),
                       error = function(e) e)
    if (inherits(gb_ref, "error")) return(empty(paste0("refresh failed at iter ", i, ", run ", b, ": ", conditionMessage(gb_ref))))
    LM <- NULL; gb_pop_boot <- NULL
    if (.use_leaf) LM <- .megb_leaf_domain_means(bg$LA, gb_ref)
    else gb_pop_boot <- as.numeric(.megb_boot_predict(gb_ref, X_pop_mat))
    cfr <- em$cfr
    if (.cfp && .use_leaf) {
      LM$unweighted[CFB$pos_all] <- cfr$unweighted
      LM$weighted[CFB$pos_all]   <- cfr$weighted
    } else if (.cfp) {
      gb_pop_boot[CFB$ip_all] <- cfr$gb_pop
    }
    if (.cfu && length(CFB$posU) && .use_leaf) {
      LM$unweighted[CFB$posU] <- cfr$u_unweighted
      LM$weighted[CFB$posU]   <- cfr$u_weighted
    } else if (.cfu && length(CFB$posU)) {
      gb_pop_boot[CFB$ipU] <- cfr$u_gb_pop
    }
    lmer_boot <- em$lmer
    if (is.null(lmer_boot)) return(empty(paste0("no random-effect fit at iter ", i, ", run ", b)))
    re_per_d <- stats::predict(lmer_boot, newdata = newdat_d, allow.new.levels = TRUE)
    vc <- as.data.frame(lme4::VarCorr(lmer_boot))
    parts[[j]] <- list(
      LM = LM, gb_pop = gb_pop_boot,
      u_d = as.numeric(re_per_d) - as.numeric(lme4::fixef(lmer_boot))[1],
      s2u = vc$vcov[1], s2e = stats::sigma(lmer_boot)^2, iter = em$iterations,
      rv = if (!is.null(corrected_bt) && !.use_leaf) .megb_re_var(corrected_bt, lmer_boot, domains) else NULL,
      rv_syn = if (isTRUE(S$boot_synthetic) && !is.null(corrected_bt) && !.use_leaf)
                 .megb_re_var(corrected_bt, lmer_boot, rep(".synthetic.", length(domains))) else NULL)
  }
  avg <- function(f) Reduce(`+`, lapply(parts, f)) / length(parts)
  u_d_boot <- avg(function(p) p$u_d)
  if (.use_leaf) {
    lm_unw <- avg(function(p) p$LM$unweighted)
    lm_w   <- avg(function(p) p$LM$weighted)
    gb_pop_boot <- NULL
    gb_pop_d_mean_boot <- lm_unw
  } else {
    gb_pop_boot <- avg(function(p) p$gb_pop)
    gb_pop_d_mean_boot <- as.numeric(tapply(gb_pop_boot, pop_dom_idx, mean))
  }
  mean_boot_t <- gb_pop_d_mean_boot + u_d_boot
  synth_boot <- NULL
  if (isTRUE(S$boot_synthetic)) {
    synth_boot <- if (!is.null(corrected_bt) && .use_leaf) lm_w
                  else if (!is.null(corrected_bt))
                    agg_dom(corrected_bt(gb_pop_boot, avg(function(p) p$rv_syn)[pop_dom_idx]))
                  else gb_pop_d_mean_boot
  }
  mean_boot_orig <- if (!is.null(corrected_bt) && .use_leaf) {
    lm_w + u_d_boot
  } else if (!is.null(corrected_bt)) {
    agg_dom(corrected_bt(gb_pop_boot + u_d_boot[pop_dom_idx], avg(function(p) p$rv)[pop_dom_idx]))
  } else mean_boot_t
  mean_boot_bench <- if (!is.null(S$benchmark_fn)) {
    bs_for_bench <- S$smp_data
    bs_for_bench$y_star <- y_star_smp[, i]
    if (!is.null(S$bm_target)) attr(bs_for_bench, "bm_target") <- S$bm_target[, i]
    S$benchmark_fn(mean_boot_orig, bs_for_bench, domains)
  } else NULL
  out <- list(Mean_boot = mean_boot_t, Mean_boot_orig = mean_boot_orig, Mean_boot_bench = mean_boot_bench,
              error_sd_boot = sqrt(avg(function(p) p$s2e)), ran_eff_sd_boot = sqrt(avg(function(p) p$s2u)),
              em_iterations = avg(function(p) p$iter))
  if (isTRUE(S$boot_synthetic)) out$Mean_boot_synth <- synth_boot
  out
}
