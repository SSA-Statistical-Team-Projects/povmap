# Bridge to the fastmegb package. Every MEGB model fit in povmap goes through here:
# the point fit, the refits of the full-refit bootstrap, and the random-effect
# fits of the lmm_only and leaves_only bootstraps. With the lightgbm (default) and
# xgboost engines the whole EM is fastmegb::megb_fit(). The random-intercept model is always
# fastmegb::ri_lmm(), which gives the same fit as lme4::lmer(y ~ 1 + (1 | domain))
# from domain sums in compiled code.

# Random-intercept fit of y on the domains, as an object the rest of povmap can
# query with fixef(), ranef(), VarCorr(), sigma(), predict(), fitted() and
# logLik() as it did the lmer fit. REML = TRUE for the lmm_only bootstrap.
# fastmegb is in Suggests. Every path that needs it calls this first.
.require_fastmegb <- function() {
  if (!requireNamespace("fastmegb", quietly = TRUE)) {
    stop(paste0("megb() needs the fastmegb package, which is not installed. ",
                "Install it with remotes::install_github(\"worldbank/fastmegb\")."),
         call. = FALSE)
  }
  invisible(TRUE)
}

# megb() stops on a fastmegb build older than the one its defaults are set for,
# worldbank/fastmegb 4c87687 (16 Dec 2026), whose megb_tune() searches over the
# outer folds by default. Every build so far is numbered 0.1.0, so the version
# cannot tell them apart. The default of megb_tune()'s search can: it is
# "halving" in earlier builds, including the opt-in folds build e3f6b31.
.check_fastmegb_build <- function() {
  search <- formals(fastmegb::megb_tune)$search
  if (!any(grepl("\"folds\"", deparse(search), fixed = TRUE))) {
    stop(paste0("megb() needs fastmegb from 16 Dec 2026 or later (worldbank/fastmegb ",
                "4c87687), whose tuner searches over the outer folds by default. ",
                "The fastmegb installed at ", dirname(getNamespaceInfo("fastmegb", "path")),
                " is older. Reinstall it with remotes::install_github(\"worldbank/fastmegb\")."),
         call. = FALSE)
  }
  invisible(TRUE)
}

.megb_ri <- function(y, dom, w = NULL, REML = FALSE, dom_name = "domain") {
  .require_fastmegb()
  fit <- fastmegb::ri_lmm(y, as.factor(as.character(dom)), w, REML = REML)
  fit$dom_name <- dom_name
  class(fit) <- c("povmap_ri", class(fit))
  fit
}

#' @importFrom lme4 fixef ranef VarCorr isREML
#' @export
fixef.povmap_ri <- function(object, ...) c("(Intercept)" = object$intercept)

# As lme4: only domains with observations, and with condVar = TRUE the
# conditional variances in the attribute postVar.
#' @export
ranef.povmap_ri <- function(object, condVar = FALSE, ...) {
  obs <- object$sum_w > 0
  re <- data.frame("(Intercept)" = unname(object$ranef[obs]), check.names = FALSE,
                   row.names = object$levels[obs])
  if (isTRUE(condVar)) attr(re, "postVar") <- array(unname(object$condvar[obs]), c(1L, 1L, sum(obs)))
  stats::setNames(list(re), object$dom_name)
}

# The variance components in the layout of as.data.frame(lme4::VarCorr(fit)).
#' @export
VarCorr.povmap_ri <- function(x, sigma = 1, ...) {
  data.frame(grp = c(x$dom_name, "Residual"), var1 = c("(Intercept)", NA), var2 = NA_character_,
             vcov = c(x$sigma_u^2, x$sigma^2), sdcor = c(x$sigma_u, x$sigma),
             stringsAsFactors = FALSE)
}

#' @export
isREML.povmap_ri <- function(x, ...) isTRUE(x$REML)

#' @importFrom stats sigma
#' @export
sigma.povmap_ri <- function(object, ...) object$sigma

# newdata: a data frame with the domain column (domains not in the fit get the
# intercept), or NULL for the fitted values.
#' @export
predict.povmap_ri <- function(object, newdata = NULL, allow.new.levels = TRUE, ...) {
  if (is.null(newdata)) return(object$fitted)
  idx <- match(as.character(newdata[[object$dom_name]]), object$levels)
  re <- unname(object$ranef[idx])
  re[is.na(idx)] <- 0
  object$intercept + re
}

# The engines whose EM is fastmegb::megb_fit(). Other engines (catboost) use em_gb_lmm.
.megb_fm_engine <- function(gbm_engine) gbm_engine %in% c("xgboost", "lightgbm")

# Does the installed fastmegb fit LightGBM and refit its leaves (megb_control(engine)
# and megb_refresh(), 15 Dec 2026 or later)?
.megb_fastmegb_has_lightgbm <- function() {
  requireNamespace("fastmegb", quietly = TRUE) &&
    "engine" %in% names(formals(fastmegb::megb_control)) &&
    exists("megb_refresh", envir = asNamespace("fastmegb"), inherits = FALSE)
}

# The engine megb() uses. The default is LightGBM with random split thresholds
# (option megb.gbm_engine). With a fastmegb too old for it, a default choice falls
# back to xgboost with a message, and an explicit one is an error.
.megb_resolve_engine <- function(gbm_engine, explicit) {
  if (!identical(gbm_engine, "lightgbm") || .megb_fastmegb_has_lightgbm()) return(gbm_engine)
  if (explicit)
    stop("gbm_engine = \"lightgbm\" needs a fastmegb version with megb_control(engine) and megb_refresh() ",
         "(15 Dec 2026 or later). Update fastmegb or use gbm_engine = \"xgboost\".", call. = FALSE)
  message("megb(): the installed fastmegb predates its LightGBM engine, so gbm_engine = \"xgboost\" is used. ",
          "Update fastmegb for the LightGBM default.")
  "xgboost"
}

# The control of fastmegb::megb_fit() for povmap's settings. The diagnostic hooks of
# em_gb_lmm (options povmap.megb.cv_group_map and povmap.boot_ea.consist) have
# no counterpart in the fastmegb package.
.megb_control <- function(cv_folds, early_stopping, cv_nfold, keep_fold_models,
                          em_maxit, em_tol, em_stop, em_combine, n_bag = 1L,
                          engine = "xgboost") {
  .require_fastmegb()
  if (!is.null(getOption("povmap.megb.cv_group_map")))
    stop("options(povmap.megb.cv_group_map) is not supported: megb fits now use the fastmegb package.")
  if (isTRUE(getOption("povmap.boot_ea.consist", FALSE)))
    stop("options(povmap.boot_ea.consist = TRUE) is not supported: megb fits now use the fastmegb package.")
  # em_tol = NULL leaves fastmegb's own default in place.
  args <- list(em_maxit = em_maxit, cv_nfold = cv_nfold,
               cv_folds = match.arg(cv_folds, c("domain", "rows")),
               early_stopping = !isFALSE(early_stopping),
               keep_fold_models = isTRUE(keep_fold_models),
               em_stop = em_stop, combine = em_combine)
  if (!is.null(em_tol)) args$em_tol <- em_tol
  # n_bag is always passed to a fastmegb that has it (its own default is 5), so
  # povmap decides the number of runs. Older versions fit one run.
  if ("n_bag" %in% names(formals(fastmegb::megb_control))) args$n_bag <- as.integer(n_bag)
  else if (!identical(as.integer(n_bag), 1L))
    stop("n_bag = ", n_bag, " needs a fastmegb version with megb_control(n_bag = ) ",
         "(15 Dec 2026 or later). Use n_bag = 1 with the installed version.", call. = FALSE)
  # The engine is always passed to a fastmegb that has it, because its own default
  # (LightGBM) differs from the xgboost of older versions.
  if ("engine" %in% names(formals(fastmegb::megb_control))) args$engine <- engine
  else if (!identical(engine, "xgboost"))
    stop("gbm_engine = \"", engine, "\" needs a fastmegb version with megb_control(engine) ",
         "(15 Dec 2026 or later).", call. = FALSE)
  do.call(fastmegb::megb_control, args)
}

# Choice of the boosting parameters by fastmegb::megb_tune(), with the EM settings of
# the point fit. Returns the megb_tune object, or NULL when the installed fastmegb
# has no megb_tune() (with a message). If tuning fails, megb() stops, since an untuned fit in a tuned run
# would be wrong without notice (until 16 Dec 2026 it warned and continued). With
# options(megb.tune_failure = "warn") it warns instead and returns list(failed = TRUE, error = <message>),
# and the fit keeps the reference parameters. The random number stream is saved and
# restored, so the point fit that follows draws the same numbers as without tuning.
.megb_tune_params <- function(Y, X, dom, weights, gradient_params, cv_folds, early_stopping,
                              cv_nfold, em_maxit, em_tol, em_stop, em_combine,
                              tune_grid, tune_cores, seed, engine = "xgboost") {
  .require_fastmegb()
  ns <- asNamespace("fastmegb")
  if (!exists("megb_tune", envir = ns, inherits = FALSE)) {
    message("tune = TRUE needs a fastmegb version with megb_tune(); the installed version has none, so the parameters are not tuned.")
    return(NULL)
  }
  if (is.null(tune_cores)) {
    tune_cores <- getOption("fastmegb.tune_cores")
    if (is.null(tune_cores)) {
      nc <- tryCatch(parallel::detectCores(), error = function(e) NA_integer_)
      tune_cores <- if (is.na(nc)) 1L else as.integer(min(8L, max(1L, nc - 1L)))
    }
  }
  grid <- if (is.null(tune_grid)) fastmegb::megb_tune_grid() else tune_grid
  # The tuner predicts held-out domains from the fold models, so they are kept.
  ctl <- .megb_control(cv_folds, early_stopping, cv_nfold, TRUE, em_maxit, em_tol, em_stop, em_combine,
                       engine = engine)
  had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit({
    if (had_seed) assign(".Random.seed", old_seed, envir = globalenv())
    else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
      rm(".Random.seed", envir = globalenv())
  }, add = TRUE)
  # A failed tuning run (for example a failed memory allocation) stops megb(), unless
  # options(megb.tune_failure = "warn") asks to keep the reference parameters.
  on_fail <- getOption("megb.tune_failure", "stop")
  if (!identical(on_fail, "stop") && !identical(on_fail, "warn"))
    stop("options(megb.tune_failure) must be \"stop\" or \"warn\".", call. = FALSE)
  tryCatch(
    fastmegb::megb_tune(Y, data.matrix(X), dom, weights = weights, grid = grid,
                        params = gradient_params, control = ctl, seed = seed,
                        cores = tune_cores),
    error = function(e) {
      if (identical(on_fail, "stop"))
        stop("Tuning failed (", conditionMessage(e), "). megb() stops so that the fit is not left ",
             "untuned without notice. Set tune = FALSE to fit without tuning, or ",
             "options(megb.tune_failure = \"warn\") to continue with the reference parameters.",
             call. = FALSE)
      warning("Tuning failed (", conditionMessage(e), "), so the parameters are not tuned ",
              "(options(megb.tune_failure = \"warn\")). The result records this in megb_model$tune$failed.",
              call. = FALSE)
      list(failed = TRUE, error = conditionMessage(e))
    })
}

# The MEGB model fit, in the layout em_gb_lmm returns. With the lightgbm and xgboost
# engines the EM is fastmegb::megb_fit(), which uses R's random number stream as em_gb_lmm
# did (the caller sets the seed). The single-iterate fields (boosting,
# effect_model, the fold models and their out-of-fold predictions) are those of
# the last iterate megb_fit kept, which the leaves_only bootstrap builds on.
# Predictions use the whole fit (megb_fit), which can average several iterates.
# Other engines use em_gb_lmm, whose random-effect step is fastmegb::ri_lmm().
.megb_point_fit <- function(Y, X, data, dom_name, cov_names, gradient_params, gbm_engine,
                            weights, cv_folds, early_stopping, cv_nfold, keep_fold_models,
                            em_maxit, em_tol, em_stop = "plateau", em_combine = "average",
                            n_bag = 1L, bag_params = NULL, ...) {
  if (!.megb_fm_engine(gbm_engine) && !identical(as.integer(n_bag), 1L))
    stop("n_bag > 1 is implemented for gbm_engine = \"lightgbm\" and \"xgboost\" only.", call. = FALSE)
  if (!.megb_fm_engine(gbm_engine))
    return(em_gb_lmm(Y = Y, X = X, formula_random_effects = paste0("(1|", dom_name, ")"),
                     data = data, gradient_params = gradient_params, initial_random_effects = 0,
                     max_iterations = em_maxit, error_tolerance = em_tol, dom_name = dom_name,
                     cov_names = cov_names, gbm_engine = gbm_engine, weights = weights,
                     cv_folds = cv_folds, early_stopping = early_stopping,
                     keep_fold_models = keep_fold_models, cv_nfold = cv_nfold, ...))
  ctl <- .megb_control(cv_folds, early_stopping, cv_nfold, keep_fold_models,
                       em_maxit, em_tol, em_stop, em_combine, n_bag, engine = gbm_engine)
  # bag_params (tune_bags = "finalists"): the settings of each run of the EM. Without
  # them the call is the one of earlier versions.
  fit <- if (is.null(bag_params))
    fastmegb::megb_fit(Y, data.matrix(X), data[[dom_name]], weights = weights,
                       params = gradient_params, control = ctl, seed = NULL)
  else
    fastmegb::megb_fit(Y, data.matrix(X), data[[dom_name]], weights = weights,
                       params = gradient_params, control = ctl, seed = NULL,
                       bag_params = bag_params)
  # The single-iterate fields are those of the last kept iterate of the first run
  # of the EM. With n_bag > 1 the bootstrap builds on that run only.
  last <- .megb_first_run_last(fit)
  lmm <- last$lmm
  lmm$dom_name <- dom_name
  class(lmm) <- c("povmap_ri", class(lmm))
  list(
    call                 = match.call(),
    boosting             = last$booster,
    effect_model         = lmm,
    dom_name_effects     = ranef(lmm),
    ran_eff_sd           = fit$sigma_u,
    error_sd             = fit$sigma_e,
    variance_covariance  = VarCorr(lmm),
    log_lik              = fit$log_lik,
    iterations_used      = fit$iterations,
    residuals            = fit$residuals,
    dom_name             = dom_name,
    initial_random_effects = 0,
    importance_matrix    = get_feature_importance(engine = gbm_engine, model = last$booster,
                                                  features_train = X, train_pool = NULL),
    eval_log             = last$eval_log,
    best_iter            = last$best_iter,
    gradient_params      = gradient_params,
    fold_models          = if (isTRUE(keep_fold_models)) last$fold_models else NULL,
    fold_domains         = if (isTRUE(keep_fold_models)) last$fold_domains else NULL,
    fold_rows            = if (isTRUE(keep_fold_models)) last$fold_rows else NULL,
    oof_prediction       = if (isTRUE(keep_fold_models)) last$oof else NULL,
    megb_fit             = fit
  )
}

# Unit predictions of a fit from .megb_point_fit, as megb_em formed them from
# gbm_predict() and .megb_compose_preds(). Returns unit_pred_smp and gb_smp (the
# full booster on the sample plus the random effect), unit_preds (population:
# unit_preds, gb_pop, dom_name) under predict_sampled / predict_unsampled, and,
# with fold-model prediction, the crossfit diagnostics.
.megb_unit_preds <- function(model, smp_data, pop_data, Y, dom_name, cov_names, gbm_engine,
                             predict_sampled = "full", predict_unsampled = "full") {
  fold_pred <- predict_sampled == "crossfit" || predict_unsampled == "foldmean"
  fit <- model$megb_fit
  if (is.null(fit)) {
    ulp <- gbm_predict(model = model, smp_data = smp_data, pop_data = pop_data, Y = Y,
                       dom_name = dom_name, gbm_engine = gbm_engine, cov_names = cov_names)
    unit_preds <- ulp$unit_pred_pop
    crossfit <- NULL
    if (fold_pred) {
      cp <- .megb_compose_preds(model, smp_data, pop_data, dom_name, cov_names,
                                gb_pop = ulp$gb_pop, predict_sampled = predict_sampled,
                                predict_unsampled = predict_unsampled)
      crossfit <- c(cp$diag, list(unit_preds_full = unit_preds$unit_preds))
      unit_preds$unit_preds <- cp$unit_preds
      unit_preds$gb_pop     <- cp$gb_pop
    }
    return(list(unit_pred_smp = ulp$unit_pred_smp, gb_smp = ulp$gb_smp,
                unit_preds = unit_preds, crossfit = crossfit))
  }
  x_pop <- data.matrix(pop_data[, cov_names, drop = FALSE])
  d_pop <- as.character(pop_data[[dom_name]])
  p <- stats::predict(fit, x_pop, d_pop, sampled = predict_sampled, unsampled = predict_unsampled)
  re_smp <- Reduce(`+`, lapply(fit$members, function(m)
    stats::predict(m$lmm, as.character(smp_data[[dom_name]])) - m$lmm$intercept)) / length(fit$members)
  unit_preds <- data.frame(unit_preds = p$pred, gb_pop = p$gb, dom_name = pop_data[[dom_name]],
                           row.names = NULL)
  crossfit <- NULL
  if (fold_pred) {
    pf  <- stats::predict(fit, x_pop, d_pop, sampled = "full", unsampled = "full")
    pcf <- stats::predict(fit, x_pop, d_pop, sampled = "crossfit", unsampled = "full")
    pfm <- stats::predict(fit, x_pop, d_pop, sampled = "crossfit", unsampled = "foldmean")
    last <- .megb_first_run_last(fit)
    fold_of <- stats::setNames(rep(seq_along(last$fold_domains), lengths(last$fold_domains)),
                               unlist(last$fold_domains))
    x_smp <- data.matrix(smp_data[, cov_names, drop = FALSE])
    gb_smp_cf <- stats::predict(fit, x_smp, as.character(smp_data[[dom_name]]),
                                sampled = "crossfit", unsampled = "full")$gb
    crossfit <- list(unit_preds_foldmean = pfm$pred, unit_preds_crossfit = pcf$pred,
                     fold_of_domain = fold_of, gb_smp_crossfit = gb_smp_cf,
                     oof_max_abs_diff = max(abs(gb_smp_cf - fit$oof)),
                     unit_preds_full = pf$pred)
  }
  list(unit_pred_smp = fit$gb_smp + re_smp, gb_smp = fit$gb_smp,
       unit_preds = unit_preds, crossfit = crossfit)
}

# The settings of each run of the EM after tuning (megb(tune_bags = )). Returns NULL when
# no tuning result can give them (tuning off, failed or skipped), with a message under
# "finalists". Otherwise a list of n_bag parameter lists from fastmegb::megb_tune_bags(),
# the chosen setting first, with attribute "record": a data frame of the run and its
# setting. Under "chosen" every row of the record is the chosen setting.
.megb_tune_bag_params <- function(tune_result, tune_bags, n_bag, gbm_engine) {
  fin <- identical(tune_bags, "finalists")
  if (is.null(tune_result) || isTRUE(tune_result$failed) || !.megb_fm_engine(gbm_engine)) {
    if (fin) message("tune_bags = \"finalists\" needs a tuning result (tune = TRUE), so every run of the EM ",
                     "uses the same parameters.")
    return(NULL)
  }
  if (!("megb_tune_bags" %in% getNamespaceExports("fastmegb"))) {
    if (fin) stop("tune_bags = \"finalists\" needs a fastmegb version with megb_tune_bags() ",
                  "(20 Dec 2026 or later).", call. = FALSE)
    return(NULL)
  }
  bp <- fastmegb::megb_tune_bags(tune_result, n_bag)
  rec <- attr(bp, "settings")
  if (!fin) {
    rec <- rec[rep(1L, n_bag), , drop = FALSE]
    rec$bag <- seq_len(n_bag)
    rownames(rec) <- NULL
  }
  attr(bp, "record") <- rec
  bp
}

# The last kept iterate of the first run of the EM of a fastmegb fit (fastmegb
# versions without n_bag have one run).
.megb_first_run_last <- function(fit) {
  m <- if (is.null(fit$member_bags)) fit$members else fit$members[fit$member_bags == 1L]
  m[[length(m)]]
}
