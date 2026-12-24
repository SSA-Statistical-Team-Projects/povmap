# Internal input validation for megb_em
#' @importFrom checkmate assert_numeric assert_data_frame assert_names
#' @importFrom checkmate assert_factor assert_character assert_list
#' @importFrom checkmate assert_flag assert_integerish assert_choice

input_checks_megb <- function(Y, X, dom_name, smp_data, pop_data,
                               gradient_params, na.rm, seed,
                               bootstrap_cores, mse, B, gbm_engine) {

  checkmate::assert_numeric(Y, any.missing = FALSE, min.len = 1,
                             finite = TRUE, null.ok = FALSE, len = nrow(X))
  # Allow NAs in X: xgboost/lightgbm/catboost all handle missing predictors
  # natively, and na.rm = TRUE filters incomplete rows downstream. Matches
  # xgb()'s permissive behaviour.
  checkmate::assert_data_frame(X, col.names = "named", min.rows = 1,
                                min.cols = 1, any.missing = TRUE)
  checkmate::assert_character(names(X), any.missing = FALSE, min.len = 1)
  checkmate::assert_data_frame(pop_data, min.rows = 1, any.missing = TRUE)
  checkmate::assert_data_frame(smp_data, min.rows = 1, any.missing = TRUE)
  checkmate::assert_names(intersect(colnames(pop_data), colnames(smp_data)),
                           must.include = c(dom_name))

  # Unless options(fastmegb.portable = FALSE): factor levels, and so the dummy
  # columns of the design matrix, in byte order (C locale) instead of the collation
  # order of the session's locale, which differs between Windows and Linux.
  portable <- isTRUE(getOption("fastmegb.portable", TRUE))
  for (col_name in names(smp_data)) {
    if (is.character(smp_data[[col_name]])) {
      smp_data[[col_name]] <- if (portable) .megb_radix_factor(smp_data[[col_name]]) else as.factor(smp_data[[col_name]])
      warning("Variable ", col_name, " in smp_data coerced from character to factor.")
    } else if (portable && is.factor(smp_data[[col_name]]) && col_name != dom_name) {
      smp_data[[col_name]] <- .megb_radix_factor(smp_data[[col_name]])
    }
  }
  checkmate::assert_factor(smp_data[[dom_name]], any.missing = FALSE)

  for (col_name in names(pop_data)) {
    if (is.character(pop_data[[col_name]])) {
      pop_data[[col_name]] <- if (portable) .megb_radix_factor(pop_data[[col_name]]) else as.factor(pop_data[[col_name]])
      warning("Variable ", col_name, " in pop_data coerced from character to factor.")
    } else if (portable && is.factor(pop_data[[col_name]]) && col_name != dom_name) {
      pop_data[[col_name]] <- .megb_radix_factor(pop_data[[col_name]])
    }
  }
  checkmate::assert_factor(pop_data[[dom_name]], any.missing = FALSE)

  Y_name    <- tail(strsplit(deparse(substitute(Y)), "\\$")[[1]], 1)
  smp_vars  <- colnames(smp_data)[colnames(smp_data) != Y_name]
  missing_vars <- setdiff(smp_vars, colnames(pop_data))
  if (length(missing_vars) > 0)
    stop("Variables from smp_data missing in pop_data: ",
         paste(missing_vars, collapse = ", "))

  if (!all(unique(smp_data[[dom_name]]) %in% unique(pop_data[[dom_name]])))
    stop("There are domains in smp_data not present in pop_data.")

  checkmate::assert_choice(gbm_engine, choices = c("xgboost", "lightgbm", "catboost"))

  if (gbm_engine == "catboost" && !.has_catboost())
    stop("Package 'catboost' is required for gbm_engine = 'catboost'.")

  if (is.null(gradient_params)) {
    message("gradient_params is NULL - default parameters used for ", gbm_engine, ".")
    gradient_params <- switch(gbm_engine,
      "xgboost"  = { .require_fastmegb(); fastmegb::megb_params() },
      "lightgbm" = { .require_fastmegb(); fastmegb::megb_params() },
      "catboost" = list(loss_function = "RMSE", learning_rate = 0.1,
                        depth = 3, iterations = 100, subsample = 1)
    )
  }

  checkmate::assert_list(gradient_params, names = "named")
  # xgboost and lightgbm: settings missing from a partial list take fastmegb's defaults, not the
  # engine's own (xgboost: depth 6, min_child_weight 1, all threads). Before 14 Dec 2026 a partial
  # list was passed through as given. The names are xgboost's, which fastmegb maps for LightGBM.
  if (.megb_fm_engine(gbm_engine)) gradient_params <- .megb_fill_params(gradient_params)
  checkmate::assert_flag(na.rm)
  checkmate::assert_integerish(seed, lower = 1, null.ok = TRUE)
  checkmate::assert_integerish(bootstrap_cores, lower = 0)
  checkmate::assert_flag(mse)
  checkmate::assert_integerish(B, lower = 0)

  if (!is.null(seed)) set.seed(seed)

  if (!all(table(pop_data[, dom_name]) > 0))
    stop("All population domains must have at least one unit.")

  smp_check       <- smp_data[, setdiff(names(smp_data), dom_name), drop = FALSE]
  has_categorical <- any(sapply(smp_check, is.factor) | sapply(smp_check, is.character))
  if (has_categorical) {
    if (gbm_engine %in% c("xgboost", "lightgbm"))
      warning("One-hot encoding applied for categorical features (xgboost/lightgbm).")
    else if (gbm_engine == "catboost")
      message("CatBoost: native categorical handling enabled.")
  }

  list(smp_data = smp_data, pop_data = pop_data, gradient_params = gradient_params)
}


# The EM settings of megb's point fit, used also by every replicate fit of the
# full-refit bootstrap (bootstrap_refit = "full"), so the replicates converge as the
# point estimate does. Until 5 Oct 2026 the replicates were capped at 10 iterations
# against the point fit's 25.
.megb_em_max_iterations  <- 100L
# The tolerance of povmap's own EM loops, which compare the relative change of the
# log-likelihood: em_gb_lmm (catboost) and the leaves_only bootstrap EM.
# With em_tol = NULL the lightgbm and xgboost engines use fastmegb's own default instead.
.megb_em_error_tolerance <- 1e-04

# Internal core MEGB fitter (renamed from MEGB::megb to avoid namespace collision)
#' @importFrom dplyr group_by summarise
#' @importFrom stats predict

megb_em <- function(Y, X, dom_name, smp_data, pop_data,
                    gradient_params  = NULL,
                    na.rm            = TRUE,
                    seed,
                    mse              = FALSE,
                    B                = 100,
                    bootstrap_cores  = 0,
                    gbm_engine       = "xgboost",
                    smp_weights_vec  = NULL,
                    cv_folds         = getOption("megb.cv_folds", "domain"),
                    early_stopping   = getOption("megb.early_stopping", TRUE),
                    predict_sampled  = "full",
                    predict_unsampled = "full",
                    cv_nfold         = getOption("megb.cv_nfold", 10L),
                    keep_fold_models = FALSE,
                    em_maxit         = .megb_em_max_iterations,
                    em_tol           = NULL,
                    em_stop          = "plateau",
                    em_combine       = "average",
                    n_bag            = 1L,
                    tune_bags        = "chosen",
                    tune             = FALSE,
                    tune_grid        = NULL,
                    tune_cores       = NULL,
                    ...) {
  # smp_weights_vec: numeric vector of observation weights for smp_data rows,
  # aligned to the same indexing as Y / X / smp_data. Forwarded to em_gb_lmm
  # (and thence to the gradient booster and lme4::lmer). When NULL, all
  # observations are treated equally (historical behaviour).

  call       <- match.call()
  ts_gradient <- Sys.time()
  predict_sampled   <- match.arg(predict_sampled, c("full", "crossfit"))
  predict_unsampled <- match.arg(predict_unsampled, c("full", "foldmean"))
  # fold-model prediction: crossfit for sampled domains and/or the fold-model
  # average for unsampled ones; both use the fold models of the final EM iteration
  .crossfit <- predict_sampled == "crossfit" || predict_unsampled == "foldmean"
  if (.crossfit) {
    if (!.megb_fm_engine(gbm_engine))
      stop("predict_sampled = \"crossfit\" and predict_unsampled = \"foldmean\" are implemented for gbm_engine = \"lightgbm\" and \"xgboost\" only.")
    if (!identical(match.arg(cv_folds, c("domain", "rows")), "domain"))
      stop("predict_sampled = \"crossfit\" and predict_unsampled = \"foldmean\" need cv_folds = \"domain\": with row folds no fold model excludes a whole domain.")
    if (mse)
      stop("megb_em(): fold-model prediction with mse = TRUE is supported through megb() only.")
  }

  checked_inputs <- input_checks_megb(
    Y = Y, X = X, dom_name = dom_name, smp_data = smp_data,
    pop_data = pop_data, gradient_params = gradient_params,
    na.rm = na.rm, seed = seed, bootstrap_cores = bootstrap_cores,
    mse = mse, B = B, gbm_engine = gbm_engine
  )
  smp_data        <- checked_inputs$smp_data
  pop_data        <- checked_inputs$pop_data
  gradient_params <- checked_inputs$gradient_params
  rm(checked_inputs)

  if (na.rm) {
    comp_smp <- complete.cases(smp_data)
    smp_data <- smp_data[comp_smp, ]
    Y        <- Y[comp_smp]
    X        <- X[comp_smp, , drop = FALSE]
    if (!is.null(smp_weights_vec)) smp_weights_vec <- smp_weights_vec[comp_smp]
  }

  formula_random_effects <- paste0("(1|", dom_name, ")")
  cov_names              <- names(X)

  if (gbm_engine %in% c("xgboost", "lightgbm")) {
    # Build a model.frame ourselves with na.action = na.pass so NAs propagate
    # through one-hot encoding for xgboost/lightgbm to handle natively.
    # model.matrix.default does NOT forward na.action through ... to its
    # internal model.frame call — so passing na.action directly to
    # model.matrix() is silently ignored and rows still get dropped via the
    # global getOption("na.action"). Doing the model.frame step explicitly
    # produces an object with a "terms" attribute, which model.matrix then
    # uses as-is without re-calling model.frame.
    mm_formula  <- terms(~ . - 1, data = smp_data[, cov_names, drop = FALSE])
    mf_smp      <- stats::model.frame(mm_formula, data = smp_data,
                                       na.action = stats::na.pass)
    mf_pop      <- stats::model.frame(mm_formula, data = pop_data,
                                       na.action = stats::na.pass)
    X_smp_mm    <- stats::model.matrix(mm_formula, data = mf_smp)
    X_pop_mm    <- stats::model.matrix(mm_formula, data = mf_pop)
    X           <- X_smp_mm
    smp_data    <- cbind(smp_data[dom_name], as.data.frame(X_smp_mm))
    pop_data    <- cbind(pop_data[dom_name], as.data.frame(X_pop_mm))
    cov_names   <- colnames(X_smp_mm)
  }

  # Optional choice of the boosting parameters by fastmegb::megb_tune(), on the same
  # outcome, design matrix, domains, weights and EM settings as the point fit.
  tune_result <- NULL
  if (isTRUE(tune) && .megb_fm_engine(gbm_engine)) {
    tune_result <- .megb_tune_params(Y, X, smp_data[[dom_name]], smp_weights_vec, gradient_params,
                                     cv_folds, early_stopping, cv_nfold, em_maxit, em_tol,
                                     em_stop, em_combine, tune_grid, tune_cores, seed,
                                     engine = gbm_engine)
    if (!is.null(tune_result) && !isTRUE(tune_result$failed)) gradient_params <- tune_result$params
  }
  # The settings of each run of the EM (n_bag), recorded in megb_model$tune$bags. With
  # tune_bags = "finalists" the runs take the tuner's finalists, the chosen one first.
  bag_params <- .megb_tune_bag_params(tune_result, tune_bags, n_bag, gbm_engine)
  if (!is.null(tune_result) && !isTRUE(tune_result$failed) && !is.null(attr(bag_params, "record"))) {
    tune_result$tune_bags <- tune_bags
    tune_result$bags <- attr(bag_params, "record")
  }
  if (!identical(tune_bags, "finalists")) bag_params <- NULL

  model <- .megb_point_fit(
    Y                = Y,
    X                = X,
    data             = smp_data,
    dom_name         = dom_name,
    cov_names        = cov_names,
    gradient_params  = gradient_params,
    gbm_engine       = gbm_engine,
    weights          = smp_weights_vec,
    cv_folds         = cv_folds,
    early_stopping   = early_stopping,
    cv_nfold         = cv_nfold,
    keep_fold_models = .crossfit || isTRUE(keep_fold_models) ||
                       (mse && .megb_fm_engine(gbm_engine)),
    em_maxit         = em_maxit,
    em_tol           = em_tol,
    em_stop          = em_stop,
    em_combine       = em_combine,
    n_bag            = n_bag,
    bag_params       = bag_params,
    ...
  )

  # predict_sampled = "crossfit": each sampled domain's population rows are
  # predicted by the fold model that held that domain out, plus its random
  # effect, so the booster part and the random effect (fitted to those same
  # out-of-fold residuals) share one baseline. predict_unsampled = "foldmean":
  # unsampled domains' booster part is the average of the fold models'
  # predictions. When the fit averages several EM iterates (em_combine =
  # "average"), so do the predictions. unit_pred_smp and gb_smp are the full
  # booster's; they feed only the bootstrap, which under "crossfit" re-centres
  # them on the out-of-fold fit (mse_megb).
  up <- .megb_unit_preds(model, smp_data, pop_data, Y, dom_name, cov_names, gbm_engine,
                         predict_sampled = predict_sampled,
                         predict_unsampled = predict_unsampled)
  unit_pred_smp <- up$unit_pred_smp
  gb_smp        <- up$gb_smp
  unit_preds    <- up$unit_preds
  crossfit      <- up$crossfit

  mean_preds <- unit_preds |>
    dplyr::group_by(dom_name) |>
    dplyr::summarise(Mean = mean(unit_preds)) |>
    as.data.frame()

  if (!is.null(getOption("povmap.diag.range_file"))) {
    up <- as.numeric(unit_preds$unit_preds); eps <- 1e-7; mp <- mean_preds$Mean
    cat(sprintf("point_cells,n=%d,lt0=%.6f,le_eps=%.6f,gt1=%.6f,ge_1meps=%.6f,min=%.4f,max=%.4f
", length(up), mean(up < 0), mean(up <= eps), mean(up > 1), mean(up >= 1 - eps), min(up), max(up)), file = getOption("povmap.diag.range_file"), append = TRUE)
    cat(sprintf("point_wards,n=%d,lt0=%.6f,le_eps=%.6f,gt1=%.6f,ge_1meps=%.6f,min=%.4f,max=%.4f
", length(mp), mean(mp < 0), mean(mp <= eps), mean(mp > 1), mean(mp >= 1 - eps), min(mp), max(mp)), file = getOption("povmap.diag.range_file"), append = TRUE)
  }
  data_sum <- data_info(dom_name = dom_name, pop = pop_data, smp = smp_data)

  # ── n_d diagnostic: helps detect ML bias in bootstrap σ_u ──────────────────
  # Drop zero-count factor levels (out-of-sample domains) so statistics only
  # describe in-sample wards.
  n_d_tab    <- table(smp_data[[dom_name]])
  n_d_insamp <- as.numeric(n_d_tab[n_d_tab > 0])
  pct_sing   <- round(100 * mean(n_d_insamp == 1), 1)
  message(sprintf(
    "In-sample domains - n: %d  median n_d: %.1f  min: %d  max: %d  n_d=1: %d (%.1f%%)",
    length(n_d_insamp), median(n_d_insamp),
    min(n_d_insamp), max(n_d_insamp),
    sum(n_d_insamp == 1), pct_sing
  ))
  message(sprintf(
    "LMM variance components: sigma_u: %.4f  sigma_e: %.4f",
    model$ran_eff_sd, model$error_sd
  ))

  if (mse) {
    message("Bootstrap with ", B, " iterations has started")
    mse_estimated <- mse_megb(
      Y                      = Y,
      X                      = X,
      dom_name               = dom_name,
      smp_data               = smp_data,
      model                  = model,
      error_sd               = model$error_sd,
      pop_data               = pop_data,
      B                      = B,
      initial_random_effects = 0,
      ErrorTolerance         = em_tol,
      MaxIterations          = em_maxit,
      cov_names              = cov_names,
      gradient_params        = gradient_params,
      formula_random_effects = formula_random_effects,
      bootstrap_cores        = bootstrap_cores,
      seed                   = seed,
      gbm_engine             = gbm_engine,
      unit_pred_smp          = unit_pred_smp,
      gb_smp                 = gb_smp,
      unit_preds             = unit_preds,
      fold_fit               = .megb_fold_fit(model),
      em_stop                = em_stop,
      em_combine             = em_combine,
      ...
    )
  } else {
    mse_estimated <- NULL
  }

  model$tune <- tune_result
  res <- list(
    call          = call,
    Indicators    = mean_preds,
    data_sum      = data_sum,
    megb_model    = model,
    inp_smp_data  = list(smp_data = smp_data, target_var = Y),
    unit_preds_all = unit_preds,
    unit_pred_smp  = unit_pred_smp,
    gb_smp         = gb_smp,
    MSE_Estimates  = mse_estimated,
    time_gradient  = Sys.time() - ts_gradient,
    gradient_params = gradient_params,
    gbm_engine      = gbm_engine,
    X_proc                 = X,
    pop_data_proc          = pop_data,
    cov_names_proc         = cov_names,
    formula_random_effects = formula_random_effects,
    predict_sampled        = predict_sampled,
    predict_unsampled      = predict_unsampled,
    em_stop                = em_stop,
    em_combine             = em_combine,
    crossfit               = crossfit
  )
  class(res) <- "MEGB"
  res
}


# Internal: cross-fitted booster predictions (megb(predict_sampled = "crossfit")).
# model: em_gb_lmm output with fold_models / fold_domains. gb_pop: the full
# booster's population predictions. Returns, for population and sample rows, the
# prediction of the fold model that held the row's domain out (population rows of
# unsampled domains keep gb_pop), the variant with unsampled rows predicted by the
# mean of the fold models, and the fold of each sampled domain.
.megb_crossfit <- function(model, smp_data, pop_data, dom_name, cov_names, gb_pop) {
  fm <- model$fold_models; fdom <- model$fold_domains
  if (is.null(fm) || is.null(fdom) || length(fm) != length(fdom))
    stop("crossfit: the fit kept no fold models.")
  d_smp <- as.character(smp_data[[dom_name]])
  d_pop <- as.character(pop_data[[dom_name]])
  fold_of <- stats::setNames(rep(seq_along(fdom), lengths(fdom)), unlist(fdom))
  sampled <- unique(d_smp)
  if (anyDuplicated(names(fold_of)) || !setequal(names(fold_of), sampled))
    stop("crossfit: the fold models' held-out domains are not a partition of the sampled domains.")
  x_smp <- data.matrix(smp_data[, cov_names, drop = FALSE])
  x_pop <- data.matrix(pop_data[, cov_names, drop = FALSE])
  gb_smp <- rep(NA_real_, nrow(x_smp)); gb_pop_cf <- gb_pop
  for (k in seq_along(fm)) {
    is <- d_smp %in% fdom[[k]]; ip <- d_pop %in% fdom[[k]]
    if (any(is)) gb_smp[is] <- stats::predict(fm[[k]], x_smp[is, , drop = FALSE])
    if (any(ip)) gb_pop_cf[ip] <- stats::predict(fm[[k]], x_pop[ip, , drop = FALSE])
  }
  gb_pop_fm <- gb_pop_cf
  iu <- !(d_pop %in% sampled)
  if (any(iu))
    gb_pop_fm[iu] <- rowMeans(matrix(vapply(fm, function(b) stats::predict(b, x_pop[iu, , drop = FALSE]),
                                            numeric(sum(iu))), nrow = sum(iu)))
  list(gb_pop = gb_pop_cf, gb_pop_foldmean = gb_pop_fm, gb_smp = gb_smp, fold_of_domain = fold_of)
}


# Internal: the population predictions under fold-model prediction. Sampled rows
# take the crossfit booster part (predict_sampled = "crossfit") or the full
# booster's; unsampled rows the average of the fold models (predict_unsampled =
# "foldmean") or the full booster's; each plus its random effect (0 for unsampled
# domains). Used by megb_em and by the full-refit bootstrap. diag: the other
# combinations, for megb()'s $crossfit, and the out-of-fold check.
.megb_compose_preds <- function(model, smp_data, pop_data, dom_name, cov_names, gb_pop,
                                predict_sampled, predict_unsampled) {
  cf <- .megb_crossfit(model, smp_data, pop_data, dom_name, cov_names, gb_pop = gb_pop)
  re_pop <- stats::predict(model$effect_model, pop_data, allow.new.levels = TRUE) -
            lme4::fixef(model$effect_model)
  s <- as.character(pop_data[[dom_name]]) %in% names(cf$fold_of_domain)
  g <- gb_pop
  if (predict_sampled == "crossfit")   g[s]  <- cf$gb_pop[s]
  if (predict_unsampled == "foldmean") g[!s] <- cf$gb_pop_foldmean[!s]
  list(unit_preds = g + re_pop, gb_pop = g,
       diag = list(unit_preds_foldmean = cf$gb_pop_foldmean + re_pop,   # crossfit sampled + fold-mean unsampled
                   unit_preds_crossfit = cf$gb_pop + re_pop,            # crossfit sampled + full unsampled
                   fold_of_domain      = cf$fold_of_domain,
                   gb_smp_crossfit     = cf$gb_smp,
                   oof_max_abs_diff    = if (is.null(model$oof_prediction)) NA_real_
                                         else max(abs(cf$gb_smp - model$oof_prediction))))
}

# Internal: a partial xgboost parameter list completed with fastmegb::megb_params(). A default is skipped
# when the list already sets it under an alias (learning_rate for eta, nround for nrounds, n_jobs for nthread).
.megb_fill_params <- function(params) {
  .require_fastmegb()
  def <- fastmegb::megb_params()
  alias <- list(eta = "learning_rate", nrounds = "nround", nthread = "n_jobs")
  have <- names(params)
  keep <- vapply(names(def), function(n) !(n %in% have) && !any(alias[[n]] %in% have), logical(1))
  c(params, def[keep])
}

# A factor whose levels are in byte order (C locale), whatever the session's
# locale. A factor keeps its levels, reordered. Used under options(fastmegb.portable = TRUE).
.megb_radix_factor <- function(x) {
  lev <- if (is.factor(x)) levels(x) else unique(x[!is.na(x)])
  factor(as.character(x), levels = sort(lev, method = "radix"))
}

# sort(), in byte order unless options(fastmegb.portable = FALSE), so that the
# order does not depend on the session's locale. Otherwise sort() as before.
.megb_sort <- function(x) {
  if (isTRUE(getOption("fastmegb.portable", TRUE))) sort(x, method = "radix") else sort(x)
}
