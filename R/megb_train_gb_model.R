# Internal: train a gradient boosting model for a given engine
#' @importFrom xgboost xgb.train xgb.cv xgb.DMatrix

train_gbmodel <- function(model_type, features_train, response_train,
                           params, cat_idx0 = integer(0),
                           weights = NULL, fit_full = TRUE, groups = NULL,
                           cv_folds       = getOption("megb.cv_folds", "domain"),
                           early_stopping = getOption("megb.early_stopping", TRUE),
                           keep_fold_models = FALSE,
                           cv_nfold = getOption("megb.cv_nfold", 10L), ...) {
  # groups (xgboost only): the domain of each row.
  # cv_folds (xgboost only): "domain" (default) makes xgb.cv hold out 5 folds of
  # whole domains; "rows" uses nfold = 5 over random rows. "domain" with no groups
  # falls back to "rows" with a message. See ?megb.
  # early_stopping: FALSE trains the fold models and the booster to the full
  # nrounds (no early stopping), as povmap::xgb does. Default TRUE.
  # cv_nfold (xgboost only): the number of cross-validation folds, of whole domains
  # or of rows. Default 10 (from povmap 1.0.1; it was 5). With 5 the fold
  # assignment and RNG stream are exactly those of the historical code.
  # keep_fold_models (xgboost): TRUE also returns the fold boosters of xgb.cv
  # (fold_models), the sample rows each one held out (fold_rows) and, with domain
  # folds, the domains each one held out (fold_domains). Used by the leaves_only
  # bootstrap (random effects from out-of-fold residuals) and by
  # megb(predict_sampled = "crossfit"). Saving them uses no random numbers, so the
  # out-of-fold predictions and the booster are unchanged.
  # weights: numeric vector of observation weights, length = nrow(features_train).
  # When NULL or all 1s, behaviour is unchanged from the historical default.
  #
  # fit_full (xgboost only): FALSE skips the full-data booster and returns the
  # cross-validation results (out-of-fold predictions, best_iter) plus the RNG
  # state at the point where the booster would have been trained. The one draw
  # xgb.train makes from R's RNG (its seed, when params carries none) is consumed
  # anyway, so the stream -- and every later fold assignment -- is unchanged.
  # em_gb_lmm uses this to train only the booster of the final EM iteration;
  # .xgb_full_fit() then reproduces that booster exactly. Requires out-of-fold
  # predictions; if they are unavailable the booster is trained as before.
  switch(
    model_type,

    "xgboost" = {
      nrounds    <- if (!is.null(params$nrounds)) params$nrounds
                   else if (!is.null(params$nround)) params$nround
                   else 1000
      xgb_params <- params[setdiff(names(params), c("nrounds", "nround"))]
      # Strip NULL / zero-length entries before they reach xgboost. Recent
      # xgboost versions serialise an empty param to '{}' and reject it with
      # "Invalid Parameter format for reg_alpha expect float but value='{}'",
      # which surfaces here whenever a tune slot (e.g. all_tunes[[k]]$alpha)
      # was saved as numeric(0) or NULL.
      xgb_params <- xgb_params[lengths(xgb_params) > 0L]

      dtrain <- xgboost::xgb.DMatrix(data  = data.matrix(features_train),
                                      label = response_train)
      if (!is.null(weights)) xgboost::setinfo(dtrain, "weight", as.numeric(weights))

      cv_folds <- match.arg(cv_folds, c("domain", "rows"))
      K <- as.integer(cv_nfold)
      if (length(K) != 1L || is.na(K) || K < 2L) stop("cv_nfold must be an integer of at least 2.")
      .es    <- !isFALSE(early_stopping)
      .folds <- NULL
      if (cv_folds == "domain" && is.null(groups))
        message("megb: cv_folds = \"domain\" but no domain labels were supplied; ",
                "using ", K, " folds of random rows instead.")
      if (cv_folds == "domain" && !is.null(groups)) {
        g  <- as.character(groups); ug <- unique(g)
        if (length(ug) < K) stop("cv_nfold = ", K, " exceeds the number of domains (", length(ug), ").")
        fd <- sample(rep_len(seq_len(K), length(ug)))     # K folds of whole domains
        # diagnostic hook (NOT upstream): options(povmap.megb.cv_group_map = <named vector, domain -> group>) assigns the folds to whole groups of domains (e.g. LGAs); unset = unchanged
        .cm <- getOption("povmap.megb.cv_group_map")
        if (!is.null(.cm)) { gg <- unname(.cm[ug]); if (anyNA(gg)) stop("cv_group_map misses domains."); ugg <- unique(gg); if (length(ugg) < K) stop("fewer groups than folds."); fd <- sample(rep_len(seq_len(K), length(ugg)))[match(gg, ugg)] }
        .folds <- lapply(seq_len(K), function(k) which(g %in% ug[fd == k]))
      }
      .keep <- isTRUE(keep_fold_models)
      cv <- if (is.null(.folds)) xgboost::xgb.cv(
        params                = xgb_params,
        data                  = dtrain,
        nrounds               = nrounds,
        nfold                 = as.numeric(K),   # double, as the historical literal 5
        early_stopping_rounds = if (.es) 10 else NULL,
        verbose               = 0,
        prediction            = TRUE,   # keep out-of-fold preds for honest sigma_e
        callbacks             = if (.keep) list(xgboost::xgb.cb.cv.predict(save_models = TRUE)) else list(),
        ...
      ) else xgboost::xgb.cv(
        params                = xgb_params,
        data                  = dtrain,
        nrounds               = nrounds,
        folds                 = .folds,
        early_stopping_rounds = if (.es) 10 else NULL,
        verbose               = 0,
        prediction            = TRUE,
        callbacks             = if (.keep) list(xgboost::xgb.cb.cv.predict(save_models = TRUE)) else list(),
        ...
      )
      fold_models <- fold_domains <- fold_rows <- NULL
      if (.keep) {
        fold_models  <- cv$cv_predict$models
        fold_rows    <- if (!is.null(.folds)) .folds else cv$folds
        if (!is.null(.folds)) fold_domains <- lapply(seq_len(K), function(k) ug[fd == k])
        if (length(fold_models) != K || length(fold_rows) != K)
          stop("xgb.cv did not return the ", K, " fold models and folds.")
      }
      # xgboost >= 3 reports the early-stopping round in cv$early_stop$best_iteration
      # (1-based: the number of rounds); cv$best_iteration no longer exists there and
      # reading it returned NULL, so until 28 Sep 2026 every booster fell back to the
      # full nrounds cap while the out-of-fold predictions (taken by xgb.cv at the best
      # round) came from shorter fold models. Older xgboost kept it in cv$best_iteration.
      best_iter <- cv$early_stop$best_iteration
      if (is.null(best_iter)) best_iter <- cv$best_iteration
      if (is.null(best_iter) || length(best_iter) == 0 || !is.finite(best_iter) || best_iter <= 0)
        best_iter <- nrounds
      best_iter <- as.integer(best_iter)
      # Out-of-fold (held-out) predictions, used by em_gb_lmm to estimate the
      # idiosyncratic error variance from held-out rather than in-sample residuals.
      # A strong learner overfits within-area in-sample, which deflates sigma_e and
      # inflates the EBLUP shrinkage toward 1 (the RE then over-absorbs covariate-
      # predictable area structure). xgboost >= 2.x returns these in $cv_predict;
      # older versions in $pred.
      oof <- cv$cv_predict; if (is.null(oof)) oof <- cv$pred
      if (is.list(oof)) oof <- oof[[1]]
      oof <- suppressWarnings(as.numeric(oof))
      if (length(oof) != nrow(features_train)) oof <- NULL  # guard: fall back to in-sample

      if (!fit_full && !is.null(oof)) {
        rng_state <- get(".Random.seed", envir = globalenv())
        if (!("seed" %in% names(xgb_params))) sample(.Machine$integer.max, size = 1)  # xgb.train's own draw
        return(list(engine         = "xgboost",
                    boosting       = NULL,
                    best_iter      = best_iter,
                    feature_names  = colnames(features_train),
                    prediction     = NULL,
                    oof_prediction = oof,
                    eval_log       = cv$evaluation_log,
                    train_pool_schema = NULL,
                    fold_models    = fold_models,
                    fold_domains   = fold_domains,
                    fold_rows      = fold_rows,
                    deferred       = list(rng_state = rng_state, params = xgb_params,
                                          nrounds = best_iter, weights = weights)))
      }

      booster <- xgboost::xgb.train(
        data    = dtrain,
        params  = xgb_params,
        nrounds = best_iter,
        verbose = 0
      )

      list(engine        = "xgboost",
           boosting      = booster,
           best_iter     = best_iter,
           feature_names = colnames(features_train),
           prediction    = stats::predict(booster, dtrain),
           oof_prediction = oof,
           eval_log      = cv$evaluation_log,
           train_pool_schema = NULL,
           fold_models   = fold_models,
           fold_domains  = fold_domains,
           fold_rows     = fold_rows)
    },

    "lightgbm" = {
      if (!requireNamespace("lightgbm", quietly = TRUE))
        stop("Package 'lightgbm' is required for gbm_engine = 'lightgbm'.")
      nrounds <- if (!is.null(params$nrounds)) params$nrounds else 1000
      dtrain  <- lightgbm::lgb.Dataset(data.matrix(features_train), label = response_train,
                                       weight = if (!is.null(weights)) as.numeric(weights) else NULL)

      cv <- lightgbm::lgb.cv(
        params                = params,
        data                  = dtrain,
        nrounds               = nrounds,
        nfold                 = 5,
        early_stopping_rounds = 10,
        verbose               = -1,
        eval_train_metric     = TRUE,
        ...
      )
      best_iter <- cv$best_iter

      booster <- lightgbm::lgb.train(
        params  = params,
        data    = dtrain,
        nrounds = best_iter,
        verbose = -1
      )
      pred_train  <- stats::predict(booster, data.matrix(features_train))
      train_rmse  <- unlist(cv$record_evals$train$rmse$eval)
      valid_rmse  <- unlist(cv$record_evals$valid$rmse$eval)
      eval_log    <- data.frame(iter  = seq_along(train_rmse),
                                train = as.numeric(train_rmse),
                                valid = as.numeric(valid_rmse))

      list(engine        = "lightgbm",
           boosting      = booster,
           best_iter     = best_iter,
           feature_names = colnames(features_train),
           prediction    = pred_train,
           eval_log      = eval_log,
           train_pool_schema = NULL)
    },

    "catboost" = {
      if (!.has_catboost())
        stop("Package 'catboost' is required for gbm_engine = 'catboost'.")
      train_pool <- .catboost_fun("catboost.load_pool")(data = features_train, label = response_train,
                                                 weight = if (!is.null(weights)) as.numeric(weights) else NULL)

      cv <- .catboost_fun("catboost.cv")(pool = train_pool, params = params,
                                   early_stopping_rounds = 10, ...)

      numeric_cols <- vapply(cv, is.numeric, logical(1))
      metric_col   <- names(cv)[numeric_cols][1]
      best_iter    <- which.min(cv[[metric_col]])
      params$iterations <- best_iter

      booster    <- .catboost_fun("catboost.train")(learn_pool = train_pool, params = params)
      pred_train <- as.numeric(.catboost_fun("catboost.predict")(booster, train_pool))
      eval_log   <- cv
      if (!("iter" %in% names(eval_log))) eval_log$iter <- seq_len(nrow(eval_log))

      list(engine            = "catboost",
           boosting          = booster,
           best_iter         = best_iter,
           feature_names     = colnames(features_train),
           prediction        = pred_train,
           eval_log          = eval_log,
           train_pool_schema = train_pool)
    },

    stop("gbm_engine must be one of 'xgboost', 'lightgbm', or 'catboost'.")
  )
}

# Internal: train the full-data xgboost booster that train_gbmodel(fit_full = FALSE)
# skipped, exactly as train_gbmodel would have: same DMatrix construction, same
# params and rounds, and R's RNG set to the state at the skipped call so xgb.train
# draws the same seed. The caller's RNG state is restored afterwards.
.xgb_full_fit <- function(deferred, features_train, response_train) {
  dtrain <- xgboost::xgb.DMatrix(data  = data.matrix(features_train),
                                  label = response_train)
  if (!is.null(deferred$weights)) xgboost::setinfo(dtrain, "weight", as.numeric(deferred$weights))
  state_after <- get(".Random.seed", envir = globalenv())
  assign(".Random.seed", deferred$rng_state, envir = globalenv())
  on.exit(assign(".Random.seed", state_after, envir = globalenv()), add = TRUE)
  booster <- xgboost::xgb.train(data = dtrain, params = deferred$params,
                                nrounds = deferred$nrounds, verbose = 0)
  list(boosting = booster, prediction = stats::predict(booster, dtrain))
}

# 'catboost' is not on CRAN, so it cannot be declared in DESCRIPTION.
# Its functions are looked up at run time, after requireNamespace() has
# confirmed that the package is installed.
.catboost_fun <- function(name) {
  getExportedValue("catboost", name)
}

.has_catboost <- function() {
  pkg <- "catboost"
  requireNamespace(pkg, quietly = TRUE)
}
