# Boosting engine of xgb(). Every booster that xgb() trains goes through .xgb_gb_train(): the point fit,
# the refits of the benchmarked residual bootstrap and of the case bootstrap, and the fold fits of the
# out-of-fold residual pools. The settings that megb() also has (gbm_engine, n_bag, the cross-validated
# number of rounds) are carried in one list, `gb`, made by .xgb_gb_spec().
#
# The defaults are xgboost with n_bag = 5 (povmap 1.0.8.9014). With n_bag = 1 and early_stopping_rounds = NULL
# the booster is the one xgboost::xgb.train() call that xgb() made before, with the same data, parameters and number of rounds,
# and it draws from R's random-number stream exactly as before. Results are then those of earlier versions.
#
# The LightGBM engine maps xgb()'s parameter names onto LightGBM's in the same way as fastmegb, which fits
# megb(). Depth d allows up to 2^d leaves, min_child_weight is the minimum sum of weights in a leaf with
# LightGBM's own minimum of 20 rows per leaf turned off, and a covariate bin needs one row
# (min_data_in_bin = 1). extra_trees = TRUE draws each split threshold at random, as megb()'s default does.

.xgb_gb_spec <- function(engine = "xgboost", n_bag = 1L, early_stopping_rounds = NULL, cv_nfold = 10L,
                         extra_trees = TRUE) {
  list(engine = engine, n_bag = as.integer(n_bag), early_stopping_rounds = early_stopping_rounds,
       cv_nfold = as.integer(cv_nfold), extra_trees = isTRUE(extra_trees))
}

# The same settings for a single fit: the bootstrap refits and the pool fold fits use one booster, as
# megb()'s bootstrap uses the first run of the EM only.
.xgb_gb_single <- function(gb) { gb$n_bag <- 1L; gb }

# TRUE when the fit is the plain xgboost booster of earlier versions.
.xgb_gb_plain <- function(gb) {
  identical(gb$engine, "xgboost") && gb$n_bag == 1L && is.null(gb$early_stopping_rounds)
}

# LightGBM set by options(xgb.gbm_engine) with no lightgbm installed: fall back to xgboost with a message.
.xgb_resolve_engine <- function(gbm_engine, explicit) {
  if (!identical(gbm_engine, "lightgbm") || explicit || requireNamespace("lightgbm", quietly = TRUE)) return(gbm_engine)
  message("xgb(): the lightgbm package is not installed, so the boosters are fitted with xgboost. ",
          "Install lightgbm for the default engine, or set gbm_engine = \"xgboost\" to silence this message.")
  "xgboost"
}

.xgb_check_gb <- function(gbm_engine, n_bag, early_stopping_rounds, cv_nfold, extra_trees) {
  if (!is.character(gbm_engine) || length(gbm_engine) != 1L || !gbm_engine %in% c("xgboost", "lightgbm"))
    stop("gbm_engine must be \"xgboost\" or \"lightgbm\".", call. = FALSE)
  if (gbm_engine == "lightgbm" && !requireNamespace("lightgbm", quietly = TRUE))
    stop("gbm_engine = \"lightgbm\" needs the lightgbm package. Install it with install.packages(\"lightgbm\").",
         call. = FALSE)
  .whole <- function(x, lo, nm) {
    if (!is.numeric(x) || length(x) != 1L || is.na(x) || x < lo || x != round(x))
      stop(nm, " must be a whole number of at least ", lo, ".", call. = FALSE)
    as.integer(x)
  }
  n_bag <- .whole(n_bag, 1, "n_bag")
  if (!is.null(early_stopping_rounds)) early_stopping_rounds <- .whole(early_stopping_rounds, 1, "early_stopping_rounds")
  cv_nfold <- .whole(cv_nfold, 2, "cv_nfold")
  if (!is.logical(extra_trees) || length(extra_trees) != 1L || is.na(extra_trees))
    stop("extra_trees must be TRUE or FALSE.", call. = FALSE)
  .xgb_gb_spec(gbm_engine, n_bag, early_stopping_rounds, cv_nfold, extra_trees)
}

# xgboost parameter names mapped to LightGBM's, as in fastmegb. xgboost samples columns per tree, per
# level and per node, and LightGBM per tree and per node, so the per-level and per-node fractions are
# multiplied into LightGBM's per-node fraction: a split then sees the same expected share of the columns.
.xgb_lgb_params <- function(params, seed, extra_trees) {
  p <- list(objective = "regression", verbose = -1L, min_data_in_leaf = 1L, feature_pre_filter = FALSE,
            deterministic = TRUE, lambda_l2 = 1, num_threads = 1L, seed = as.integer(seed))
  map <- c(eta = "learning_rate", min_child_weight = "min_sum_hessian_in_leaf", lambda = "lambda_l2",
           alpha = "lambda_l1", gamma = "min_gain_to_split", subsample = "bagging_fraction",
           colsample_bytree = "feature_fraction", max_bin = "max_bin", max_delta_step = "max_delta_step",
           nthread = "num_threads", max_leaves = "num_leaves")
  for (n in intersect(names(params), names(map))) p[[map[[n]]]] <- params[[n]]
  bynode <- prod(unlist(params[intersect(c("colsample_bylevel", "colsample_bynode"), names(params))]))
  if (length(bynode) && bynode < 1) p$feature_fraction_bynode <- bynode
  if (!is.null(params$max_depth)) {
    d <- as.integer(params$max_depth)
    if (d <= 0L) {
      p$max_depth <- -1L
      if (is.null(params$max_leaves) || params$max_leaves == 0) p$num_leaves <- 131072L
    } else {
      p$max_depth <- d
      if (is.null(params$max_leaves) || params$max_leaves == 0) p$num_leaves <- as.integer(min(2^min(d, 17L), 131072L))
    }
  }
  if (!is.null(p$bagging_fraction) && p$bagging_fraction < 1) p$bagging_freq <- 1L
  p$extra_trees <- isTRUE(extra_trees)
  if (!is.null(params$objective)) {
    p$objective <- switch(params$objective,
      "reg:squarederror" = "regression",
      "reg:logistic" = "cross_entropy",
      "reg:gamma" = "gamma",
      stop("gbm_engine = \"lightgbm\" supports the objectives reg:squarederror, reg:logistic and reg:gamma, not ",
           params$objective, ".", call. = FALSE))
  }
  # Research pass-through: lgb_<name> sets LightGBM's <name> directly.
  for (n in grep("^lgb_", names(params), value = TRUE)) p[[sub("^lgb_", "", n)]] <- params[[n]]
  known <- c(names(map), "max_depth", "colsample_bylevel", "colsample_bynode", "objective", "seed",
             "min_data_in_bin", grep("^lgb_", names(params), value = TRUE))
  unknown <- setdiff(names(params), known)
  if (length(unknown))
    stop("gbm_engine = \"lightgbm\" does not support the parameters: ", paste(unknown, collapse = ", "), ".",
         call. = FALSE)
  p
}

.xgb_lgb_dataset <- function(X, y, w, params) {
  mdb <- if (!is.null(params$min_data_in_bin)) params$min_data_in_bin else 1L
  nt <- if (is.null(params$nthread)) 1L else as.integer(params$nthread)
  lightgbm::lgb.Dataset(X, label = y, weight = w,
                        params = list(max_bin = if (is.null(params$max_bin)) 255L else params$max_bin,
                                      verbose = -1L, feature_pre_filter = FALSE,
                                      min_data_in_bin = as.integer(mdb), num_threads = nt))
}

# Folds that hold out whole domains, as megb()'s cross-validation does.
.xgb_domain_folds <- function(dom, K) {
  ug <- unique(as.character(dom))
  if (length(ug) < K)
    stop("cv_nfold = ", K, " exceeds the number of sampled domains (", length(ug), ").", call. = FALSE)
  fd <- sample(rep_len(seq_len(K), length(ug)))
  lapply(seq_len(K), function(k) which(as.character(dom) %in% ug[fd == k]))
}

# One booster. With early_stopping_rounds the number of rounds is chosen first by cross-validation over
# domain folds, with nrounds as the maximum, and the booster is then trained on all rows with that number.
.xgb_gb_one <- function(X, y, w, params, nrounds, gb, dom, b) {
  esr <- gb$early_stopping_rounds
  if (gb$engine == "xgboost") {
    p <- params
    if (b > 1L && !is.null(p$seed)) p$seed <- p$seed + b - 1L
    dtrain <- xgboost::xgb.DMatrix(data = X, label = y, weight = w)
    best <- nrounds
    if (!is.null(esr)) {
      if (is.null(dom)) stop("early_stopping_rounds needs the domains of the sample rows.", call. = FALSE)
      folds <- .xgb_domain_folds(dom, gb$cv_nfold)
      cv <- xgboost::xgb.cv(params = p, data = dtrain, nrounds = nrounds, folds = folds,
                            early_stopping_rounds = esr, verbose = 0)
      best <- cv$early_stop$best_iteration
      if (is.null(best)) best <- cv$best_iteration
      if (is.null(best) || length(best) == 0 || !is.finite(best) || best <= 0) best <- nrounds
    }
    fit <- xgboost::xgb.train(data = dtrain, params = p, nrounds = best, verbose = 0)
    return(list(model = fit, rounds = as.integer(best)))
  }
  seed <- if (!is.null(params$seed)) params$seed + b - 1L else sample.int(.Machine$integer.max, 1L)
  p <- .xgb_lgb_params(params, seed, gb$extra_trees)
  best <- nrounds
  if (!is.null(esr)) {
    if (is.null(dom)) stop("early_stopping_rounds needs the domains of the sample rows.", call. = FALSE)
    folds <- .xgb_domain_folds(dom, gb$cv_nfold)
    p_cv <- p; p_cv$metric <- "l2"
    cv <- lightgbm::lgb.cv(params = p_cv, data = .xgb_lgb_dataset(X, y, w, params), nrounds = nrounds,
                           folds = folds, early_stopping_rounds = esr, verbose = -1L)
    best <- cv$best_iter
    if (is.null(best) || length(best) == 0 || !is.finite(best) || best <= 0) best <- nrounds
    for (bst in cv$boosters) try(.xgb_lgb_free(bst$booster), silent = TRUE)
  }
  fit <- lightgbm::lgb.train(params = p, data = .xgb_lgb_dataset(X, y, w, params), nrounds = best, verbose = -1L)
  fit <- lightgbm::lgb.make_serializable(fit)
  list(model = fit, rounds = as.integer(best))
}

# Free a LightGBM booster's C++ memory now (lightgbm 4.6 has a public finalize(), 4.7 a private one).
.xgb_lgb_free <- function(b) {
  f <- tryCatch(b$finalize, error = function(e) NULL)
  if (!is.function(f)) f <- tryCatch(b$.__enclos_env__$private$finalize, error = function(e) NULL)
  if (is.function(f)) try(f(), silent = TRUE)
  invisible(NULL)
}

# Train the boosters of one fit. X a numeric matrix, y the (transformed) outcome, w the training weights,
# dom the domain of each row (needed for early_stopping_rounds). Returns the booster itself when the fit
# is the plain xgboost booster of earlier versions, otherwise an object of class povmap_gb that holds the
# n_bag boosters, whose predictions are averaged. With n_bag > 1 each run continues R's random-number
# stream (new seeds and, with early stopping, new folds), and the stream is then put back where it was
# after the first run, so that the draws which follow (smearing, bootstrap) are those of n_bag = 1.
.xgb_gb_train <- function(X, y, w, params, nrounds, gb = .xgb_gb_spec(), dom = NULL) {
  if (.xgb_gb_plain(gb)) {
    dtrain <- xgboost::xgb.DMatrix(data = X, label = y, weight = w)
    return(xgboost::xgb.train(data = dtrain, params = params, nrounds = nrounds, verbose = 0))
  }
  X <- as.matrix(X)
  storage.mode(X) <- "double"
  fits <- vector("list", gb$n_bag)
  rng_after_first <- NULL
  for (b in seq_len(gb$n_bag)) {
    fits[[b]] <- .xgb_gb_one(X, y, w, params, nrounds, gb, dom, b)
    if (b == 1L && gb$n_bag > 1L && exists(".Random.seed", envir = globalenv(), inherits = FALSE))
      rng_after_first <- get(".Random.seed", envir = globalenv())
  }
  if (!is.null(rng_after_first)) assign(".Random.seed", rng_after_first, envir = globalenv())
  structure(list(models = lapply(fits, `[[`, "model"), rounds = vapply(fits, `[[`, 0L, "rounds"),
                 engine = gb$engine, feature_names = colnames(X)),
            class = "povmap_gb")
}

# Predictions of a fit from .xgb_gb_train() for the rows of X, on the model (transformed) scale.
.xgb_gb_predict <- function(fit, X) {
  if (!inherits(fit, "povmap_gb")) return(stats::predict(fit, as.matrix(X)))
  X <- as.matrix(X)
  storage.mode(X) <- "double"
  pr <- lapply(fit$models, function(m) {
    if (inherits(m, "lgb.Booster")) {
      tryCatch(stats::predict(m, X), error = function(e) { lightgbm::lgb.restore_handle(m); stats::predict(m, X) })
    } else stats::predict(m, X)
  })
  Reduce(`+`, pr) / length(pr)
}

# The first booster of a fit, which xgb() returns as `model`.
.xgb_gb_first <- function(fit) if (inherits(fit, "povmap_gb")) fit$models[[1L]] else fit
