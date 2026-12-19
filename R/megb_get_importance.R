# Internal: compute feature importance for a fitted GB model
#' @importFrom xgboost xgb.importance

get_feature_importance <- function(engine, model, features_train = NULL,
                                    train_pool = NULL) {
  switch(
    engine,
    "xgboost"  = tryCatch(xgboost::xgb.importance(model = model),
                          error = function(e) .xgb_importance_one_feature(model, e)),
    "lightgbm" = {
      if (!requireNamespace("lightgbm", quietly = TRUE))
        return(data.frame(Feature = character(0), Importance = numeric(0)))
      # A booster restored from disk or sent to a worker needs its model rebuilt.
      tryCatch(lightgbm::lgb.importance(model, percentage = TRUE), error = function(e) {
        lightgbm::lgb.restore_handle(model)
        lightgbm::lgb.importance(model, percentage = TRUE)
      })
    },
    "catboost" = {
      if (!.has_catboost())
        return(data.frame(Feature = character(0), Importance = numeric(0)))
      imp <- .catboost_fun("catboost.get_feature_importance")(
        model = model, pool = train_pool, type = "FeatureImportance"
      )
      data.frame(Feature = colnames(features_train), Importance = imp)
    },
    stop("Engine not supported.")
  )
}

# xgboost 3.x fails in xgb.importance() on a booster with a single feature (its JSON
# model stores the one feature name as a string, not an array). With one feature, all
# the gain, cover and splits belong to it, so the table is built directly. Any other
# error is passed on.
.xgb_importance_one_feature <- function(model, e) {
  fn <- tryCatch(stats::variable.names(model), error = function(e2) NULL)
  if (is.null(fn)) fn <- model$feature_names
  if (length(fn) != 1L) stop(e)
  data.table::data.table(Feature = fn, Gain = 1, Cover = 1, Frequency = 1)
}
