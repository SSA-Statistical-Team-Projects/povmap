# Internal: compute feature importance for a fitted GB model
#' @importFrom xgboost xgb.importance

get_feature_importance <- function(engine, model, features_train = NULL,
                                    train_pool = NULL) {
  switch(
    engine,
    "xgboost"  = xgboost::xgb.importance(model = model),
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
