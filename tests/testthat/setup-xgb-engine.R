# xgb() bags 5 boosters by default (n_bag, from povmap 1.0.8.9014). The tests use one xgboost booster, as
# before, so their fixtures are unchanged. test_xgb_engine.R tests the defaults, bagging and the LightGBM engine.
options(xgb.gbm_engine = "xgboost", xgb.n_bag = 1L)
