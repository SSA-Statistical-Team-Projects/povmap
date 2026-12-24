# megb() tunes the xgboost parameters by default (about 120 extra fits). The tests
# turn it off, apart from the tuning tests, which set tune = TRUE themselves.
options(megb.tune = FALSE)
# megb() bags 5 runs of the EM by default (n_bag). The tests use one run, as before,
# so their fixtures and timings are unchanged. test-megb-bag.R tests n_bag > 1.
options(megb.n_bag = 1L)
# megb() fits LightGBM with random split thresholds by default (gbm_engine). The
# tests use xgboost, as before, so their fixtures are unchanged.
# test-megb-lightgbm.R tests the LightGBM engine.
options(megb.gbm_engine = "xgboost")
