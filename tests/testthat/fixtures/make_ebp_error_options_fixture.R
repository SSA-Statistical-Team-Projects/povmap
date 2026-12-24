# Builds ebp_gls_defaults_d93a146.rds: ebp() with weights_type = "gls" on synthetic data, run on commit d93a146,
# before the error options were added. test_ebp_error_options.R checks that the defaults still reproduce it.
# Run from the package root with the d93a146 sources loaded (devtools::load_all() on that commit).
source(file.path("tests", "testthat", "helper-ebp-error-options.R"))
dat <- ebp_opts_data()
r <- ebp_opts_run(dat, MSE = TRUE, B = 5)
saveRDS(list(ind = r$ind, MSE = r$MSE),
        file.path("tests", "testthat", "fixtures", "ebp_gls_defaults_d93a146.rds"), version = 2)
