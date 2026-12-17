# Default uncertainty of megb() (17 Dec 2026): the bootstrap MSE, mean over replicates of (estimate - truth)^2,
# with the interval estimate +/- z sqrt(MSE). mse_type = "var", ci_type = "basic" is the earlier default.
# megb_recompute_uncertainty() turns a saved fit into the other measure without refitting.

testthat::skip_on_cran()
testthat::skip_if_not_installed("fastmegb")

.md_data <- function(D = 30, seed = 11) {
  set.seed(seed)
  N_d <- sample(c(1, 2, 3, 20), D, TRUE)
  pop <- data.frame(dom = factor(rep(sprintf("d%02d", seq_len(D)), N_d)))
  pop$ea <- sprintf("e%04d", seq_len(nrow(pop)))
  pop$x1 <- rnorm(nrow(pop)); pop$x2 <- runif(nrow(pop)); pop$w <- rpois(nrow(pop), 100) + 20
  pop$st <- ifelse(as.integer(pop$dom) <= D / 2, "A", "B")
  pop$y <- 0.3 + 0.1 * pop$x1 + rnorm(D, 0, 0.05)[as.integer(pop$dom)] + rnorm(nrow(pop), 0, 0.05)
  s <- unlist(lapply(split(seq_len(nrow(pop)), pop$dom)[1:22], function(i) i[seq_len(min(length(i), 4))]))
  smp <- pop[s, ]
  smp$s2 <- 0.01 / sample(8:15, nrow(smp), TRUE)
  smp$y <- smp$y + rnorm(nrow(smp), 0, sqrt(smp$s2)); smp$wt <- runif(nrow(smp), 0.5, 2)
  list(pop = pop, smp = smp)
}
.md_fit <- function(M, ...) suppressMessages(suppressWarnings(povmap::megb(
  fixed = y ~ x1 + x2, smp_data = M$smp, smp_weights = "wt",
  pop_data = M$pop[, c("dom", "ea", "x1", "x2", "w", "st")], pop_weights = "w", domains = "dom",
  mse = TRUE, seed = 5, cv_nfold = 5, tune = FALSE, B = 12, ea_noise_var = "s2", ea_id = "ea",
  gradient_params = list(eta = 0.3, max_depth = 2, subsample = 1, nrounds = 40), ...)))

test_that("the default is the bootstrap MSE with the normal interval, and var/basic is the earlier default", {
  M <- .md_data()
  fm <- .md_fit(M)
  fv <- .md_fit(M, mse_type = "var", ci_type = "basic")
  expect_identical(fm$mse_type, "mse"); expect_identical(fm$ci_type, "normal")
  expect_identical(fv$mse_type, "var"); expect_identical(fv$ci_type, "basic")
  # same point estimates and bootstrap, only the summary differs
  expect_identical(fm$ind, fv$ind); expect_identical(fm$boot_bias, fv$boot_bias)
  expect_identical(fm$boot_diag, fv$boot_diag)
  # MSE = (n - 1) / n * Var + Bias^2 per area, with n replicates
  bb <- fm$boot_bias[match(fm$var$Domain, fm$boot_bias$Domain), ]
  v <- fv$var$Mean[match(fm$var$Domain, fv$var$Domain)]
  n <- 12
  expect_equal(fm$var$Mean, (n - 1) / n * v + bb$Bias^2, tolerance = 1e-12)
  z <- qnorm(0.975)
  expect_equal(fm$CI$Lower, fm$ind$Mean - z * sqrt(fm$var$Mean))
  expect_equal(fm$CI$Upper, fm$ind$Mean + z * sqrt(fm$var$Mean))
  # mse with the basic interval keeps the basic interval of the var fit; var with the normal interval
  fmb <- .md_fit(M, ci_type = "basic"); expect_identical(fmb$CI, fv$CI); expect_identical(fmb$var, fm$var)
  fvn <- .md_fit(M, mse_type = "var"); expect_identical(fvn$var, fv$var)
  expect_equal(fvn$CI$Upper, fvn$ind$Mean + z * sqrt(fvn$var$Mean))
  expect_error(.md_fit(M, ci_type = "percentile"), "ci_type")
})

test_that("megb_recompute_uncertainty reproduces a fresh run, both ways, raw and benchmarked", {
  M <- .md_data()
  bse <- c(A = 0.01, B = 0.01)
  fm <- .md_fit(M, benchmark = "Mean", benchmark_level = "st", benchmark_target_se = bse)
  fv <- .md_fit(M, benchmark = "Mean", benchmark_level = "st", benchmark_target_se = bse, mse_type = "var", ci_type = "basic")
  expect_false(is.null(fm$var$Var_bench))
  r <- povmap::megb_recompute_uncertainty(fv)                   # old default fit -> new default
  expect_equal(r$var, fm$var, tolerance = 1e-10)
  expect_equal(r$CI, fm$CI, tolerance = 1e-10)
  expect_equal(r$var_bench, fm$var_bench, tolerance = 1e-10)
  expect_equal(r$CI_bench, fm$CI_bench, tolerance = 1e-10)
  expect_identical(r$ind, fv$ind); expect_true(r$recomputed)
  b <- povmap::megb_recompute_uncertainty(fm, mse_type = "var")  # and back
  expect_equal(b$var, fv$var, tolerance = 1e-10)
  # the basic interval cannot be rebuilt from an MSE fit, but is kept from a fit that has it
  expect_error(povmap::megb_recompute_uncertainty(fm, ci_type = "basic"), "quantiles")
  k <- povmap::megb_recompute_uncertainty(fv, ci_type = "basic"); expect_identical(k$CI, fv$CI)
  # a fit from before 17 Dec 2026 carries no mse_type field; its call decides
  old <- fv; old$mse_type <- NULL; old$ci_type <- NULL
  expect_equal(povmap::megb_recompute_uncertainty(old)$var, fm$var, tolerance = 1e-10)
  noba <- fv; noba$boot_bias <- NULL
  expect_error(povmap::megb_recompute_uncertainty(noba), "boot_bias")
})
