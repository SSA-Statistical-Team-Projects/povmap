# Uncertainty of megb() (17 Dec 2026): the default is the bootstrap MSE, mean over replicates of (estimate - truth)^2,
# with the interval estimate +/- z sqrt(MSE). mse_type = "var" gives the variance of the bootstrap errors with the
# basic bootstrap interval, the earlier default. ci_type = "normal" with the variance is an option.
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

test_that("the default is the MSE with the normal interval; the variance pairs with the basic interval", {
  M <- .md_data()
  fv <- .md_fit(M, mse_type = "var")
  fm <- .md_fit(M)
  fvn <- .md_fit(M, mse_type = "var", ci_type = "normal")
  expect_identical(fv$mse_type, "var"); expect_identical(fv$ci_type, "basic")
  expect_identical(fm$mse_type, "mse"); expect_identical(fm$ci_type, "normal")
  # same point estimates and bootstrap, only the summary differs
  expect_identical(fv$ind, fm$ind); expect_identical(fv$ind, fvn$ind); expect_identical(fm$boot_bias, fv$boot_bias)
  expect_identical(fm$boot_diag, fv$boot_diag); expect_identical(fvn$var, fv$var)
  # MSE = (n - 1) / n * Var + Bias^2 per area, with n replicates
  bb <- fm$boot_bias[match(fm$var$Domain, fm$boot_bias$Domain), ]
  v <- fv$var$Mean[match(fm$var$Domain, fv$var$Domain)]
  n <- 12
  expect_equal(fm$var$Mean, (n - 1) / n * v + bb$Bias^2, tolerance = 1e-12)
  z <- qnorm(0.975)
  expect_equal(fm$CI$Lower, fm$ind$Mean - z * sqrt(fm$var$Mean))
  expect_equal(fvn$CI$Upper, fvn$ind$Mean + z * sqrt(fvn$var$Mean))
  # the basic interval does not depend on the measure
  fmb <- .md_fit(M, ci_type = "basic"); expect_identical(fmb$CI, fv$CI); expect_identical(fmb$var, fm$var)
  expect_error(.md_fit(M, ci_type = "percentile"), "ci_type")
})

test_that("megb_recompute_uncertainty reproduces a fresh run, both ways, raw and benchmarked", {
  M <- .md_data()
  bse <- c(A = 0.01, B = 0.01)
  fb <- function(...) .md_fit(M, benchmark = "Mean", benchmark_level = "st", benchmark_target_se = bse, ...)
  fv <- fb(mse_type = "var"); fm <- fb(); fvn <- fb(mse_type = "var", ci_type = "normal")
  expect_false(is.null(fm$var$Var_bench))
  same <- function(r, f) {
    expect_equal(r$var, f$var, tolerance = 1e-10); expect_equal(r$CI, f$CI, tolerance = 1e-10)
    expect_equal(r$var_bench, f$var_bench, tolerance = 1e-10); expect_equal(r$CI_bench, f$CI_bench, tolerance = 1e-10)
  }
  r <- povmap::megb_recompute_uncertainty(fv, mse_type = "mse")   # earlier default fit -> the current default
  same(r, fm); expect_identical(r$ind, fv$ind); expect_true(r$recomputed); expect_identical(r$ci_type, "normal")
  same(povmap::megb_recompute_uncertainty(fv, ci_type = "normal"), fvn)
  same(povmap::megb_recompute_uncertainty(fm, mse_type = "var"), fvn)   # an MSE fit has no basic interval
  # the basic interval cannot be rebuilt from a normal-interval fit, but is kept from a fit that has it
  expect_error(povmap::megb_recompute_uncertainty(fm, ci_type = "basic"), "quantiles")
  k <- povmap::megb_recompute_uncertainty(fv); expect_identical(k$CI, fv$CI); expect_identical(k$var, fv$var)
  # a fit from before 17 Dec 2026 carries no mse_type field; its call decides
  old <- fv; old$mse_type <- NULL; old$ci_type <- NULL
  same(povmap::megb_recompute_uncertainty(old, mse_type = "mse"), fm)
  noba <- fv; noba$boot_bias <- NULL
  expect_error(povmap::megb_recompute_uncertainty(noba, mse_type = "mse"), "boot_bias")
})

test_that("megb_uncertainty_from_replicates gives megb()'s numbers from the replicate matrices", {
  M <- .md_data()
  rec <- new.env()
  orig <- utils::getFromNamespace("mse_megb", "povmap")
  keep <- function(...) { r <- orig(...); assign("r", r, envir = rec); r }
  testthat::local_mocked_bindings(mse_megb = keep, .package = "povmap")
  fm <- .md_fit(M); fv <- .md_fit(M, mse_type = "var")
  r <- rec$r
  rownames(r$tau_b_orig) <- rownames(r$tau_star_orig_unb) <- as.character(r$domains)
  a <- povmap::megb_uncertainty_from_replicates(fm$ind[, c("Domain", "Mean")], r$tau_b_orig, r$tau_star_orig_unb)
  expect_equal(a$MSE, fm$var$Mean[match(a$Domain, fm$var$Domain)], tolerance = 1e-12)
  expect_equal(a$Lower, fm$CI$Lower[match(a$Domain, fm$CI$Domain)], tolerance = 1e-12)
  expect_equal(a$Bias, fm$boot_bias$Bias[match(a$Domain, fm$boot_bias$Domain)], tolerance = 1e-12)
  b <- povmap::megb_uncertainty_from_replicates(fv$ind[, c("Domain", "Mean")], r$tau_b_orig, r$tau_star_orig_unb, mse_type = "var")
  expect_equal(b$Var, fv$var$Mean[match(b$Domain, fv$var$Domain)], tolerance = 1e-12)
  expect_equal(b$Upper, fv$CI$Upper[match(b$Domain, fv$CI$Domain)], tolerance = 1e-12)
  expect_error(povmap::megb_uncertainty_from_replicates(fm$ind[, c("Domain", "Mean")], r$tau_b_orig, r$tau_star_orig_unb[, -1]), "dimensions")
})
