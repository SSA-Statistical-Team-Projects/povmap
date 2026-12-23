# Slow (over 10 seconds). Runs locally and in CI, skipped on CRAN.
testthat::skip_on_cran()
testthat::skip_if_not_installed("fastmegb")

# megb(bench_target_dist = "beta"): the replicate targets of bench_target = "truth" are beta draws with the group truth as
# mean and the target's standard error as standard deviation. With "normal" a target can fall outside (0, 1), and logit
# raking then replaces it by (n p + 2) / (n + 4), which for a poverty gap can exceed the gap itself.

z_grid <- stats::qnorm((seq_len(20000) - 0.5) / 20000)
beta_t <- function(m, se) {
  povmap:::.megb_beta_target(matrix(m, 1, length(z_grid), dimnames = list("A", NULL)), matrix(z_grid * se, 1), se)
}

test_that("the beta targets have the truth as mean and the target SE as standard deviation, near 0 and near 1", {
  for (p in list(c(0.03, 0.018), c(0.97, 0.018), c(0.005, 0.004), c(0.3, 0.05), c(0.5, 0.1))) {
    x <- as.numeric(beta_t(p[1], p[2]))
    expect_true(all(x > 1e-7 & x < 1 - 1e-7))
    expect_equal(mean(x), p[1], tolerance = 1e-3)
    expect_equal(sqrt(mean((x - p[1])^2)), p[2], tolerance = 1e-2)
  }
  # the two bounds are treated alike
  expect_equal(as.numeric(beta_t(0.03, 0.018)), 1 - rev(as.numeric(beta_t(0.97, 0.018))), tolerance = 1e-8)
})

test_that("far from the bounds the beta target is close to truth plus the normal draw; SE 0 gives the truth", {
  x <- as.numeric(beta_t(0.4, 0.01))
  expect_lt(max(abs(x - (0.4 + 0.01 * z_grid))[abs(z_grid) < 3]), 5e-4)
  expect_equal(unique(as.numeric(beta_t(0.4, 0))), 0.4)
})

test_that("a standard error too large for the distance to the bound is reduced, and the mean is kept", {
  x <- beta_t(0.01, 0.03)
  expect_true(all(attr(x, "reduced"))); expect_false(any(attr(x, "outside")))
  expect_equal(mean(x), 0.01, tolerance = 1e-3)
  expect_equal(sd(as.numeric(x)), 0.01, tolerance = 0.03)
  expect_false(any(attr(beta_t(0.03, 0.018), "reduced")))
})

test_that("a truth outside (0, 1) gives a target next to that bound", {
  lo <- beta_t(-0.01, 0.02); hi <- beta_t(1.02, 0.02)
  expect_true(all(attr(lo, "outside"))); expect_true(all(lo > 1e-7 & lo < 1e-4)); expect_true(all(hi < 1 - 1e-7 & hi > 1 - 1e-4))
})

test_that(".megb_resolve_target_dist: an explicit beta that cannot apply stops, a default beta falls back", {
  f <- povmap:::.megb_resolve_target_dist
  expect_identical(f("beta", TRUE, TRUE, c(0, 0.2, 1), 0.3), "beta")
  expect_identical(f("normal", TRUE, FALSE, c(0, 3)), "normal")
  expect_error(f("beta", TRUE, FALSE), "does not apply"); expect_identical(f("beta", FALSE, FALSE), "normal")
  expect_error(f("beta", TRUE, TRUE, c(0, 3)), "outside \\[0, 1\\]"); expect_identical(f("beta", FALSE, TRUE, c(0, 3)), "normal")
  expect_error(f("beta", TRUE, TRUE, 0.5, 1.2), "targets lie outside"); expect_identical(f("beta", FALSE, TRUE, 0.5, 1.2), "normal")
})

# A poverty-gap-like outcome: not binary, in [0, 1], with a small mean, so normal targets often fall below 0.
gap_run <- function(...) {
  d <- megb_bench_data()
  d$smp$gap <- pmax(0, d$smp$p - 0.6) / 4
  tgt <- tapply(d$smp$gap, d$smp$reg, mean)
  args <- list(fixed = gap ~ x1 + x2, smp_data = d$smp, pop_data = d$pop, pop_weights = "w", domains = "dom",
               transformation = "no", mse = TRUE, B = 60, bootstrap_refit = "lmm_only", na.rm = FALSE, seed = 5,
               gradient_params = list(eta = 0.3, max_depth = 2, subsample = 1, nrounds = 30), boot_truth = "area",
               benchmark = stats::setNames(as.numeric(tgt), names(tgt)), benchmark_type = "logit_raking", benchmark_level = "reg",
               benchmark_target_se = stats::setNames(0.6 * as.numeric(tgt), names(tgt)))
  extra <- list(...); args[names(extra)] <- extra
  suppressMessages(suppressWarnings(do.call(megb, args)))
}

test_that("megb: beta keeps the point estimate, avoids the boundary replacement and lowers the benchmarked MSE of a gap", {
  n <- gap_run(bench_target_dist = "normal"); b <- gap_run(bench_target_dist = "beta"); b2 <- gap_run()   # beta is the default
  expect_identical(b$ind, b2$ind); expect_identical(b$var_bench, b2$var_bench); expect_identical(b$CI, b2$CI)
  expect_null(n$bench_target_check); expect_null(n$bench_target_dist)
  expect_identical(b$ind, n$ind)
  ck <- b$bench_target_check
  expect_identical(ck$group, c("A", "B", "C")); expect_true(any(ck$normal_below_0 > 0)); expect_true(all(ck$normal_above_1 == 0))
  expect_identical(dim(b$benchmark_target_draws), c(60L, 3L)); expect_identical(b$bench_target_dist, "beta")
  expect_equal(ck$error_rmse, unname(sqrt(colMeans(b$benchmark_target_draws^2))))
  # with no boundary replacement available at all, the beta fit is the same: the rule never applied
  withr::with_options(list(povmap.bench_boundary_ac = FALSE), b0 <- gap_run(bench_target_dist = "beta"))
  expect_identical(b0$var_bench, b$var_bench)
  old <- gap_run(bench_target_dist = "normal", bench_boundary = "agresti_coull")   # normal targets do meet the old replacement
  expect_false(identical(withr::with_options(list(povmap.bench_boundary_ac = FALSE), gap_run(bench_target_dist = "normal", bench_boundary = "agresti_coull"))$var_bench, old$var_bench))
  expect_lt(mean(b$var_bench$Mean), mean(old$var_bench$Mean))
  expect_lt(mean(b$var_bench$Mean), mean(n$var_bench$Mean))
})

test_that("megb: an explicit beta stops where it does not apply", {
  expect_error(gap_run(bench_target_dist = "beta", bench_target = "fixed"), "does not apply")
  expect_error(megb_bench_run(megb_bench_cfgs$no_ratio, bench_target = "truth", benchmark_target_se = c(A = .1, B = .1, C = .1),
                              bench_target_dist = "beta"), "outside \\[0, 1\\]")
  expect_error(gap_run(bench_target_dist = "gamma"), "should be one of")
})

test_that("megb: the default beta falls back to normal draws where it does not apply", {
  f <- function(...) megb_bench_run(megb_bench_cfgs$no_ratio, bench_target = "truth", benchmark_target_se = c(A = .1, B = .1, C = .1), ...)
  a <- f(); n <- f(bench_target_dist = "normal")   # the outcome has values outside [0, 1]
  expect_null(a$bench_target_dist); expect_identical(a$var_bench, n$var_bench); expect_identical(a$CI, n$CI)
  x <- gap_run(bench_target = "fixed"); expect_null(x$bench_target_dist)
  expect_no_error(gap_run(mse = FALSE))
})
