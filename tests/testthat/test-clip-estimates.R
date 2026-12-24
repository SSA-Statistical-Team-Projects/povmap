# clip (default "auto", 1.0.8.9035): megb() and xgb() clip the area estimates, their replicates and the interval bounds to
# the valid range of the mean of the outcome. Tested here:
#   1. the range rules of "auto", TRUE, FALSE and bounds, and the helpers;
#   2. megb: a bounded mean (a share near 0), a headcount (a 0/1 outcome), a non-negative outcome above 1 (a Theil
#      index) and an unbounded mean (an outcome with negative values), with the bootstrap and a benchmark;
#   3. clip = FALSE leaves the estimates unclipped, and an outcome without bounds gives the clip = FALSE output exactly;
#   4. a clip = TRUE or bounds passed with the old (unit-level) meaning gives a warning;
#   5. xgb: a bounded mean with the bootstrap.

test_that("the clip range follows the support of the outcome", {
  r <- povmap:::.resolve_clip_range
  expect_null(r(FALSE, 1:3)); expect_null(r(NULL, 1:3))
  expect_identical(r(TRUE, c(-5, 5)), c(0, 1))
  expect_identical(r("auto", c(0, 1, 1, 0)), c(0, 1))          # headcount
  expect_identical(r("auto", c(0.2, 0.35, 0.97)), c(0, 1))     # a share whose sample maximum is below 1
  expect_identical(r("auto", c(0, 0.4, 2.3)), c(0, Inf))       # Theil index, income
  expect_null(r("auto", c(-0.2, 0.4, 2.3)))                    # unbounded
  expect_identical(r("auto", c(NA, 0.5, Inf, 0.2)), c(0, 1))   # non-finite values are ignored
  expect_identical(r(c(0, Inf), c(0, 0.5)), c(0, Inf))         # overrides "auto" for a scaled income in [0, 1]
  expect_null(r(c(-Inf, Inf), 1:3))
  for (bad in list("a", c("auto", "auto"), 1, c(1, 0), c(0, NA), NA))
    expect_error(r(bad, 1:3), "clip must be")
  expect_identical(povmap:::.clip_values(matrix(c(-1, 0.5, 2, NA), 2), c(0, 1)), matrix(c(0, 0.5, 1, NA), 2))
  expect_identical(povmap:::.clip_count(c(-1, 0.5, 2, NA, 3), c(0, 1)), c(below = 1L, above = 2L))
  expect_identical(formals(povmap::megb)$clip, "auto")
  expect_identical(formals(povmap::xgb)$clip, "auto")
})

clip_data <- function(seed, outcome = c("share", "headcount", "theil", "unbounded")) {
  outcome <- match.arg(outcome)
  set.seed(seed)
  D <- 40; n_pop <- 50; n_smp <- if (outcome == "headcount") 10 else 6
  pop <- data.frame(dom = factor(rep(sprintf("d%02d", 1:D), each = n_pop)),
                    st = rep(rep(c("A", "B"), each = D / 2), each = n_pop), x1 = rnorm(D * n_pop), x2 = runif(D * n_pop))
  u <- as.integer(pop$dom)
  pop$y <- switch(outcome,
    share     = pmin(pmax(0.01 + 0.04 * pop$x1 + rnorm(D, 0, 0.06)[u] + rnorm(nrow(pop), 0, 0.05), 0), 1),
    headcount = rbinom(nrow(pop), 1, plogis(-4 + 1.5 * pop$x1 + rnorm(D, 0, 1.2)[u])),
    theil     = pmax(0.4 + 0.8 * pop$x1 + rnorm(D, 0, 0.8)[u] + rnorm(nrow(pop), 0, 0.5), 0),
    unbounded = 0.01 + 0.04 * pop$x1 + rnorm(D, 0, 0.06)[u] + rnorm(nrow(pop), 0, 0.05))
  pop$pw <- 1
  smp <- do.call(rbind, lapply(split(pop, pop$dom)[1:30], function(d) d[sample(nrow(d), n_smp), ]))
  smp$w <- 1
  list(pop = pop[, c("dom", "st", "x1", "x2", "pw")], smp = smp)
}

clip_fit <- function(d, ..., mse = FALSE, quiet = TRUE) (if (quiet) suppressWarnings else identity)(povmap::megb(
  fixed = y ~ x1 + x2, smp_data = d$smp, smp_weights = "w", pop_data = d$pop, pop_weights = "pw", domains = "dom",
  mse = mse, B = 8, seed = 3, gradient_params = list(eta = 0.3, max_depth = 2, nrounds = 30, nthread = 1),
  tune = FALSE, em_maxit = 3, cv_nfold = 4, n_bag = 1L, bootstrap_cores = 1, boot_truth = "area", ...))

test_that("megb clips a bounded mean, its benchmark, replicates and interval, and reports it", {
  skip_on_cran(); skip_if_not_installed("fastmegb")
  d <- clip_data(8, "share")
  bm <- list(benchmark = "raw", benchmark_level = "st", bench_target = "fixed")
  m0 <- suppressMessages(do.call(clip_fit, c(list(d, clip = FALSE, mse = TRUE), bm)))
  expect_gt(sum(m0$ind$Mean < 0), 0)
  expect_null(m0[["clip"]])
  expect_message(m1 <- do.call(clip_fit, c(list(d, mse = TRUE), bm)), "area estimates clipped to \\[0, 1\\]")
  expect_identical(m1$clip$bounds, c(0, 1))
  expect_identical(m1$ind$Mean, pmin(pmax(m0$ind$Mean, 0), 1))           # clipping after the back-transformation
  expect_identical(m1$ind$Mean_bench, pmin(pmax(m0$ind$Mean_bench, 0), 1)) # and after the benchmark of the unclipped values
  a <- m1$clip$areas
  expect_identical(a$n_areas[a$estimate == "Mean" & a$bound == "lower"], sum(m0$ind$Mean < 0))
  expect_identical(a$n_areas[a$estimate == "Mean_bench" & a$bound == "lower"], sum(m0$ind$Mean_bench < 0))
  ci <- unlist(m1$CI[, c("Lower", "Upper", "Lower_bench", "Upper_bench")])
  expect_true(all(ci >= 0 & ci <= 1))
  # CI_bench, returned on its own, holds the same clipped bounds as CI's benchmarked columns (unclipped until 1.0.8.9040)
  expect_gt(sum(m0$CI_bench$Lower < 0), 0)
  k <- match(m1$CI$Domain, m1$CI_bench$Domain)
  expect_identical(m1$CI_bench$Lower[k], m1$CI$Lower_bench)
  expect_identical(m1$CI_bench$Upper[k], m1$CI$Upper_bench)
  expect_identical(m1$ind_bench$Mean, m1$ind$Mean_bench[match(m1$ind_bench$Domain, m1$ind$Domain)])
  # megb_recompute_uncertainty() clips the bounds it rebuilds with the fit's range
  rc <- povmap::megb_recompute_uncertainty(m1, mse_type = "var", ci_type = "normal")
  rb <- unlist(c(rc$CI[, c("Lower", "Upper", "Lower_bench", "Upper_bench")], rc$CI_bench[, c("Lower", "Upper")]))
  expect_true(all(rb >= 0 & rb <= 1))
  r0 <- povmap::megb_recompute_uncertainty(m0, mse_type = "var", ci_type = "normal")
  expect_gt(sum(r0$CI$Lower < 0), 0)
  # the replicates are clipped, the truth is not
  r <- m1$clip$replicates
  expect_true(all(c("tau_b_orig", "tau_b_bench", "tau_star_orig_unb (not clipped)") %in% r$matrix))
  expect_gt(r$below[r$matrix == "tau_b_orig"], 0)
  expect_true(all(is.finite(m1$var$Mean)) && all(m1$var$Mean >= 0))
  # the MSE differs from the unclipped one only through the clipped replicates and estimates
  expect_false(identical(m1$var$Mean, m0$var$Mean))
  # the benchmark gap: the groups' weighted means move off the target by at most the clipped amounts
  g <- m1$clip$bench_gap
  expect_identical(sort(g$st), c("A", "B"))
  expect_true(all(g$gap >= 0))    # only estimates below 0 were raised
  wm <- tapply(m0$ind$Mean_bench, d$pop$st[match(m0$ind$Domain, d$pop$dom)], mean)
  expect_equal(g$Mean_bench_before_clip, as.numeric(wm[g$st]))
})

test_that("the crossfit table of predict_sampled = \"crossfit\" is clipped as the estimates are", {
  skip_on_cran(); skip_if_not_installed("fastmegb")
  d <- clip_data(8, "share")
  m <- suppressMessages(clip_fit(d, predict_sampled = "crossfit"))
  cf <- m$crossfit$ind
  expect_identical(cf$Mean, m$ind$Mean[match(cf$Domain, m$ind$Domain)])
  v <- unlist(cf[, intersect(c("Mean", "Mean_full", "Mean_crossfit", "Mean_foldmean"), names(cf))])
  expect_true(all(v[!is.na(v)] >= 0 & v[!is.na(v)] <= 1))
})

test_that("megb clips a headcount to [0, 1] and a Theil index at 0 only", {
  skip_on_cran(); skip_if_not_installed("fastmegb")
  # headcount: a 0/1 outcome
  dh <- clip_data(5, "headcount")
  dh$smp$y <- as.numeric(dh$smp$y)
  h0 <- suppressMessages(clip_fit(dh, clip = FALSE)); h1 <- suppressMessages(clip_fit(dh))
  expect_identical(h1$clip$bounds, c(0, 1))
  expect_identical(h1$ind$Mean, pmin(pmax(h0$ind$Mean, 0), 1))
  expect_true(all(h1$ind$Mean >= 0 & h1$ind$Mean <= 1))
  # Theil index: non-negative, above 1 in places
  dt <- clip_data(3, "theil")
  expect_gt(max(dt$smp$y), 1)
  t0 <- suppressMessages(clip_fit(dt, clip = FALSE, mse = TRUE)); t1 <- suppressMessages(clip_fit(dt, mse = TRUE))
  expect_identical(t1$clip$bounds, c(0, Inf))
  expect_gt(sum(t0$ind$Mean < 0), 0)
  expect_identical(t1$ind$Mean, pmax(t0$ind$Mean, 0))
  expect_identical(t1$clip$areas$n_areas[t1$clip$areas$bound == "upper"], 0L)
  expect_true(all(t1$CI$Lower >= 0))
  expect_true(all(is.finite(t1$CI$Upper)))
  expect_true(any(t1$CI$Upper > 1))
})

test_that("an unbounded mean is not clipped, and gives the clip = FALSE output exactly", {
  skip_on_cran(); skip_if_not_installed("fastmegb")
  d <- clip_data(8, "unbounded")
  expect_lt(min(d$smp$y), 0)
  m0 <- suppressMessages(clip_fit(d, clip = FALSE, mse = TRUE)); m1 <- suppressMessages(clip_fit(d, mse = TRUE))
  expect_null(m1[["clip"]])
  for (el in c("ind", "var", "CI", "boot_bias")) expect_identical(m1[[el]], m0[[el]])
})

test_that("clip = TRUE or bounds with the old meaning give a warning, and clip_units keeps the unit clip", {
  skip_on_cran(); skip_if_not_installed("fastmegb")
  d <- clip_data(8, "share")
  expect_warning(suppressMessages(clip_fit(d, clip = TRUE, quiet = FALSE)), "clip_units = TRUE", all = FALSE)
  expect_warning(suppressMessages(clip_fit(d, clip = c(0, 1), quiet = FALSE)), "clip_units = c\\(0, 1\\)", all = FALSE)
  expect_error(clip_fit(d, clip = "yes"), "clip must be")
  w <- character(0)
  withCallingHandlers(suppressMessages(povmap::megb(
    fixed = y ~ x1 + x2, smp_data = d$smp, smp_weights = "w", pop_data = d$pop, pop_weights = "pw", domains = "dom",
    mse = FALSE, seed = 3, gradient_params = list(eta = 0.3, max_depth = 2, nrounds = 30, nthread = 1),
    tune = FALSE, em_maxit = 3, cv_nfold = 4, n_bag = 1L, clip = FALSE)),
    warning = function(cnd) { w <<- c(w, conditionMessage(cnd)); invokeRestart("muffleWarning") })
  expect_false(any(grepl("clip_units", w)))
  u <- suppressMessages(clip_fit(d, clip_units = TRUE, clip = FALSE))
  expect_identical(u$clip_units, c(0, 1))
  expect_gt(sum(u$n_clipped), 0)
})

test_that("xgb clips a bounded mean, its replicates and interval", {
  skip_on_cran()
  set.seed(41)
  nd <- 24; ns <- 8
  pop <- expand.grid(sa = seq_len(ns), dom = seq_len(nd))
  pop$sub <- sprintf("%02d_%02d", pop$dom, pop$sa)
  pop$x1 <- rnorm(nrow(pop)); pop$x2 <- runif(nrow(pop))
  pop$npop <- round(runif(nrow(pop), 50, 500))
  pop$p <- plogis(-3.5 + 1.2 * pop$x1 + rnorm(nd, 0, 0.8)[pop$dom])
  pop$dom <- sprintf("%02d", pop$dom)
  smp <- do.call(rbind, lapply(sample(unique(pop$dom), 16), function(d) pop[pop$dom == d, ][sample(ns, 4), ]))
  smp$y <- rbinom(nrow(smp), 25, smp$p) / 25
  smp$wt <- 100
  fit <- function(...) suppressWarnings(povmap::xgb(
    fixed = y ~ x1 + x2, smp_data = smp, smp_weights = "wt", pop_data = pop[, c("sub", "dom", "x1", "x2", "npop")],
    pop_weights = "npop", domains = "dom", sub_domains = "sub", transformation = "no", bootstrap = TRUE,
    bootstrap_method = "povmap", B = 30, L = 5, cpus = 1, seed = 3, nrounds = 20, eta = 0.3, max_depth = 2,
    colsample_bylevel = 1, colsample_bynode = 1, subsample = 1, n_bag = 1L, ...))
  x0 <- suppressMessages(fit(clip = FALSE)); x1 <- suppressMessages(fit())
  expect_null(x0[["clip"]])
  expect_identical(x1$clip$bounds, c(0, 1))
  expect_identical(x1$ind$Mean, pmin(pmax(x0$ind$Mean, 0), 1))
  expect_true(all(unlist(x1$CI[, c("Lower", "Upper")]) >= 0))
  expect_true(all(unlist(x1$CI[, c("Lower", "Upper")]) <= 1))
  expect_identical(x1$clip$replicates$matrix, "estimate")
  expect_gt(sum(x0$CI$Lower < 0), 0)    # the unclipped bootstrap did leave [0, 1]
})
