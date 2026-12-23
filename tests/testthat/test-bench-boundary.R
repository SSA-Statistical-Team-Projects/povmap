testthat::skip_on_cran()

# bench_boundary: what logit raking does with a benchmark target of exactly 0 or 1. "agresti_coull" (the old default) rakes to
# (n p + 2) / (n + 4), "model" to (n p + 4 m) / (n + 4) with m the group's own mean before benchmarking, "estimated" to
# (n p + k m) / (n + k) with an estimated weight k (default).

bd <- function(target, est = c(0.01, 0.03, 0.02, 0.4, 0.6), boundary = NULL, w = c(1, 3, 2, 1, 1), cache = NULL) {
  dom <- paste0("d", 1:5); reg <- c("A", "A", "A", "B", "B")
  fwk <- list(domains = "dom", pop_weights = "w", smp_weights = "sw", pop_data = data.frame(dom, reg, w),
              smp_data = data.frame(dom = rep(dom, 4), reg = rep(reg, 4), sw = 1, y = 0.5))
  args <- list(list(ind = data.frame(Domain = dom, Mean = est)), fwk, y ~ x, target, "logit_raking", "reg", .cache = cache)
  if (!is.null(boundary)) args$boundary <- boundary
  do.call(povmap:::benchmark_xgb_level, args)$Mean_bench
}
wm <- function(x) stats::weighted.mean(x[1:3], c(1, 3, 2))

test_that("the model rule rakes to the target pooled with the group's own mean, at 0 and at 1; n = 12 rows", {
  m <- wm(c(0.01, 0.03, 0.02))
  expect_equal(wm(bd(c(A = 0, B = 0.5), boundary = "model")), 4 * m / 16, tolerance = 1e-7)
  expect_equal(wm(bd(c(A = 0, B = 0.5))), 2 / 16, tolerance = 1e-7)
  hi <- 1 - c(0.01, 0.03, 0.02, 0.4, 0.6)
  expect_equal(bd(c(A = 1, B = 0.5), est = hi, boundary = "model"), 1 - bd(c(A = 0, B = 0.5), boundary = "model"), tolerance = 1e-7)
})

test_that("targets inside (0, 1) and the default are not affected", {
  expect_identical(bd(c(A = 0.02, B = 0.5), boundary = "model"), bd(c(A = 0.02, B = 0.5)))
  expect_identical(bd(c(A = 0, B = 0.5), boundary = "agresti_coull"), bd(c(A = 0, B = 0.5)))
})

test_that("the option povmap.bench_boundary_ac: a vector of n is used, FALSE does not switch the model rule off", {
  x <- bd(c(A = 0, B = 0.5), boundary = "model")
  withr::with_options(list(povmap.bench_boundary_ac = FALSE), expect_identical(bd(c(A = 0, B = 0.5), boundary = "model"), x))
  withr::with_options(list(povmap.bench_boundary_ac = c(A = 36)),
    expect_equal(wm(bd(c(A = 0, B = 0.5), boundary = "model")), 4 * wm(c(0.01, 0.03, 0.02)) / 40, tolerance = 1e-7))
})

test_that("megb: only the groups on the boundary change, and the table reports them", {
  skip_if_not_installed("fastmegb")
  cfg <- list(f = p ~ x1 + x2, tr = "no", bt = "logit_raking"); tg <- c(A = 0, B = 0.45, C = 0.5); se <- c(A = 0.02, B = 0.03, C = 0.03)
  run <- function(...) megb_bench_run(cfg, benchmark = tg, bench_target = "truth", benchmark_target_se = se, bench_target_dist = "beta", ...)
  d <- run(bench_boundary = "agresti_coull"); m <- run(bench_boundary = "model"); e <- run(); e2 <- run(bench_boundary = "estimated")
  expect_identical(e$ind, e2$ind); expect_identical(e$CI, e2$CI); expect_identical(e$bench_boundary, "estimated")   # the default
  expect_null(d$bench_boundary_targets); expect_null(d$bench_boundary)
  # not reported where the rule plays no part
  expect_null(megb_bench_run(list(f = p ~ x1 + x2, tr = "no", bt = "ratio"), benchmark = c(A = .4, B = .45, C = .5))$bench_boundary)
  p <- megb_bench_data()$pop; g <- p$reg[match(as.character(m$ind$Domain), as.character(p$dom))]
  expect_identical(m$ind$Mean_bench[g != "A"], d$ind$Mean_bench[g != "A"])
  expect_identical(m$ind$Mean, d$ind$Mean); expect_identical(m$var_bench, d$var_bench)   # beta replicates never reach a bound
  tb <- m$bench_boundary_targets
  expect_identical(tb$group, "A"); expect_identical(tb$target, 0); expect_equal(tb$target_used, 4 * tb$model_mean / (tb$n + 4))
  w <- tapply(p$w, as.character(p$dom), sum)[as.character(m$ind$Domain)]
  expect_equal(stats::weighted.mean(m$ind$Mean_bench[g == "A"], w[g == "A"]), tb$target_used, tolerance = 1e-6)
  expect_null(megb_bench_run(cfg, benchmark = c(A = .4, B = .45, C = .5), bench_boundary = "model")$bench_boundary_targets)
})

test_that("xgb: the model rule reaches the point estimate and the table", {
  d <- megb_bench_data(); p <- d$pop; d$smp$cell <- paste0("s", seq_len(nrow(d$smp))); d$pop$cell <- paste0("p", seq_len(nrow(d$pop))); d$pop$cell[seq_len(nrow(d$smp))] <- d$smp$cell
  f <- function(...) suppressWarnings(suppressMessages(xgb(p ~ x1 + x2, smp_data = d$smp, pop_data = d$pop, domains = "dom", sub_domains = "cell",
         pop_weights = "w", transformation = "no", bootstrap = FALSE, benchmark = c(A = 0, B = 0.45, C = 0.5), benchmark_type = "logit_raking", benchmark_level = "reg", ...)))
  a <- f(bench_boundary = "agresti_coull"); b <- f(bench_boundary = "model")
  expect_null(a$bench_boundary_targets); expect_identical(f()$ind, f(bench_boundary = "estimated")$ind); expect_identical(f()$bench_boundary, "estimated")
  expect_identical(b$bench_boundary_targets$group, "A")
  g <- p$reg[match(as.character(b$ind$Domain), as.character(p$dom))]
  expect_equal(b$ind$Mean_bench[g != "A"], a$ind$Mean_bench[g != "A"]); expect_lt(max(b$ind$Mean_bench[g == "A"]), min(1, max(a$ind$Mean_bench[g == "A"])))
})

# The rule as tested outside the package (boundary_weight.R), written from the definitions
k_ref <- function(t, m, n, phi, rho0 = 0.05, S0 = 10) {
  q <- m * (1 - m); raw <- max(0, sum((t - m)^2 - phi * q / n) / sum(q)); phi / ((length(t) * raw + S0 * rho0) / (length(t) + S0))
}

test_that("the estimated weight: phi, rho and k from all groups, at 0 and at 1", {
  y <- c(0, 0.2, 0.4, 0, 0, 0, 1, 0.5); w <- c(1, 2, 1, 1, 3, 1, 1, 1); g <- c("a", "a", "a", "b", "b", "b", "c", "c")
  v <- function(i) { p <- sum(w[i] * y[i]) / sum(w[i]); n <- sum(w[i])^2 / sum(w[i]^2); c(sum(w[i] * (y[i] - p)^2) / sum(w[i]) * n / (n - 1), p * (1 - p)) }
  s <- v(1:3) + v(4:6) + v(7:8)
  expect_equal(povmap:::.bench_boundary_phi(y, w, g), s[1] / s[2])
  expect_equal(povmap:::.bench_boundary_phi(c(0, 1, 0, 1), NULL, c(1, 1, 2, 2)), 1)   # 0/1 rows, at most 1
  expect_equal(povmap:::.bench_boundary_phi(c(0, 0, 1), NULL, c("a", "a", "b")), 1)   # nothing to learn from
  t <- c(0, 0.3, 1, 0.6); m <- c(0.05, 0.5, 0.9, 0.4); n <- c(10, 20, 30, 15)
  r <- povmap:::.bench_boundary_weight(t, m, n, 0.4)
  expect_gt(r$rho_raw, 0); expect_equal(r$k, k_ref(t, m, n, 0.4))
  expect_equal(povmap:::.bench_boundary_weight(c(t, NA, 0), c(m, .1, .1), c(n, 5, NA), 0.4), r)   # no target, no sample rows
  expect_equal(povmap:::.bench_boundary_weight(m, m, n, 1)$k, (4 + 10) / (10 * 0.05))             # perfect fit: rho_raw = 0
  expect_equal(povmap:::.bench_boundary_weight(1 - t, 1 - m, n, 0.4), r)
})

test_that("the estimated rule rakes to (n p + k m) / (n + k) and leaves other groups alone", {
  # y is constant at 0.5 in both groups, so phi falls back to 1; n = 12 (A) and 8 (B)
  m <- c(wm(c(0.01, 0.03, 0.02)), 0.5); k <- k_ref(c(0, 0.7), m, c(12, 8), 1); cache <- list2env(list(record_boundary = TRUE))
  x <- bd(c(A = 0, B = 0.7), boundary = "estimated", cache = cache)
  expect_equal(wm(x), k * m[1] / (12 + k), tolerance = 1e-7)
  expect_identical(x[4:5], bd(c(A = 0, B = 0.7))[4:5])
  expect_equal(cache$boundary$model_weight, k); expect_equal(cache$boundary$target_used, k * m[1] / (12 + k))
  hi <- 1 - c(0.01, 0.03, 0.02, 0.4, 0.6)
  expect_equal(bd(c(A = 1, B = 0.3), est = hi, boundary = "estimated"), 1 - x, tolerance = 1e-7)
  expect_identical(bd(c(A = 0.02, B = 0.5), boundary = "estimated"), bd(c(A = 0.02, B = 0.5)))
  withr::with_options(list(povmap.bench_boundary_ac = FALSE), expect_identical(bd(c(A = 0, B = 0.7), boundary = "estimated"), x))
})

test_that("megb and xgb: the estimated rule reaches the estimate, the table and the replicates, on the outcome's scale", {
  skip_if_not_installed("fastmegb")
  d <- megb_bench_data(); p <- d$pop; tg <- c(A = 0, B = 0.45, C = 0.5)
  n <- as.numeric(table(d$smp$reg)[names(tg)]); phi <- povmap:::.bench_boundary_phi(d$smp$p, NULL, d$smp$reg)
  w <- tapply(p$w, as.character(p$dom), sum); reg <- p$reg[match(names(w), as.character(p$dom))]
  check <- function(ind, tb) {
    ww <- w[as.character(ind$Domain)]; g <- reg[match(as.character(ind$Domain), names(w))]
    m <- vapply(names(tg), function(r) stats::weighted.mean(pmin(pmax(ind$Mean[g == r], 1e-7), 1 - 1e-7), ww[g == r]), 1)
    expect_identical(tb$group, "A"); expect_equal(tb$phi, phi); expect_equal(tb$model_weight, k_ref(tg, m, n, phi), tolerance = 1e-6)
    expect_equal(tb$target_used, tb$model_weight * tb$model_mean / (tb$n + tb$model_weight))
    expect_equal(stats::weighted.mean(ind$Mean_bench[g == "A"], ww[g == "A"]), tb$target_used, tolerance = 1e-6)
  }
  for (tr in c("no", "arcsin")) {
    f <- function(...) megb_bench_run(list(f = p ~ x1 + x2, tr = tr, bt = "logit_raking"), benchmark = tg, bench_target = "truth",
                                      benchmark_target_se = c(A = 0.02, B = 0.03, C = 0.03), ...)
    e <- f(bench_boundary = "estimated"); expect_identical(e$bench_boundary, "estimated"); check(e$ind, e$bench_boundary_targets)
    expect_identical(e$var_bench, f()$var_bench)   # beta replicates never reach a bound
  }
  f <- function(...) megb_bench_run(list(f = p ~ x1 + x2, tr = "no", bt = "logit_raking"), benchmark = tg, bench_target = "truth",
                                    benchmark_target_se = c(A = 0.3, B = 0.3, C = 0.3), bench_target_dist = "normal", ...)
  a <- f(); b <- f(bench_boundary = "agresti_coull")
  expect_false(identical(a$var_bench, b$var_bench))   # normal ones do
  d$smp$cell <- paste0("s", seq_len(nrow(d$smp))); d$pop$cell <- paste0("p", seq_len(nrow(d$pop))); d$pop$cell[seq_len(nrow(d$smp))] <- d$smp$cell
  x <- suppressWarnings(suppressMessages(xgb(p ~ x1 + x2, smp_data = d$smp, pop_data = d$pop, domains = "dom", sub_domains = "cell",
         pop_weights = "w", transformation = "no", bootstrap = FALSE, benchmark = tg, benchmark_type = "logit_raking", benchmark_level = "reg",
         bench_boundary = "estimated")))
  check(x$ind, x$bench_boundary_targets)
})
