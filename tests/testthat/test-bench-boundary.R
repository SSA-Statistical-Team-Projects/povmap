testthat::skip_on_cran()

# bench_boundary: what logit raking does with a benchmark target of exactly 0 or 1. "agresti_coull" (default) rakes to
# (n p + 2) / (n + 4), "model" to (n p + 4 m) / (n + 4) with m the group's own mean before benchmarking.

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
  d <- run(); e <- run(bench_boundary = "agresti_coull"); m <- run(bench_boundary = "model")
  expect_identical(d$ind, e$ind); expect_identical(d$CI, e$CI); expect_null(d$bench_boundary_targets)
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
  a <- f(); b <- f(bench_boundary = "model")
  expect_identical(f(bench_boundary = "agresti_coull")$ind, a$ind)
  expect_identical(b$bench_boundary_targets$group, "A")
  g <- p$reg[match(as.character(b$ind$Domain), as.character(p$dom))]
  expect_equal(b$ind$Mean_bench[g != "A"], a$ind$Mean_bench[g != "A"]); expect_lt(max(b$ind$Mean_bench[g == "A"]), min(1, max(a$ind$Mean_bench[g == "A"])))
})
