# Slow (over 10 seconds). Runs locally and in CI, skipped on CRAN.
testthat::skip_on_cran()
testthat::skip_if_not_installed("fastmegb")

# A benchmark group with no target, such as a state with no sampled area under internal benchmarking (Nigeria 2023,
# Taraba and Zamfara), or a group missing from a supplied target. benchmark_xgb_level leaves its domains unbenchmarked
# in the point estimate. Until 1.0.8.9009 the bootstrap still benchmarked them. bench_target = "truth" asked for a
# standard error for the group, and then raked its replicates to their own simulated truth, which roughly halved
# Var_bench of domains whose estimate was never benchmarked. perturb_benchmark = TRUE also asked for one and perturbed
# the unbenchmarked replicates. Now such a group is left alone throughout, so Var_bench equals Var for its domains.

# megb_bench_data() plus a region "D" of three domains with no sampled unit.
untargeted_data <- function() {
  d <- megb_bench_data()
  set.seed(9)
  extra <- data.frame(dom = rep(c("d15", "d16", "d17"), each = 15), x1 = rnorm(45), x2 = runif(45),
                      w = rpois(45, 20) + 1, reg = "D")
  pop <- rbind(transform(d$pop, dom = as.character(dom)), extra)
  smp <- d$smp; smp$dom <- as.character(smp$dom); smp$sw <- 1 + (seq_len(nrow(smp)) %% 3)
  list(smp = smp, pop = pop, tgt = stats::setNames(as.numeric(tapply(smp$z, smp$reg, mean)) * c(1.05, 0.95, 1.02), c("A", "B", "C")))
}

run_untargeted <- function(...) {
  d <- untargeted_data()
  args <- list(fixed = z ~ x1 + x2, smp_data = d$smp, pop_data = d$pop, pop_weights = "w", domains = "dom",
               transformation = "no", mse = TRUE, B = 8, bootstrap_refit = "lmm_only", na.rm = FALSE, seed = 5,
               gradient_params = list(eta = 0.3, max_depth = 2, subsample = 1, nrounds = 30),
               benchmark = d$tgt, benchmark_type = "ratio", benchmark_level = "reg")
  extra <- list(...)
  args[names(extra)] <- extra
  suppressWarnings(suppressMessages(do.call(megb, args)))
}

unb <- c("d15", "d16", "d17")

expect_untargeted_left_alone <- function(fit) {
  ind <- fit$ind
  expect_equal(ind$Mean_bench[ind$Domain %in% unb], ind$Mean[ind$Domain %in% unb])
  v <- fit$var$Mean[match(unb, fit$var$Domain)]
  vb <- fit$var_bench$Mean[match(unb, fit$var_bench$Domain)]
  expect_true(all(is.finite(v)) && all(v > 0))
  expect_equal(vb, v)
}

test_that(".megb_bench_target_groups: groups with a finite supplied target, or with sampled units when internal", {
  d <- untargeted_data()
  fwk <- list(smp_data = d$smp, smp_weights = "sw")
  expect_setequal(povmap:::.megb_bench_target_groups(d$tgt, fwk, "reg", z ~ x1), c("A", "B", "C"))
  expect_setequal(povmap:::.megb_bench_target_groups(c(d$tgt, D = NA), fwk, "reg", z ~ x1), c("A", "B", "C"))
  expect_setequal(povmap:::.megb_bench_target_groups(data.frame(reg = c("A", "D"), Mean = c(1, 2)), fwk, "reg", z ~ x1), c("A", "D"))
  expect_setequal(povmap:::.megb_bench_target_groups("Mean", fwk, "reg", z ~ x1), c("A", "B", "C"))
})

test_that("bench_target = \"truth\": a group without a target needs no SE and stays unbenchmarked in the bootstrap", {
  se3 <- c(A = 0.05, B = 0.05, C = 0.05)
  fit <- run_untargeted(bench_target = "truth", benchmark_target_se = se3)
  expect_untargeted_left_alone(fit)
  expect_identical(colnames(fit$benchmark_target_draws), c("A", "B", "C"))
  # An SE given for the group changes nothing, and the targeted groups are unaffected by it.
  fit4 <- run_untargeted(bench_target = "truth", benchmark_target_se = c(se3, D = 0.05))
  expect_equal(fit4$var_bench, fit$var_bench)
  # Internal benchmarking: region D has no sampled unit, so no target.
  fit_int <- run_untargeted(bench_target = "truth", benchmark_target_se = se3, benchmark = "Mean", smp_weights = "sw")
  expect_untargeted_left_alone(fit_int)
  # A group still missing an SE among those with a target is an error, as before.
  expect_error(run_untargeted(bench_target = "truth", benchmark_target_se = c(A = 0.05, B = 0.05)), "missing 1 of 3")
})

test_that("perturb_benchmark: a group without a target is not perturbed and needs no SE", {
  fit <- run_untargeted(bench_target = "fixed", perturb_benchmark = TRUE, benchmark_target_se = c(A = 0.05, B = 0.05, C = 0.05))
  expect_untargeted_left_alone(fit)
  expect_identical(colnames(fit$benchmark_perturbation), c("A", "B", "C"))
})

test_that("bench_target = \"fixed\": a group without a target stays unbenchmarked (unchanged behaviour)", {
  expect_untargeted_left_alone(run_untargeted(bench_target = "fixed"))
  expect_untargeted_left_alone(run_untargeted(bench_target = "fixed", benchmark = "Mean", smp_weights = "sw"))
})

test_that("a data.frame benchmark is used in the point estimate, as the same named vector would be", {
  d <- untargeted_data()
  a <- run_untargeted(mse = FALSE)
  b <- run_untargeted(mse = FALSE, benchmark = data.frame(reg = names(d$tgt), Mean = as.numeric(d$tgt)))
  expect_equal(b$ind, a$ind)
})

test_that("parallel leaves_only bootstrap workers leave a group without a target unbenchmarked", {
  skip_if_not("povmap" %in% rownames(utils::installed.packages()))
  skip_if(exists(".__DEVTOOLS__", envir = asNamespace("povmap"), inherits = FALSE),
          "povmap is loaded from source; the PSOCK workers would load the installed build")
  se3 <- c(A = 0.05, B = 0.05, C = 0.05)
  par <- run_untargeted(bench_target = "truth", benchmark_target_se = se3, bootstrap_refit = "leaves_only", bootstrap_cores = 2)
  seq <- run_untargeted(bench_target = "truth", benchmark_target_se = se3, bootstrap_refit = "leaves_only", bootstrap_cores = 1)
  expect_untargeted_left_alone(par)
  expect_equal(par$var_bench, seq$var_bench)
})
