# uncertainty = "simulation" (R/megb_sim.R): draws of the area means with parameter draws, opt-in.

testthat::skip_on_cran()
testthat::skip_if_not_installed("fastmegb")

.sim_data <- function(D = 30, seed = 7) {
  set.seed(seed)
  N_d <- sample(c(1, 1, 2, 3, 20), D, TRUE)
  pop <- data.frame(dom = factor(rep(sprintf("d%02d", seq_len(D)), N_d)))
  pop$ea <- sprintf("e%04d", seq_len(nrow(pop)))
  pop$x1 <- rnorm(nrow(pop)); pop$x2 <- runif(nrow(pop)); pop$w <- rpois(nrow(pop), 100) + 20
  pop$y <- 0.5 * pop$x1 + rnorm(D, 0, 0.3)[as.integer(pop$dom)] + rnorm(nrow(pop), 0, 0.3)
  s <- unlist(lapply(split(seq_len(nrow(pop)), pop$dom)[1:22], function(i) i[seq_len(min(length(i), 4))]))
  smp <- pop[s, ]
  smp$s2 <- 0.2 / sample(8:15, nrow(smp), TRUE)
  smp$y <- smp$y + rnorm(nrow(smp), 0, sqrt(smp$s2)); smp$wt <- runif(nrow(smp), 0.5, 2)
  smp$psu <- smp$ea
  list(pop = pop, smp = smp)
}
.sim_fit <- function(M, ...) suppressMessages(suppressWarnings(povmap::megb(
  fixed = y ~ x1 + x2, smp_data = M$smp, smp_weights = "wt",
  pop_data = M$pop[, c("dom", "ea", "x1", "x2", "w")], pop_weights = "w", domains = "dom",
  transformation = "no", mse = TRUE, na.rm = FALSE, seed = 5, cv_nfold = 5, tune = FALSE,
  gradient_params = list(eta = 0.3, max_depth = 2, subsample = 1, nrounds = 40), ...)))

test_that("simulation: variances, intervals and draws for every area, point estimates unchanged", {
  M <- .sim_data()
  fs <- .sim_fit(M, ea_noise_var = "s2", ea_id = "ea", uncertainty = "simulation", B = 30)
  fb <- .sim_fit(M, ea_noise_var = "s2", ea_id = "ea", B = 4)
  expect_identical(fs$ind$Mean, fb$ind$Mean)
  expect_identical(fs$uncertainty, "simulation")
  sm <- fs$boot_diag$simulation
  expect_equal(dim(sm$draws), c(30L, 30L)); expect_equal(sm$replications, 30L)
  i <- match(as.character(fs$var$Domain), sm$domains)
  ctr <- sm$draws[i, ] - fs$ind$Mean
  expect_equal(fs$var$Mean, rowMeans(ctr^2))                     # MSE around the point estimate
  expect_equal(fs$boot_diag$simulation$var, apply(sm$draws, 1, var))
  q <- t(apply(sm$draws[i, ], 1, quantile, probs = c(0.025, 0.975), names = FALSE))
  expect_equal(unname(as.matrix(fs$CI[, c("Lower", "Upper")])), q)  # percentile interval of the draws
  expect_true(all(sm$sigma_a2 >= 0) && all(sm$sigma_u2 >= 0))
  expect_identical(fs$mse_type, "mse"); expect_identical(fs$ci_type, "percentile")
  # mse_type = "var": the variance of the draws; ci_type = "normal": estimate +/- z sqrt(value). Same draws.
  fv <- .sim_fit(M, ea_noise_var = "s2", ea_id = "ea", uncertainty = "simulation", B = 30, mse_type = "var", ci_type = "normal")
  expect_identical(fv$boot_diag$simulation$draws, sm$draws)
  expect_equal(fv$var$Mean, apply(sm$draws[i, ], 1, var))
  z <- qnorm(0.975)
  expect_equal(fv$CI$Lower, fv$ind$Mean - z * sqrt(fv$var$Mean)); expect_equal(fv$CI$Upper, fv$ind$Mean + z * sqrt(fv$var$Mean))
  # megb_recompute_uncertainty() from the stored draws
  r <- povmap::megb_recompute_uncertainty(fs, mse_type = "var", ci_type = "normal")
  expect_equal(r$var, fv$var); expect_equal(r$CI, fv$CI)
})

test_that("simulation: same seed gives the same draws, sequential or on two workers", {
  testthat::skip_on_os("windows")
  M <- .sim_data()
  a <- .sim_fit(M, ea_noise_var = "s2", ea_id = "ea", uncertainty = "simulation", B = 6)
  b <- .sim_fit(M, ea_noise_var = "s2", ea_id = "ea", uncertainty = "simulation", B = 6)
  expect_identical(a$boot_diag$simulation$draws, b$boot_diag$simulation$draws)
  # The workers load the installed povmap, so this part needs it (not the source tree).
  testthat::skip_if(exists(".__DEVTOOLS__", envir = asNamespace("povmap"), inherits = FALSE), "povmap is loaded from source")
  p <- .sim_fit(M, ea_noise_var = "s2", ea_id = "ea", uncertainty = "simulation", B = 6, bootstrap_cores = 2)
  expect_equal(p$boot_diag$simulation$draws, a$boot_diag$simulation$draws, tolerance = 1e-12)
})

test_that("simulation without the EA term, with PSU ids, and fixed ea_var", {
  M <- .sim_data()
  f1 <- .sim_fit(M, boot_truth = "area", uncertainty = "simulation", B = 8)
  expect_true(all(is.finite(f1$var$Mean))); expect_true(all(f1$boot_diag$simulation$sigma_a2 == 0))
  M$smp$psu <- paste0("p", ceiling(seq_len(nrow(M$smp)) / 2))
  f2 <- .sim_fit(M, ea_noise_var = "s2", ea_id = "ea", uncertainty = "simulation", B = 8, psu = "psu")
  expect_true(all(is.finite(f2$var$Mean)))
  f3 <- .sim_fit(M, ea_var = 0.05, ea_id = "ea", uncertainty = "simulation", B = 8)
  expect_true(all(f3$boot_diag$simulation$sigma_a2 == 0.05))
})

test_that("simulation: unsupported settings stop", {
  M <- .sim_data()
  expect_error(.sim_fit(M, uncertainty = "simulation", transformation = "log", B = 4), "transformation")
  expect_error(.sim_fit(M, uncertainty = "simulation", ci_type = "basic", B = 4), "ci_type")
  expect_error(.sim_fit(M, psu = "psu", B = 4), "used by uncertainty")
  expect_error(.sim_fit(M, uncertainty = "simulation", psu = "nope", B = 4), "psu must name")
})

test_that("the PSU resample keeps each area's number of PSUs", {
  S <- list(psu_f = c(1, 1, 2, 3, 3, 3, 4), psu_by_dom = list(a = 1:2, b = 3:4))
  set.seed(1)
  for (k in 1:20) {
    cnt <- tabulate(unlist(lapply(S$psu_by_dom, function(p) p[sample.int(length(p), length(p), replace = TRUE)])), nbins = 4)
    expect_equal(c(sum(cnt[1:2]), sum(cnt[3:4])), c(2, 2))
  }
})

test_that("simulation: benchmarked draws are raked to the point estimate's target", {
  M <- .sim_data()
  M$pop$reg <- ifelse(as.integer(M$pop$dom) <= 15, "A", "B"); M$smp$reg <- ifelse(as.integer(M$smp$dom) <= 15, "A", "B")
  tgt <- c(A = 0.1, B = -0.1)
  f <- suppressMessages(suppressWarnings(povmap::megb(
    fixed = y ~ x1 + x2, smp_data = M$smp, smp_weights = "wt",
    pop_data = M$pop[, c("dom", "ea", "x1", "x2", "w", "reg")], pop_weights = "w", domains = "dom",
    transformation = "no", mse = TRUE, seed = 5, cv_nfold = 5, tune = FALSE, B = 10,
    gradient_params = list(eta = 0.3, max_depth = 2, subsample = 1, nrounds = 40),
    ea_noise_var = "s2", ea_id = "ea", uncertainty = "simulation",
    benchmark = tgt, benchmark_type = "ratio", benchmark_level = "reg", bench_target = "fixed")))
  sm <- f$boot_diag$simulation
  expect_equal(dim(sm$draws_bench), dim(sm$draws))
  pw <- tapply(M$pop$w, M$pop$dom, sum)[sm$domains]; rg <- ifelse(as.integer(factor(sm$domains)) <= 15, "A", "B")
  agg <- apply(sm$draws_bench, 2, function(th) tapply(th * pw, rg, sum) / tapply(pw, rg, sum))
  expect_equal(unname(agg["A", ]), rep(0.1, 10), tolerance = 1e-8)
  expect_true(all(is.finite(f$var$Var_bench)))
})
