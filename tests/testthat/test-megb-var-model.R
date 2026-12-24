# boot_var_model = "predicted" (23 Dec 2026): area and EA variances of the bootstrap that follow the predicted level.

sim_rows <- function(seed, b, D = 400) {
  set.seed(seed)
  nd <- sample(2:8, D, TRUE); dom <- rep(seq_len(D), nd); n <- length(dom)
  f <- plogis(rnorm(D, -1.5, 0.8)[dom] + rnorm(n, 0, 0.5)); g <- f * (1 - f); h <- g / mean(g)
  s2 <- 0.02 / sample(8:20, n, TRUE); w <- 1 / s2; H <- as.numeric(tapply(h, dom, mean))
  y <- f + rnorm(D)[dom] * sqrt(0.0005 * H[dom]^b) + rnorm(n) * sqrt(0.002 * h^b) +
    rnorm(n) * sqrt(s2 * h^b * sum(w) / sum(w * h^b))
  list(y = pmin(pmax(y, 0), 1), f = f, dom = dom, s2 = s2)
}
fit_rows <- function(z) povmap:::.megb_var_model(z$y, z$f, z$f, z$s2, z$dom, z$dom)

test_that(".megb_var_model recovers sigma_a^2 and the exponent", {
  est <- sapply(1:8, function(i) unlist(fit_rows(sim_rows(i, 1))[c("sigma_a2", "sigma_u2", "b")]))
  expect_equal(mean(est["sigma_a2", ]), 0.002, tolerance = 0.15)
  expect_equal(mean(est["sigma_u2", ]), 0.0005, tolerance = 0.25)
  expect_equal(mean(est["b", ]), 1, tolerance = 0.15)
})

test_that(".megb_var_model keeps the overall scale of the area effects", {
  z <- sim_rows(1, 1); v <- fit_rows(z)
  expect_equal(mean(v$u_factor^2), 1, tolerance = 1e-10)
  expect_identical(v$basis, "rate")
  expect_identical(povmap:::.megb_var_model(z$y * 1000, z$f * 1000, z$f * 1000, z$s2 * 1e6, z$dom, z$dom)$basis, "level")
  expect_error(povmap:::.megb_var_model(z$y - 1, z$f, z$f, z$s2, z$dom, z$dom), "negative")
})

test_that(".megb_calibrate gives the mean outcome at each prediction, inside the bounds", {
  set.seed(3); p <- plogis(rnorm(4000, -3, 1)); y <- rbinom(4000, 15, p) / 15
  f <- p * 1.3 - 0.05                                                    # predictions that are off, some below 0
  m <- povmap:::.megb_calibrate(f, y, "rate")(f)
  expect_gt(mean(f < 0), 0.3); expect_true(all(m > 0 & m < 1))
  expect_equal(mean(m), mean(y), tolerance = 1e-6)
  mid <- f > quantile(f, 0.05) & f < quantile(f, 0.95)
  expect_lt(sqrt(mean((m - p)[mid]^2)), 0.15 * sqrt(mean((f - p)[mid]^2)) + 0.005)
  cal <- povmap:::.megb_calibrate(f, y, "rate")
  expect_equal(cal(min(f) - 1), cal(min(f))); expect_equal(cal(max(f) + 1), cal(max(f)))
  # a level does not depend on its unit
  expect_equal(povmap:::.megb_calibrate(f * 1000, y * 1000, "level")(f * 1000), 1000 * povmap:::.megb_calibrate(f, y, "level")(f),
               tolerance = 1e-5)
})

test_that(".megb_calibrate and .megb_var_model work with ties, a constant prediction and few rows", {
  cal <- function(f, y, b = "rate") povmap:::.megb_calibrate(f, y, b)(f)
  set.seed(4); y <- rbinom(60, 10, 0.2) / 10
  expect_equal(cal(rep(0.2, 60), y), rep(mean(y), 60))
  two <- rep(c(0.1, 0.4), 30); expect_equal(cal(two, y), as.numeric(ave(y, two)), tolerance = 1e-6)
  mostly <- c(rep(0.1, 50), seq(0.2, 0.5, length.out = 10)); expect_true(all(is.finite(cal(mostly, y))))
  expect_true(all(is.finite(cal(c(0.1, 0.2, 0.3, 0.4), c(0, 0.1, 0.3, 0.2)))))
  expect_true(all(is.finite(cal(runif(60), rep(0, 60)))))
  dom <- rep(1:12, each = 5)
  for (f in list(rep(0.2, 60), two, mostly)) {
    v <- povmap:::.megb_var_model(y, f, f, rep(0.01, 60), dom, dom)
    expect_true(all(is.finite(c(v$sigma_a2, v$b, v$u_factor, v$scale_pop, v$scale_smp)))) }
})

test_that("predictions below 0 no longer pull the variance exponent down", {
  b <- sapply(1:6, function(i) { z <- sim_rows(i, 1.4); s <- z$f * 1.4 - 0.4 * mean(z$f) - 0.03
    povmap:::.megb_var_model(z$y, s, s, z$s2, z$dom, z$dom)$b })
  expect_equal(mean(b), 1.4, tolerance = 0.2)
})

test_that(".megb_ea_setup scales the EA variance by EA, and factors of 1 change nothing", {
  E <- matrix(rnorm(3 * 500, sd = 0.07), 3)
  a0 <- povmap:::.megb_ea_setup(0.002, 5, c(1, 1, 2, 3, 4), c(2, NA, 4), 1, NULL, e_smp = E)
  a1 <- povmap:::.megb_ea_setup(0.002, 5, c(1, 1, 2, 3, 4), c(2, NA, 4), 1, NULL, e_smp = E,
                                scale_pop = rep(1, 5), scale_smp = rep(1, 3))
  set.seed(1); d0 <- povmap:::.megb_ea_draw(a0, E[, 1]); set.seed(1); d1 <- povmap:::.megb_ea_draw(a1, E[, 1])
  expect_equal(d0, d1)
  a2 <- povmap:::.megb_ea_setup(0.002, 5, c(1, 1, 2, 3, 4), NULL, 1, NULL, scale_pop = c(1, 3, 1, 0.5, 4))
  set.seed(2); A <- replicate(20000, povmap:::.megb_ea_draw(a2, numeric(0)))
  expect_equal(apply(A, 1, var), 0.002 * c(2, 2, 1, 0.5, 4), tolerance = 0.05)
})

test_that("megb(boot_var_model = \"predicted\") changes the MSE only, and checks its inputs", {
  skip_on_cran(); skip_if_not_installed("fastmegb"); skip_if_not_installed("lightgbm")
  set.seed(5); D <- 40; P <- data.frame(dom = rep(sprintf("d%02d", 1:D), each = 12)); n <- nrow(P)
  P$ea <- seq_len(n); P$x1 <- rnorm(n); P$x2 <- rnorm(n)
  P$p <- plogis(-1.5 + 0.8 * P$x1 + rnorm(D, 0, 0.4)[rep(1:D, each = 12)] + rnorm(n, 0, 0.5))
  S <- P[P$dom <= "d30" & rep(1:12, D) <= 5, ]; S$y <- rbinom(nrow(S), 12, S$p) / 12
  S$s2 <- mean(S$y * (1 - S$y)) / 11
  run <- function(...) suppressMessages(suppressWarnings(megb(
    y ~ x1 + x2, smp_data = S, pop_data = P[, c("dom", "ea", "x1", "x2")], domains = "dom", mse = TRUE, B = 20,
    tune = FALSE, n_bag = 1, ...)))
  a <- run(ea_noise_var = "s2", ea_id = "ea", boot_var_model = "constant"); b <- run(ea_noise_var = "s2", ea_id = "ea", boot_var_model = "predicted")
  expect_identical(a$ind$Mean, b$ind$Mean)
  expect_false(isTRUE(all.equal(a$var$Mean, b$var$Mean)))
  et <- b$boot_diag$boot_area_var$ea_term
  expect_true(et$var_exponent >= 0 && et$var_exponent <= 2); expect_identical(et$var_basis, "rate")
  expect_null(a$boot_diag$boot_area_var$ea_term$var_exponent)
  # the refitting variance: taken out with "predicted" and "leaves_only" only, the same with every benchmark-free output option
  rv <- b$boot_diag$boot_area_var$refit_var
  expect_true(rv$removed_share >= 0 && rv$removed_share <= 0.9); expect_null(a$boot_diag$boot_area_var$refit_var)
  expect_null(b$boot_diag$synthetic)
  expect_identical(b$var, run(ea_noise_var = "s2", ea_id = "ea", boot_synthetic = TRUE)$var)
  expect_null(run(ea_noise_var = "s2", ea_id = "ea", bootstrap_refit = "lmm_only")$boot_diag$boot_area_var$refit_var)
  # the first pass leaves the random number stream where one pass leaves it
  set.seed(9); run(ea_noise_var = "s2", ea_id = "ea", boot_var_model = "constant"); u1 <- runif(1)
  set.seed(9); run(ea_noise_var = "s2", ea_id = "ea"); expect_identical(runif(1), u1)
  expect_error(run(boot_var_model = "predicted"), "ea_noise_var")
  expect_error(run(ea_noise_var = "s2", ea_id = "ea", boot_var_model = "predicted", transformation = "log"), "transformation")
})

test_that("megb() uses \"predicted\" by default, and \"constant\" with a message where the call lacks what it needs", {
  skip_on_cran(); skip_if_not_installed("fastmegb"); skip_if_not_installed("lightgbm")
  set.seed(6); D <- 30; P <- data.frame(dom = rep(sprintf("d%02d", 1:D), each = 10)); n <- nrow(P)
  P$ea <- seq_len(n); P$x1 <- rnorm(n); P$x2 <- rnorm(n)
  S <- P[P$dom <= "d24" & rep(1:10, D) <= 5, ]; S$y <- rbinom(nrow(S), 12, plogis(-1 + S$x1)) / 12
  S$s2 <- mean(S$y * (1 - S$y)) / 11; S$neg <- S$y - 0.2
  run <- function(..., y = "y") { m <- character(0)
    fit <- withCallingHandlers(suppressWarnings(megb(
      stats::reformulate(c("x1", "x2"), y), smp_data = S, pop_data = P[, c("dom", "ea", "x1", "x2")], domains = "dom",
      mse = TRUE, B = 10, tune = FALSE, n_bag = 1, ...)),
      message = function(e) { m <<- c(m, conditionMessage(e)); invokeRestart("muffleMessage") })
    list(fit = fit, msg = grep("boot_var_model", m, value = TRUE)) }
  same <- function(x, y) { expect_identical(x$fit$ind, y$fit$ind); expect_identical(x$fit$var, y$fit$var) }

  d <- run(ea_noise_var = "s2", ea_id = "ea")
  expect_identical(d$fit$boot_var_model, "predicted"); expect_length(d$msg, 0)
  same(d, run(ea_noise_var = "s2", ea_id = "ea", boot_var_model = "predicted"))
  # household-level data give a noise variance of 0: "predicted" only where the call sets it
  expect_identical(run(ea_noise_var = 0, boot_var_model = "predicted")$fit$boot_var_model, "predicted")

  falls_back <- function(pattern, ...) {
    x <- run(...); expect_identical(x$fit$boot_var_model, "constant")
    expect_length(x$msg, 1); expect_match(x$msg, pattern); same(x, run(..., boot_var_model = "constant")) }
  falls_back("no EA term")
  falls_back("ea_var fixes", ea_var = 0.001)
  falls_back("transformed", ea_noise_var = "s2", transformation = "arcsin")
  falls_back("household-level", ea_noise_var = 0)
  falls_back("negative", ea_noise_var = "s2", y = "neg")
  a <- run(boot_truth = "area"); expect_identical(a$fit$boot_var_model, "constant"); expect_length(a$msg, 0)
  s <- run(ea_noise_var = "s2", uncertainty = "simulation")
  expect_identical(s$fit$boot_var_model, "constant"); expect_length(s$msg, 0)

  expect_error(run(ea_noise_var = "s2", ea_var = 0.001, boot_var_model = "predicted"), "ea_noise_var")
  expect_error(run(ea_noise_var = "s2", y = "neg", boot_var_model = "predicted"), "negative")
})

test_that(".megb_refit_var takes the refitting variance out of the drawn area effects", {
  f <- povmap:::.megb_refit_var; uf <- sqrt(c(0.5, 1, 1.5))
  r <- f(uf, 0.04, c(0.005, 0.01, 0))
  expect_equal(0.04 * r$u_factor^2, c(0.015, 0.03, 0.06)); expect_equal(r$removed_share, 0.015 / 0.12); expect_equal(r$n_floor, 0)
  r <- f(uf, 0.04, c(1, 0.01, NA))
  expect_equal(0.04 * r$u_factor^2, c(0.002, 0.03, 0.06)); expect_equal(r$n_floor, 1)
  expect_equal(f(uf, 0, c(1, 1, 1))$u_factor, uf)
})
