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
  a <- run(ea_noise_var = "s2", ea_id = "ea"); b <- run(ea_noise_var = "s2", ea_id = "ea", boot_var_model = "predicted")
  expect_identical(a$ind$Mean, b$ind$Mean)
  expect_false(isTRUE(all.equal(a$var$Mean, b$var$Mean)))
  et <- b$boot_diag$boot_area_var$ea_term
  expect_true(et$var_exponent >= 0 && et$var_exponent <= 2); expect_identical(et$var_basis, "rate")
  expect_null(a$boot_diag$boot_area_var$ea_term$var_exponent)
  expect_error(run(boot_var_model = "predicted"), "ea_noise_var")
  expect_error(run(ea_noise_var = "s2", ea_id = "ea", boot_var_model = "predicted", transformation = "log"), "transformation")
})
