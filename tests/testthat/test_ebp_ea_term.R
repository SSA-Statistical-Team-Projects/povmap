# ebp(ea_noise_var = ): the EA term of the parametric bootstrap for EA-level data (R/ebp_ea_term.R).

test_that("bootstrap sample errors: a matched EA shares the census error, plus its own noise", {
  ea <- list(sigma_a2 = 0.01, s2 = c(0.004, 0.02, 0), smp_match = c(2L, NA, 3L))
  set.seed(1); B <- 20000
  A <- matrix(rnorm(3 * B, 0, 0.1), 3)
  E <- sapply(seq_len(B), function(b) povmap:::.ebp_ea_sample_errors(ea, A[, b]))
  expect_equal(apply(E, 1, var), c(0.014, 0.03, 0.01), tolerance = 0.05)
  expect_equal(cov(E[1, ], A[2, ]), 0.01, tolerance = 0.05)    # row 1 is census EA 2
  expect_lt(abs(cov(E[2, ], A[1, ])), 1e-3)                    # row 2 is not matched
  expect_equal(E[3, ], A[3, ])                                  # zero noise: the census error itself
})

test_that("the EA term needs the parametric one-fold bootstrap", {
  expect_error(povmap:::.ebp_check_ea_setting(TRUE, MSE = FALSE, boot_type = "parametric", NULL, NULL, NULL,
                                              "normal", "bootstrap"), "MSE = TRUE")
  expect_error(povmap:::.ebp_check_ea_setting(TRUE, MSE = TRUE, boot_type = "wild", NULL, NULL, NULL,
                                              "normal", "bootstrap"), "parametric")
  expect_true(povmap:::.ebp_check_ea_setting(TRUE, TRUE, "parametric", NULL, NULL, NULL, "normal", "bootstrap"))
})

testthat::skip_on_cran()

# EA-level data: each row is an EA. The sample holds each sampled EA's direct rate from m households.
.ebp_ea_data <- function(seed = 3, D = 40) {
  set.seed(seed)
  N_d <- sample(c(1, 1, 2, 3, 20), D, TRUE)
  pop <- data.frame(dom = rep(seq_len(D), N_d))
  pop$ea <- seq_len(nrow(pop)); pop$x1 <- rnorm(nrow(pop)); pop$hh <- rpois(nrow(pop), 150) + 30
  eta <- 0.3 * pop$x1 + rnorm(D, 0, 0.15)[pop$dom] + rnorm(nrow(pop), 0, 0.1)
  p_true <- sin(pmin(pmax(asin(sqrt(0.35)) + eta, 0.05), 1.5))^2
  idx <- unlist(lapply(split(seq_len(nrow(pop)), pop$dom)[1:30], function(i) i[seq_len(min(3, length(i)))]))
  smp <- pop[idx, ]; smp$m <- 10
  smp$p <- rbinom(nrow(smp), smp$m, p_true[idx]) / smp$m
  smp$s2 <- 1 / (4 * smp$m)
  list(pop = pop[, c("dom", "ea", "x1", "hh")], smp = smp[, c("dom", "ea", "x1", "p", "s2")])
}
.ebp_ea_run <- function(M, ...) {
  out <- NULL
  utils::capture.output(out <- suppressMessages(suppressWarnings(povmap::ebp(
    fixed = p ~ x1, pop_data = M$pop, pop_domains = "dom", smp_data = M$smp, smp_domains = "dom",
    pop_weights = "hh", transformation = "arcsin", L = 0, indicators = "Mean", MSE = TRUE, B = 20, seed = 7, ...))))
  out
}

test_that("ebp(ea_noise_var): point estimates unchanged, sigma_a^2 reported, MSE lower when the noise is large", {
  M <- .ebp_ea_data()
  f0 <- .ebp_ea_run(M)
  f1 <- .ebp_ea_run(M, ea_noise_var = "s2", ea_id = "ea")
  expect_equal(f1$ind, f0$ind)
  expect_null(f0$ea_term)
  expect_identical(f1$ea_term$source, "estimated")
  expect_lt(f1$ea_term$sigma_a2, f0$model_par$sigmae2est)
  expect_equal(f1$ea_term$n_sampled_ea_matched, nrow(M$smp))
  expect_lt(mean(f1$MSE$Mean), mean(f0$MSE$Mean))
  f2 <- .ebp_ea_run(M, ea_noise_var = "s2", ea_var = 0.02)
  expect_identical(f2$ea_term$source, "ea_var"); expect_equal(f2$ea_term$sigma_a2, 0.02)
  expect_error(.ebp_ea_run(M, ea_id = "ea"), "need ea_noise_var")
  expect_error(.ebp_ea_run(M, ea_noise_var = "s2", boot_type = "wild"), "parametric")
})
