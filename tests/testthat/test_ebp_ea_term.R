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
  ## uncertainty = "simulation" is accepted (17 Dec 2026), with any boot_type, but still needs normal household errors.
  expect_true(povmap:::.ebp_check_ea_setting(TRUE, TRUE, "wild", NULL, NULL, NULL, "normal", "simulation"))
  expect_error(povmap:::.ebp_check_ea_setting(TRUE, TRUE, "parametric", NULL, NULL, NULL, "empirical", "simulation"),
               "household_errors")
  expect_error(povmap:::.ebp_check_ea_setting(TRUE, FALSE, "parametric", NULL, NULL, NULL, "normal", "simulation"),
               "MSE = TRUE")
})

test_that("simulation census errors: one N(0, sigma_a^2) draw per census EA, scaled by a drawn sigma_e^2", {
  ea <- list(sigma_a2 = 0.04, n_ea = 3L, pop_ea = c(1L, 1L, 2L, 3L, 3L, 3L))
  set.seed(2); E <- replicate(20000, povmap:::.ebp_ea_census_errors(ea))
  expect_equal(E[1, ], E[2, ]); expect_equal(E[4, ], E[6, ])
  expect_equal(var(E[3, ]), 0.04, tolerance = 0.05)
  set.seed(2); E2 <- replicate(20000, povmap:::.ebp_ea_census_errors(ea, scale = 0.5))
  expect_equal(E2, E * sqrt(0.5))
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

# uncertainty = "simulation" needs the GLS path. The EA rows carry household counts as weights.
.ebp_ea_sim_run <- function(M, L = 40, ...) {
  out <- NULL
  utils::capture.output(out <- suppressMessages(suppressWarnings(povmap::ebp(
    fixed = p ~ x1, pop_data = M$pop, pop_domains = "dom", smp_data = M$smp, smp_domains = "dom",
    pop_weights = "hh", weights = "hh", weights_type = "gls", transformation = "arcsin", L = L,
    indicators = "Mean", MSE = TRUE, uncertainty = "simulation", seed = 7, ...))))
  out
}

test_that("ebp(ea_noise_var) with uncertainty = \"simulation\": census EAs draw with sigma_a^2", {
  M <- .ebp_ea_data(); M$smp$hh <- M$pop$hh[match(M$smp$ea, M$pop$ea)]
  f0 <- .ebp_ea_sim_run(M)
  expect_null(f0$ea_term)
  ## ea_var equal to the fitted sigma_e^2, with every population row its own EA, draws the same numbers as the
  ## default simulation, so the results are identical. This pins the order of the draws.
  fs <- .ebp_ea_sim_run(M, ea_noise_var = "s2", ea_var = f0$model_par$sigmae2est)
  expect_identical(fs$ind, f0$ind); expect_identical(fs$MSE, f0$MSE)
  ## The estimated sigma_a^2 is below sigma_e^2. The point estimates move and the simulation variance falls.
  f1 <- .ebp_ea_sim_run(M, ea_noise_var = "s2")
  expect_identical(f1$ea_term$source, "estimated")
  expect_lt(f1$ea_term$sigma_a2, f0$model_par$sigmae2est)
  expect_false(isTRUE(all.equal(f1$ind$Mean, f0$ind$Mean)))
  expect_lt(max(abs(f1$ind$Mean - f0$ind$Mean)), 0.05)
  expect_lt(mean(f1$MSE$Mean), mean(f0$MSE$Mean))
  ## The shrinkage keeps the full sigma_e^2.
  expect_equal(f1$model_par$sigmae2est, f0$model_par$sigmae2est)
  ## Variance-component draws run and keep the scaled sigma_a^2 finite.
  f2 <- .ebp_ea_sim_run(M, ea_noise_var = "s2", draw_variance_components = TRUE)
  expect_false(anyNA(f2$ind$Mean)); expect_false(anyNA(f2$MSE$Mean))
  expect_error(.ebp_ea_sim_run(M, ea_noise_var = "s2", household_errors = "empirical"), "household_errors")
})
