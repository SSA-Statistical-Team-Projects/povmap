# megb(ea_size = ): the J3 EA term when the population rows are units larger than EAs (pseudo-EAs, 18 Dec 2026).

test_that("unit EA counts: round(N_k / ea_size), at least 1, from the unit's total weight", {
  m <- povmap:::.megb_ea_unit_m(pop_id = c(1, 1, 2, 3), pop_w = c(300, 200, 40, 1000), ea_size_row = c(100, 100, 100, 150))
  expect_equal(m, c(5, 5, 1, 7))
  expect_equal(povmap:::.megb_ea_unit_m(c(1, 1, 2), NULL, c(1, 1, 1)), c(2, 2, 1))
})

test_that("pseudo-EA draws: unit error variance sigma_a^2 / m_k, sampled EAs shared and counted once", {
  sa2 <- 0.004
  # units: 1 (m 4, two sampled EAs), 2 (m 1, one sampled EA), 3 (m 5, none), 4 (m 1 but three sampled EAs)
  pop_id <- c(1, 1, 2, 3, 4); pop_m <- c(4, 4, 1, 5, 1)
  smp_id <- c(1, 1, 2, NA, 4, 4, 4)
  set.seed(9); B <- 40000
  E <- matrix(rnorm(7 * B, sd = sqrt(0.01)), 7)
  ea <- povmap:::.megb_ea_setup(sa2, n_pop = 5, pop_ea_id = pop_id, smp_ea_id = smp_id, pool_sd = 1,
                                corrected_bt = NULL, e_smp = E, pop_ea_m = pop_m)
  expect_true(ea$pseudo); expect_equal(ea$unit_m, c(4, 1, 5, 3)); expect_equal(ea$unit_n, c(2, 1, 0, 3))
  expect_equal(ea$n_matched, 6)
  A <- sapply(seq_len(B), function(b) povmap:::.megb_ea_draw(ea, E[, b]))
  expect_identical(A[1, ], A[2, ])                                  # rows of one unit share its error
  expect_equal(apply(A, 1, var), sa2 / c(4, 4, 1, 5, 3), tolerance = 0.05)
  expect_equal(cov(A[1, ], E[1, ]), sa2 / 4, tolerance = 0.06)      # min(sigma_a^2, v_j) / m_k
  expect_equal(cov(A[3, ], E[3, ]), sa2, tolerance = 0.05)
  expect_lt(abs(cov(A[4, ], E[4, ])), 2e-4)                          # unlinked sample row
})

test_that("pseudo-EAs equal splitting each unit into m_k equal EA rows (area-mean variance)", {
  sa2 <- 0.01; set.seed(3); B <- 30000
  # one area: units of share 0.5, 0.3, 0.2 with 1, 3 and 2 EAs
  ea <- povmap:::.megb_ea_setup(sa2, 3, c(1, 2, 3), NULL, 1, NULL, pop_ea_m = c(1, 3, 2))
  A <- sapply(seq_len(B), function(b) povmap:::.megb_ea_draw(ea, numeric(0)))
  area <- colSums(A * c(.5, .3, .2))
  expect_equal(var(area), sa2 * (.5^2 + 3 * (.3 / 3)^2 + 2 * (.2 / 2)^2), tolerance = 0.04)
})

test_that("one EA per unit and at most one sample row reproduces the plain EA draws exactly", {
  set.seed(1); E <- matrix(rnorm(3 * 5, sd = .1), 3)
  plain  <- povmap:::.megb_ea_setup(0.002, 5, c(1, 1, 2, 3, 4), c(2, NA, 4), 0.07, NULL, e_smp = E)
  pseudo <- povmap:::.megb_ea_setup(0.002, 5, c(1, 1, 2, 3, 4), c(2, NA, 4), 0.07, NULL, e_smp = E, pop_ea_m = rep(1, 5))
  set.seed(4); a1 <- povmap:::.megb_ea_draw(plain, E[, 1])
  set.seed(4); a2 <- povmap:::.megb_ea_draw(pseudo, E[, 1])
  expect_equal(a1, a2, tolerance = 1e-15)
})

test_that("repeated unit ids: allowed with ea_size, an error with a hint without it", {
  expect_error(povmap:::.megb_ea_setup(0.002, 3, c(1, 2, 3), c(1, 1), 1, NULL), "ea_size")
  expect_silent(povmap:::.megb_ea_setup(0.002, 3, c(1, 2, 3), c(1, 1), 1, NULL, pop_ea_m = c(2, 1, 1)))
})

test_that("the back-transformation keeps the within-unit EA variance", {
  bt <- povmap:::.megb_make_corrected_bt(0.3, "log")
  ea <- povmap:::.megb_ea_setup(0.1, 3, c(1, 1, 2), NULL, 1, bt, pop_ea_m = c(4, 4, 1))
  expect_equal(ea$re_shift, -c(0.025, 0.025, 0.1))
})

# ---- megb() ----------------------------------------------------------------------------------
testthat::skip_on_cran()
testthat::skip_if_not_installed("fastmegb")

# EA-level data. Census EAs are grouped into units of 1 to 4 EAs within each area, as Kebeles group EAs.
.es_data <- function(D = 40, seed = 7) {
  set.seed(seed)
  N_d <- sample(c(1, 2, 3, 6, 30), D, TRUE)
  pop <- data.frame(dom = factor(rep(sprintf("d%02d", seq_len(D)), N_d)))
  pop$ea <- sprintf("e%04d", seq_len(nrow(pop)))
  pop$unit <- paste0(pop$dom, "_u", ave(seq_len(nrow(pop)), pop$dom, FUN = function(i) (seq_along(i) - 1L) %/% 3L))
  pop$x1 <- rnorm(nrow(pop)); pop$x2 <- runif(nrow(pop)); pop$w <- 100
  pop$y <- 0.5 * pop$x1 + rnorm(D, 0, 0.3)[as.integer(pop$dom)] + rnorm(nrow(pop), 0, 0.3)
  s <- unlist(lapply(split(seq_len(nrow(pop)), pop$dom)[1:30], function(i) i[seq_len(min(length(i), 4))]))
  smp <- pop[s, ]
  smp$s2 <- 0.2 / sample(8:15, nrow(smp), TRUE)
  smp$y <- smp$y + rnorm(nrow(smp), 0, sqrt(smp$s2)); smp$wt <- runif(nrow(smp), 0.5, 2)
  list(pop = pop, smp = smp)
}
.es_fit <- function(M, B = 6, ...) suppressWarnings(povmap::megb(
  fixed = y ~ x1 + x2, smp_data = M$smp, smp_weights = "wt",
  pop_data = M$pop[, c("dom", "ea", "unit", "x1", "x2", "w")], pop_weights = "w", domains = "dom",
  transformation = "no", mse = TRUE, B = B, na.rm = FALSE, seed = 5, cv_nfold = 5, tune = FALSE,
  gradient_params = list(eta = 0.3, max_depth = 2, subsample = 1, nrounds = 40), ...))

test_that("megb: ea_size with one EA per unit gives the plain EA-term results exactly", {
  M <- .es_data()
  f0 <- suppressMessages(.es_fit(M, ea_noise_var = "s2", ea_id = "ea"))
  f1 <- suppressMessages(.es_fit(M, ea_noise_var = "s2", ea_id = "ea", ea_size = 1e9))
  expect_equal(f1$ind, f0$ind); expect_equal(f1$var, f0$var); expect_equal(f1$CI, f0$CI)
  expect_identical(f1$boot_diag$boot_area_var$ea_term$ea_mode, "pseudo_ea")
  s0 <- suppressMessages(.es_fit(M, ea_noise_var = "s2", ea_id = "ea", uncertainty = "simulation", B = 8))
  s1 <- suppressMessages(.es_fit(M, ea_noise_var = "s2", ea_id = "ea", ea_size = 1e9, uncertainty = "simulation", B = 8))
  expect_equal(s1$var, s0$var); expect_equal(s1$CI, s0$CI)
})

test_that("megb: units larger than EAs, repeated unit ids in the sample, point estimates unchanged", {
  M <- .es_data()
  M2 <- M; M2$smp$ea <- NULL; names(M2$smp)[names(M2$smp) == "unit"] <- "ea"
  M2$pop$ea <- M2$pop$unit
  expect_error(suppressMessages(.es_fit(M2, ea_noise_var = "s2", ea_id = "ea")), "ea_size")
  f_real <- suppressMessages(.es_fit(M, ea_noise_var = "s2", ea_id = "ea", ea_var = 0.05))
  f_unit <- suppressMessages(.es_fit(M2, ea_noise_var = "s2", ea_id = "ea", ea_size = 100, ea_var = 0.05))
  expect_equal(f_unit$ind, f_real$ind)
  et <- f_unit$boot_diag$boot_area_var$ea_term
  expect_equal(et$n_units_pop, length(unique(M$pop$unit)))
  expect_equal(et$n_ea_pop, nrow(M$pop))          # 100 persons per EA row, so m_k = the unit's EA count
  expect_equal(et$n_sampled_ea_matched, nrow(M$smp)); expect_equal(et$n_sampled_ea_unlinked, 0)
  expect_true(all(is.finite(f_unit$var$Mean))); expect_false(isTRUE(all.equal(f_unit$var, f_real$var)))
  # a sample row with no unit in the population is reported
  M3 <- M2; M3$smp$ea[1:3] <- NA
  expect_message(.es_fit(M3, ea_noise_var = "s2", ea_id = "ea", ea_size = 100, ea_var = 0.05), "3 of .* no ea_id match")
  # argument checks
  expect_error(suppressMessages(.es_fit(M2, ea_noise_var = "s2", ea_size = 100)), "needs ea_id")
  expect_error(suppressMessages(.es_fit(M2, ea_noise_var = "s2", ea_id = "ea", ea_size = -1)), "positive")
  expect_error(suppressMessages(.es_fit(M2, ea_noise_var = "s2", ea_id = "ea", ea_size = "x1")), "constant|positive")
})

test_that("megb: ea_count gives the frame's EA counts directly, the same as an exact ea_size", {
  M <- .es_data()
  M2 <- M; M2$smp$ea <- NULL; names(M2$smp)[names(M2$smp) == "unit"] <- "ea"
  M2$pop$ea <- M2$pop$unit
  M2$pop$n_ea <- as.numeric(table(M2$pop$ea)[M2$pop$ea])
  fit2 <- function(...) suppressMessages(suppressWarnings(povmap::megb(
    fixed = y ~ x1 + x2, smp_data = M2$smp, smp_weights = "wt",
    pop_data = M2$pop[, c("dom", "ea", "n_ea", "x1", "x2", "w")], pop_weights = "w", domains = "dom",
    transformation = "no", mse = TRUE, B = 6, na.rm = FALSE, seed = 5, cv_nfold = 5, tune = FALSE,
    gradient_params = list(eta = 0.3, max_depth = 2, subsample = 1, nrounds = 40),
    ea_noise_var = "s2", ea_id = "ea", ea_var = 0.05, ...)))
  f_size  <- fit2(ea_size = 100)
  f_count <- fit2(ea_count = "n_ea")
  expect_equal(f_count$var, f_size$var); expect_equal(f_count$ind, f_size$ind)
  expect_equal(f_count$boot_diag$boot_area_var$ea_term$n_ea_pop, nrow(M2$pop))
  expect_error(fit2(ea_count = "n_ea", ea_size = 100), "not both")
  expect_error(fit2(ea_count = "x1"), "whole numbers")
  M2$pop$n_ea[1] <- M2$pop$n_ea[1] + 1
  expect_error(fit2(ea_count = "n_ea"), "constant")
})
