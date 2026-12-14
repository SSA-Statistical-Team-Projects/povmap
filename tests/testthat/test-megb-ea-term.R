# boot_truth = "ea" (the default since 14 Dec 2026): the EA term of the bootstrap truth ("J3").

test_that(".megb_ea_sigma2 recovers sigma_a^2 and sigma_u^2 net of known row noise", {
  set.seed(11)
  est <- replicate(10, {
    D <- 300; nd <- sample(1:4, D, TRUE, prob = c(.5, .25, .15, .1)); dom <- rep(seq_len(D), nd); n <- length(dom)
    s2 <- 0.04 / sample(8:20, n, TRUE)
    r <- 0.1 + rnorm(D, sd = sqrt(.002))[dom] + rnorm(n, sd = sqrt(.0015)) + rnorm(n, sd = sqrt(s2))
    unlist(povmap:::.megb_ea_sigma2(r, dom, s2)[c("sigma_a2", "sigma_u2")])
  })
  expect_equal(mean(est["sigma_a2", ]), 0.0015, tolerance = 0.15)
  expect_equal(mean(est["sigma_u2", ]), 0.002, tolerance = 0.15)
})

test_that(".megb_ea_sigma2 gives zero when the rows' noise explains all of the within-area spread", {
  set.seed(3)
  dom <- rep(1:200, each = 3); s2 <- rep(0.01, 600)
  r <- rnorm(200, sd = 0.05)[dom] + rnorm(600, sd = 0.1)
  expect_lt(povmap:::.megb_ea_sigma2(r, dom, s2)$sigma_a2, 0.001)
  expect_error(povmap:::.megb_ea_sigma2(r, dom, -1), "non-negative")
})

test_that("EA draws: variance sigma_a^2, shared with the sample error of a sampled EA, one draw per EA", {
  ea <- povmap:::.megb_ea_setup(0.002, n_pop = 5, pop_ea_id = c(1, 1, 2, 3, 4), smp_ea_id = c(2, NA, 4),
                                pool_sd = sqrt(0.005), corrected_bt = NULL)
  expect_equal(ea$n_ea, 4); expect_equal(ea$n_matched, 2); expect_equal(ea$lambda, 0.4)
  set.seed(2); E <- matrix(rnorm(3 * 20000, sd = sqrt(.005)), 3)
  A <- sapply(1:20000, function(b) povmap:::.megb_ea_draw(ea, E[, b]))
  expect_equal(apply(A, 1, var), rep(0.002, 5), tolerance = 0.05)
  expect_equal(cov(A[3, ], E[1, ]), 0.002, tolerance = 0.05)    # EA 2 is sample row 1
  expect_equal(cov(A[5, ], E[3, ]), 0.002, tolerance = 0.05)    # EA 4 is sample row 3
  expect_lt(abs(cov(A[1, ], E[1, ])), 2e-4)                      # EA 1 is not sampled
  expect_identical(A[1, ], A[2, ])                               # two rows of one EA share its error
  expect_error(povmap:::.megb_ea_setup(0.002, 5, c(1, 1, 2, 3, 4), c(2, 2), 1, NULL), "at most one|one sample row")
})

test_that("EA draws: each sampled EA uses the mean and variance of its own sample errors", {
  set.seed(4); B <- 20000
  E <- rbind(rnorm(B, 0.01, sqrt(0.001)), rnorm(B, 0, sqrt(0.02)))   # two sampled EAs, different spreads
  ea <- povmap:::.megb_ea_setup(0.004, n_pop = 3, pop_ea_id = c(1, 2, 3), smp_ea_id = c(1, 2),
                                pool_sd = 1, corrected_bt = NULL, e_smp = E)
  expect_equal(ea$lam_row, c(1, 0.2), tolerance = 0.05)
  A <- sapply(seq_len(B), function(b) povmap:::.megb_ea_draw(ea, E[, b]))
  expect_equal(apply(A, 1, var), rep(0.004, 3), tolerance = 0.05)
  expect_equal(cov(A[1, ], E[1, ]), 0.001, tolerance = 0.05)   # min(sigma_a^2, v_j)
  expect_equal(cov(A[2, ], E[2, ]), 0.004, tolerance = 0.05)
  expect_equal(mean(A[1, ]), 0, tolerance = 1e-3)               # the pool mean is removed
})

test_that("EA draws without ea_id: every population row is its own EA", {
  ea <- povmap:::.megb_ea_setup(0.01, n_pop = 4, pop_ea_id = NULL, smp_ea_id = NULL, pool_sd = 1, corrected_bt = NULL)
  expect_equal(ea$pop_ea, 1:4); expect_equal(ea$n_matched, 0L)
})

test_that("the back-transformation's variance term drops sigma_a^2 for the truth cells", {
  bt <- povmap:::.megb_make_corrected_bt(0.3, "log")
  ea <- povmap:::.megb_ea_setup(0.1, 3, NULL, NULL, 1, bt); expect_equal(ea$re_shift, -0.1)
  ea <- povmap:::.megb_ea_setup(0.5, 3, NULL, NULL, 1, bt); expect_equal(ea$re_shift, -0.3)
  ea <- povmap:::.megb_ea_setup(0.1, 3, NULL, NULL, 1, povmap:::.megb_make_corrected_bt(0.3, "no")); expect_equal(ea$re_shift, 0)
})

# ---- megb() ----------------------------------------------------------------------------------
testthat::skip_on_cran()
testthat::skip_if_not_installed("fastmegb")

# EA-level data: each population row is a census EA, each sample row a sampled EA with its direct value.
.ea_data <- function(D = 40, seed = 7) {
  set.seed(seed)
  N_d <- sample(c(1, 1, 1, 2, 3, 30), D, TRUE)
  pop <- data.frame(dom = factor(rep(sprintf("d%02d", seq_len(D)), N_d)))
  pop$ea <- sprintf("e%04d", seq_len(nrow(pop)))
  pop$x1 <- rnorm(nrow(pop)); pop$x2 <- runif(nrow(pop)); pop$w <- rpois(nrow(pop), 100) + 20
  pop$y <- 0.5 * pop$x1 + rnorm(D, 0, 0.3)[as.integer(pop$dom)] + rnorm(nrow(pop), 0, 0.3)
  s <- unlist(lapply(split(seq_len(nrow(pop)), pop$dom)[1:30], function(i) i[seq_len(min(length(i), 4))]))
  smp <- pop[s, ]
  smp$m <- sample(8:15, nrow(smp), TRUE); smp$s2 <- 0.2 / smp$m
  smp$y <- smp$y + rnorm(nrow(smp), 0, sqrt(smp$s2)); smp$wt <- runif(nrow(smp), 0.5, 2)
  list(pop = pop, smp = smp)
}
.ea_fit <- function(M, ...) suppressWarnings(povmap::megb(
  fixed = y ~ x1 + x2, smp_data = M$smp, smp_weights = "wt",
  pop_data = M$pop[, c("dom", "ea", "x1", "x2", "w")], pop_weights = "w", domains = "dom",
  transformation = "no", mse = TRUE, B = 6, na.rm = FALSE, seed = 5, cv_nfold = 5,
  gradient_params = list(eta = 0.3, max_depth = 2, subsample = 1, nrounds = 40), ...))

test_that("megb: without ea_noise_var the bootstrap is the old one, with a message", {
  M <- .ea_data()
  expect_message(f0 <- .ea_fit(M), "no EA term")
  f1 <- suppressMessages(.ea_fit(M, boot_truth = "area"))
  expect_identical(f0$boot_truth, "area")
  expect_equal(f0$ind, f1$ind); expect_equal(f0$var, f1$var)
})

test_that("megb: boot_truth = \"ea\" keeps point estimates, raises the MSE of few-EA areas and reports sigma_a^2", {
  M <- .ea_data()
  f_old <- suppressMessages(.ea_fit(M, boot_truth = "area"))
  f_new <- suppressMessages(.ea_fit(M, ea_noise_var = "s2", ea_id = "ea"))
  expect_identical(f_new$boot_truth, "ea")
  expect_equal(f_new$ind, f_old$ind)
  et <- f_new$boot_diag$boot_area_var$ea_term
  expect_identical(et$source, "estimated"); expect_gt(et$sigma_a2, 0)
  expect_equal(et$n_ea_pop, nrow(M$pop)); expect_equal(et$n_sampled_ea_matched, nrow(M$smp))
  # ea_var fixes sigma_a^2; a larger one raises the MSE
  f_big <- suppressMessages(.ea_fit(M, ea_var = 1, ea_id = "ea"))
  expect_identical(f_big$boot_diag$boot_area_var$ea_term$source, "ea_var")
  expect_gt(mean(f_big$var$Mean), mean(f_old$var$Mean))
  expect_error(suppressMessages(.ea_fit(M, ea_noise_var = "nope")), "ea_noise_var")
  expect_error(suppressMessages(.ea_fit(M, ea_noise_var = "s2", ea_id = "zz")), "ea_id")
})
