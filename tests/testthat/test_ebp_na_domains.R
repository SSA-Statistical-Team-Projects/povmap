# ebp() checks that sample domains are in the population on the rows it uses, after na.rm drops rows with missing values.

withr::local_seed(1, .rng_kind = "Mersenne-Twister", .rng_normal_kind = "Inversion", .rng_sample_kind = "Rejection")
dat <- ebp_opts_data()

run_na <- function(smp, pop = dat$pop, ...) {
  out <- NULL
  utils::capture.output(out <- suppressMessages(ebp(
    fixed = y ~ x1 + x2, pop_data = pop, pop_domains = "dom", smp_data = smp, smp_domains = "dom",
    weights = "w", weights_type = "gls", transformation = "log", L = 5, threshold = 2.5, seed = 7, ...)))
  out
}

test_that("a sample row in a domain outside the population is dropped by na.rm when it has missing values", {
  extra <- dat$smp[1:2, ]; extra$dom <- 999; extra$x1 <- NA
  r_extra <- run_na(rbind(dat$smp, extra), na.rm = TRUE)
  r <- run_na(dat$smp, na.rm = TRUE)
  expect_identical(r_extra$ind, r$ind)
})

test_that("a complete sample row in a domain outside the population still stops the call", {
  extra <- dat$smp[1, ]; extra$dom <- 999
  expect_error(run_na(rbind(dat$smp, extra), na.rm = TRUE), "not contained in the population")
  expect_error(run_na(rbind(dat$smp, extra), na.rm = FALSE), "not contained in the population")
})

test_that("a sample domain whose population rows all have missing covariates stops the call", {
  pop <- dat$pop; pop$x1[pop$dom == 1] <- NA
  expect_error(run_na(dat$smp, pop = pop, na.rm = TRUE), "after rows with missing values are removed")
})
