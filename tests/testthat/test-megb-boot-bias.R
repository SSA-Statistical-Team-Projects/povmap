testthat::skip_if_not_installed("fastmegb")
# megb() returns the bootstrap bias of each area. With transformation = "no", the "mse" summary is the mean squared
# error of the replicates, so it must equal the variance of the centred errors (divisor B) plus the squared bias.
test_that("megb returns the bootstrap bias, and mse = var + bias^2", {
  skip_on_cran(); skip_if_not_installed("xgboost")
  set.seed(45)
  D <- 30; n_pop <- 25; n_smp <- 6
  pop <- data.frame(dom = factor(rep(sprintf("d%02d", 1:D), each = n_pop)), x1 = rnorm(D * n_pop), x2 = runif(D * n_pop))
  pop$y <- 1 + 0.8 * pop$x1 - 0.5 * pop$x2^2 + rnorm(D, 0, 0.3)[as.integer(pop$dom)] + rnorm(nrow(pop), 0, 0.5)
  smp <- do.call(rbind, lapply(split(pop, pop$dom)[1:24], function(d) d[sample(nrow(d), n_smp), ]))
  gp <- list(eta = 0.3, max_depth = 2, nrounds = 20, nthread = 1)
  fit <- function(type) suppressMessages(suppressWarnings(povmap::megb(
    fixed = y ~ x1 + x2, smp_data = smp, pop_data = pop[, c("dom", "x1", "x2")], domains = "dom", mse = TRUE, B = 8,
    mse_type = type, seed = 3, gradient_params = gp, tune = FALSE, em_maxit = 3, cv_nfold = 4)))
  a <- fit("var"); b <- fit("mse")
  expect_s3_class(a$boot_bias, "data.frame")
  expect_named(a$boot_bias, c("Domain", "Bias", "Bias_se"))
  expect_setequal(a$boot_bias$Domain, as.character(a$ind$Domain))
  expect_true(all(is.finite(a$boot_bias$Bias)) && all(a$boot_bias$Bias_se >= 0))
  expect_identical(a$boot_bias, b$boot_bias)              # the bias does not depend on mse_type
  B <- 8
  v <- a$var$Mean[match(a$boot_bias$Domain, a$var$Domain)]
  m <- b$var$Mean[match(a$boot_bias$Domain, b$var$Domain)]
  expect_equal(m, v * (B - 1) / B + a$boot_bias$Bias^2, tolerance = 1e-8)
  expect_null(suppressMessages(suppressWarnings(povmap::megb(
    fixed = y ~ x1 + x2, smp_data = smp, pop_data = pop[, c("dom", "x1", "x2")], domains = "dom", mse = FALSE,
    seed = 3, gradient_params = gp, tune = FALSE, em_maxit = 3, cv_nfold = 4)))$boot_bias)
})
