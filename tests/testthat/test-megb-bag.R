# megb(n_bag = ): bagging over the cross-validation folds (fastmegb megb_control(n_bag = )).
# The point estimate averages the runs of the EM. The bootstrap is built on the first run only:
# leaves_only refreshes its trees and the full refit fits one run per replicate.
testthat::skip_if_not_installed("fastmegb")
skip_if_no_bag <- function()
  testthat::skip_if_not("n_bag" %in% names(formals(fastmegb::megb_control)), "fastmegb has no n_bag")

bag_data <- function(seed = 42) {
  set.seed(seed); D <- 36; n_pop <- 40; n_smp <- 6
  pop <- data.frame(dom = factor(rep(sprintf("d%02d", 1:D), each = n_pop)), x1 = rnorm(D * n_pop),
                    x2 = runif(D * n_pop), w = rpois(D * n_pop, 20) + 1)
  u <- rnorm(D, 0, 0.3)
  pop$y <- 2 + 0.8 * pop$x1 - 0.5 * pop$x2^2 + u[as.integer(pop$dom)] + rnorm(nrow(pop), 0, 0.5)
  smp <- do.call(rbind, lapply(split(pop, pop$dom)[1:28], function(d) d[sample(nrow(d), n_smp), ]))
  smp$wt <- runif(nrow(smp), 0.5, 2)
  list(pop = pop, smp = smp)
}
bag_fit <- function(d, n_bag, refit = "leaves_only", tr = "no", B = 4, leaf = TRUE, mse = TRUE, ...) {
  o <- options(povmap.leaves_only.leaf_aggregate = leaf); on.exit(options(o))
  suppressMessages(suppressWarnings(povmap::megb(
    fixed = y ~ x1 + x2, smp_data = d$smp, smp_weights = "wt", pop_data = d$pop[, c("dom", "x1", "x2", "w")],
    pop_weights = "w", domains = "dom", transformation = tr, mse = mse, B = B, bootstrap_refit = refit,
    na.rm = FALSE, seed = 11, gradient_params = list(eta = 0.3, max_depth = 2, nrounds = 200, nthread = 1),
    em_maxit = 6L, n_bag = n_bag, ...)))
}

test_that("n_bag is validated, defaults to the option, and needs a fastmegb engine", {
  skip_on_cran(); skip_if_no_bag()
  expect_identical(formals(povmap::megb)$n_bag, quote(getOption("megb.n_bag", 5L)))
  d <- bag_data()
  expect_error(bag_fit(d, 0, mse = FALSE), "n_bag")
  skip_if_not_installed("catboost")
  expect_error(bag_fit(d, 2, mse = FALSE, gbm_engine = "catboost"), "xgboost.*only")
})

test_that("the point estimate averages every run of the EM", {
  skip_on_cran(); skip_if_no_bag()
  d <- bag_data()
  r <- bag_fit(d, 3, mse = FALSE)
  f <- r$megb_model$megb_fit
  expect_length(f$bag_iterations, 3L)
  X <- data.matrix(d$pop[, c("x1", "x2")])
  p <- predict(f, X, as.character(d$pop$dom), sampled = "crossfit", unsampled = "foldmean")
  m <- tapply(p$pred * d$pop$w, d$pop$dom, sum) / tapply(d$pop$w, d$pop$dom, sum)
  expect_equal(r$ind$Mean, as.numeric(m[r$ind$Domain]), tolerance = 1e-10)
  r1 <- bag_fit(d, 1, mse = FALSE)
  expect_false(isTRUE(all.equal(r$ind$Mean, r1$ind$Mean)))
})

test_that("every bootstrap path runs with n_bag > 1, and leaf aggregation equals per-cell prediction", {
  skip_on_cran(); skip_if_no_bag()
  d <- bag_data()
  leaf <- bag_fit(d, 3, leaf = TRUE)
  f <- leaf$megb_model$megb_fit
  first <- f$members[f$member_bags == 1L]
  expect_identical(leaf$megb_model$oof_prediction, first[[length(first)]]$oof)
  cell <- bag_fit(d, 3, leaf = FALSE)
  expect_equal(leaf$ind, cell$ind)
  expect_equal(leaf$var, cell$var, tolerance = 1e-6)
  expect_true(all(is.finite(leaf$var$Mean)))
  one <- bag_fit(d, 1)
  expect_false(isTRUE(all.equal(leaf$var$Mean, one$var$Mean)))
  lg <- bag_fit(d, 3, tr = "log")
  expect_true(all(is.finite(lg$var$Mean)))
  full <- bag_fit(d, 3, refit = "full", B = 2)
  expect_equal(full$ind, leaf$ind)          # one point fit, whatever the bootstrap
  expect_true(all(is.finite(full$var$Mean)))
  lmm <- bag_fit(d, 3, refit = "lmm_only", B = 2)
  expect_true(all(is.finite(lmm$var$Mean)))
})

test_that("the bagged leaves_only bootstrap gives the same result on 2 workers", {
  skip_on_cran(); skip_if_no_bag()
  d <- bag_data()
  s <- bag_fit(d, 2, B = 3)
  p <- bag_fit(d, 2, B = 3, bootstrap_cores = 2)
  expect_equal(p$var, s$var, tolerance = 1e-10)
})
