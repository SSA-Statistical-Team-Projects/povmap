# The compiled leaf aggregation (default from 20 Dec 2026) gives the R path (options(povmap.leaves_only.fused = FALSE)) up to
# rounding, and the same result for any thread count.
testthat::skip_if_not_installed("fastmegb")
testthat::skip_if_not("megb_leaf_aggregate" %in% getNamespaceExports("fastmegb"))
test_that("fused leaf aggregation matches the default leaves_only bootstrap", {
  skip_on_cran()
  set.seed(42)
  D <- 30; n_pop <- 25
  pop <- data.frame(dom = factor(rep(sprintf("d%02d", 1:D), each = n_pop)), x1 = rnorm(D * n_pop), x2 = runif(D * n_pop),
                    w = rpois(D * n_pop, 20) + 1)
  pop$y <- 1 + 0.8 * pop$x1 - 0.5 * pop$x2^2 + rnorm(D, 0, 0.3)[as.integer(pop$dom)] + rnorm(nrow(pop), 0, 0.5)
  smp <- do.call(rbind, lapply(split(pop, pop$dom)[1:24], function(d) d[sample(nrow(d), 8), ]))
  fit <- function(fused, th = 1L, bb = NULL) {
    o <- options(povmap.leaves_only.fused = fused, povmap.leaves_only.fused_nthread = th); on.exit(options(o))
    args <- list(fixed = y ~ x1 + x2, smp_data = smp, pop_data = pop[, c("dom", "x1", "x2", "w")], pop_weights = "w",
                 domains = "dom", mse = TRUE, B = 4, seed = 11, n_bag = 3, tune = FALSE, em_maxit = 4L, cv_nfold = 4L,
                 gradient_params = list(nrounds = 60, nthread = 1))
    if (!is.null(bb)) args$bag_bootstrap <- bb
    suppressMessages(suppressWarnings(do.call(povmap::megb, args)))
  }
  for (bb in list(NULL, "rotate")) {
    a <- fit(FALSE, bb = bb); f1 <- fit(TRUE, 1L, bb); f2 <- fit(TRUE, 2L, bb)
    expect_identical(f1$ind, a$ind)
    expect_equal(f1$var, a$var, tolerance = 1e-12); expect_equal(f1$CI, a$CI, tolerance = 1e-12)
    expect_identical(f2$var, f1$var); expect_identical(f2$CI, f1$CI)
  }
})
