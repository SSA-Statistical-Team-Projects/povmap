# Batched population predictions in the leaves_only bootstrap over the runs of the EM (21 Dec 2026): with a
# back-transformation other than the identity, every replicate predicts every population row, and the batches give the
# same results to the last bit as the replicate-by-replicate predictions (options(povmap.leaves_only.pop_batch = FALSE)).
testthat::skip_if_not_installed("fastmegb")
skip_if_no_batch <- function()
  testthat::skip_if_not("megb_predict_leaf_values" %in% getNamespaceExports("fastmegb"),
                        "fastmegb has no megb_predict_leaf_values()")

pb_data <- function(seed = 7) {
  set.seed(seed); D <- 30; n_pop <- 50; n_smp <- 6
  pop <- data.frame(dom = factor(rep(sprintf("d%02d", 1:D), each = n_pop)), x1 = rnorm(D * n_pop),
                    x2 = runif(D * n_pop), w = rpois(D * n_pop, 20) + 1)
  u <- rnorm(D, 0, 0.3)
  pop$y <- exp(2 + 0.8 * pop$x1 - 0.5 * pop$x2^2 + u[as.integer(pop$dom)] + rnorm(nrow(pop), 0, 0.5))
  smp <- do.call(rbind, lapply(split(pop, pop$dom)[1:20], function(d) d[sample(nrow(d), n_smp), ]))
  smp$wt <- runif(nrow(smp), 0.5, 2)
  list(pop = pop, smp = smp)
}
pb_fit <- function(d, batch, cores = 0, mode = "all", ...) {
  o <- options(povmap.leaves_only.pop_batch = batch); on.exit(options(o))
  suppressMessages(suppressWarnings(povmap::megb(
    fixed = y ~ x1 + x2, smp_data = d$smp, smp_weights = "wt", pop_data = d$pop[, c("dom", "x1", "x2", "w")],
    pop_weights = "w", domains = "dom", transformation = "log", B = 7, bootstrap_cores = cores,
    seed = 11, tune = FALSE, gradient_params = list(eta = 0.3, max_depth = 2, nrounds = 200, nthread = 1),
    em_maxit = 6L, n_bag = 3L, bag_bootstrap = mode, ...)))
}

test_that("batched population predictions give the replicate-by-replicate results to the last bit", {
  skip_on_cran(); skip_if_no_batch()
  d <- pb_data()
  for (mode in c("all", "rotate", "first")) {
    ref <- pb_fit(d, FALSE, mode = mode)
    for (b in list(10L, 3L, 1L)) {
      new <- pb_fit(d, b, mode = mode)
      expect_identical(new$ind, ref$ind)
      expect_identical(new$MSE, ref$MSE)
    }
  }
  # predict_unsampled = "full": the full booster predicts the unsampled areas' rows
  expect_identical(pb_fit(d, 4L, predict_unsampled = "full")$MSE, pb_fit(d, FALSE, predict_unsampled = "full")$MSE)
})

test_that("batched population predictions on parallel workers give the sequential results", {
  skip_on_cran(); skip_if_no_batch()
  skip_if(nzchar(Sys.getenv("POVMAP_SKIP_PARALLEL_TESTS")), "parallel tests skipped")
  d <- pb_data()
  ref <- pb_fit(d, FALSE)
  expect_identical(pb_fit(d, 10L, cores = 2)$MSE, ref$MSE)
  expect_identical(pb_fit(d, FALSE, cores = 2)$MSE, ref$MSE)
})
