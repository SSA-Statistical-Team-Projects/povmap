# clip_units (opt-in, named clip until 1.0.8.9034): megb() clips the back-transformed unit predictions to [0, 1] (clip_units = TRUE) or to given bounds before the
# domain means, in the point estimate and in the bootstrap's estimates and truth.
test_that("the clip bounds are resolved", {
  expect_null(povmap:::.megb_resolve_clip(FALSE))
  expect_null(povmap:::.megb_resolve_clip(NULL))
  expect_identical(povmap:::.megb_resolve_clip(TRUE), c(0, 1))
  expect_identical(povmap:::.megb_resolve_clip(c(0.1, 0.9)), c(0.1, 0.9))
  for (bad in list("a", 1, c(1, 0), c(0, NA), NA))
    expect_error(povmap:::.megb_resolve_clip(bad), "clip_units must be")
  expect_identical(formals(povmap::megb)$clip_units, FALSE)
  expect_identical(formals(povmap::megb)$clip, "auto")
})

test_that("a clipped back-transformation keeps the attributes and is not an identity", {
  bt <- povmap:::.megb_make_corrected_bt(0.1, "no")
  attr(bt, "identity") <- TRUE
  attr(bt, "errors") <- "normal"
  cb <- povmap:::.megb_clip_bt(bt, c(0, 1))
  expect_identical(cb(c(-0.2, 0.5, 1.3)), c(0, 0.5, 1))
  expect_identical(cb(c(-0.2, 0.5), c(1, 1)), c(0, 0.5))
  expect_false(attr(cb, "identity"))
  expect_identical(attr(cb, "errors"), "normal")
  expect_identical(attr(cb, "uses_re_var"), attr(bt, "uses_re_var"))
  expect_identical(attr(cb, "unclipped")(c(-0.2, 1.3)), c(-0.2, 1.3))
  # the function carries only what it needs to the bootstrap workers
  expect_setequal(ls(environment(cb), all.names = TRUE), c("bt", "lo", "hi", "keep"))
})

test_that("megb(clip_units = TRUE) clips the unit predictions of a rate, and clip_units = FALSE does not", {
  skip_on_cran(); skip_if_not_installed("xgboost"); skip_if_not_installed("fastmegb")
  set.seed(12)
  D <- 30; n_pop <- 40; n_smp <- 8
  pop <- data.frame(dom = factor(rep(sprintf("d%02d", 1:D), each = n_pop)), x1 = rnorm(D * n_pop), x2 = runif(D * n_pop))
  # a rate close to 0, so that linear unit predictions fall below 0 in some units
  pop$y <- pmin(pmax(0.03 + 0.05 * pop$x1 + rnorm(D, 0, 0.02)[as.integer(pop$dom)] + rnorm(nrow(pop), 0, 0.03), 0), 1)
  smp <- do.call(rbind, lapply(split(pop, pop$dom)[1:24], function(d) d[sample(nrow(d), n_smp), ]))
  gp <- list(eta = 0.3, max_depth = 2, nrounds = 30, nthread = 1)
  fit <- function(clip, mse = FALSE) suppressMessages(suppressWarnings(povmap::megb(
    fixed = y ~ x1 + x2, smp_data = smp, pop_data = pop[, c("dom", "x1", "x2")], domains = "dom", mse = mse, B = 6,
    seed = 3, gradient_params = gp, tune = FALSE, em_maxit = 3, cv_nfold = 4, clip_units = clip, clip = FALSE)))
  m0 <- fit(FALSE); m1 <- fit(TRUE)
  expect_null(m0[["clip_units"]])
  expect_identical(m1$clip_units, c(0, 1))
  expect_identical(m0$n_clipped, c(below = 0L, above = 0L))
  expect_gt(sum(m1$n_clipped), 0)
  expect_true(all(m1$ind$Mean >= 0 & m1$ind$Mean <= 1))
  expect_true(all(m1$ind$Mean >= m0$ind$Mean - 1e-12))   # only predictions below 0 were raised here
  expect_true(any(m1$ind$Mean > m0$ind$Mean))
  # the bootstrap runs with clipping, and its replicate estimates stay in range
  mb <- fit(TRUE, mse = TRUE)
  expect_identical(mb$ind, m1$ind)
  expect_true(all(is.finite(mb$var$Mean)))
})
