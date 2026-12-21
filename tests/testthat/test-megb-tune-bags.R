# megb(tune_bags = "finalists") (20 Dec 2026): each run of the EM gets one of the tuner's finalists, the chosen setting first,
# and the leaves_only bootstrap refreshes every run with its own setting. "chosen" (default) leaves results unchanged.
testthat::skip_if_not_installed("fastmegb")
testthat::skip_if_not("megb_tune_bags" %in% getNamespaceExports("fastmegb"))
tb_data <- function() {
  set.seed(42)
  D <- 30; n_pop <- 25; n_smp <- 8
  pop <- data.frame(dom = factor(rep(sprintf("d%02d", 1:D), each = n_pop)),
                    x1 = rnorm(D * n_pop), x2 = runif(D * n_pop), w = rpois(D * n_pop, 20) + 1)
  u <- rnorm(D, 0, 0.3)
  pop$y <- 1 + 0.8 * pop$x1 - 0.5 * pop$x2^2 + sin(3 * pop$x1) + u[as.integer(pop$dom)] + rnorm(nrow(pop), 0, 0.5)
  smp <- do.call(rbind, lapply(split(pop, pop$dom)[1:24], function(d) d[sample(nrow(d), n_smp), ]))
  smp$wt <- runif(nrow(smp), 0.5, 2)
  list(pop = pop, smp = smp)
}
tb_fit <- function(n_bag, tune_bags = NULL, cores = 0, refit = "leaves_only", leaf = TRUE, bag_bootstrap = NULL) {
  d <- tb_data()
  o <- options(povmap.leaves_only.leaf_aggregate = leaf, fastmegb.tune_cores = 1); on.exit(options(o))
  args <- list(fixed = y ~ x1 + x2, smp_data = d$smp, smp_weights = "wt", pop_data = d$pop[, c("dom", "x1", "x2", "w")],
               pop_weights = "w", domains = "dom", mse = TRUE, B = 4, bootstrap_refit = refit, bootstrap_cores = cores,
               seed = 11, n_bag = n_bag, tune = TRUE, em_maxit = 4L, cv_nfold = 4L,
               gradient_params = list(nrounds = 60, nthread = 1),
               tune_grid = fastmegb::megb_tune_grid(max_depth = c(1, 2, 3), min_child_weight = c(1, 10)))
  if (!is.null(tune_bags)) args$tune_bags <- tune_bags
  if (!is.null(bag_bootstrap)) args$bag_bootstrap <- bag_bootstrap
  suppressMessages(suppressWarnings(do.call(povmap::megb, args)))
}

test_that("tune_bags = \"chosen\" is the default and records the setting of every run", {
  skip_on_cran()
  a <- tb_fit(3)
  b <- tb_fit(3, "chosen")
  for (nm in c("ind", "var", "CI")) expect_identical(a[[nm]], b[[nm]])
  tu <- a$megb_model$tune
  expect_identical(tu$tune_bags, "chosen")
  expect_identical(nrow(tu$bags), 3L)
  expect_true(all(tu$bags$chosen))
  expect_null(a$megb_model$megb_fit$bag_params)
})

test_that("tune_bags = \"finalists\" fits each run with a finalist and the bootstrap follows the runs", {
  skip_on_cran()
  f <- tb_fit(3, "finalists")
  tu <- f$megb_model$tune
  expect_identical(tu$tune_bags, "finalists")
  expect_identical(tu$bags, attr(fastmegb::megb_tune_bags(tu, 3), "settings"))
  bp <- f$megb_model$megb_fit$bag_params
  expect_length(bp, 3L)
  expect_identical(vapply(bp, `[[`, 0, "max_depth"), tu$bags$max_depth)
  expect_true(nrow(f$var) == nrow(f$ind) && all(is.finite(f$var$Mean)) && all(f$var$Mean > 0))
  expect_false(isTRUE(all.equal(f$ind$Mean, tb_fit(3)$ind$Mean)))
  # "all" (the default) refreshes every run in each replicate; "rotate" one run per replicate: same point estimate, different bootstrap
  g <- tb_fit(3, "finalists", bag_bootstrap = "rotate")
  expect_identical(g$ind, f$ind)
  expect_true(all(is.finite(g$var$Mean)) && all(g$var$Mean > 0))
  expect_false(isTRUE(all.equal(g$var, f$var)))
})

test_that("with one run, the finalists bootstrap path gives the default bootstrap", {
  skip_on_cran()
  # n_bag = 1: run 1 is the chosen setting, so the per-run replicate must reproduce the single-run replicate
  for (leaf in c(TRUE, FALSE)) for (bb in c("rotate", "all")) {
    a <- tb_fit(1, "chosen", leaf = leaf)
    f <- tb_fit(1, "finalists", leaf = leaf, bag_bootstrap = bb)
    expect_identical(f$ind, a$ind)
    expect_equal(f$var, a$var, tolerance = 1e-12); expect_equal(f$CI, a$CI, tolerance = 1e-12)
  }
})

test_that("tune_bags = \"finalists\" with the full refit runs every setting in each replicate", {
  skip_on_cran()
  for (bb in c("rotate", "all")) {
    f <- tb_fit(2, "finalists", refit = "full", bag_bootstrap = bb)
    expect_true(nrow(f$var) == nrow(f$ind) && all(is.finite(f$var$Mean)))
  }
})

test_that("bag_bootstrap with tune_bags = \"chosen\": all is the default, first is the old path, rotate and all use the other runs", {
  skip_on_cran()
  expect_identical(tb_fit(3, "chosen")$var, tb_fit(3, "chosen", bag_bootstrap = "all")$var)
  for (leaf in c(TRUE, FALSE)) {
    a <- local({ o <- options(megb.bag_bootstrap = "first"); on.exit(options(o)); tb_fit(3, "chosen", leaf = leaf) })
    f <- tb_fit(3, "chosen", leaf = leaf, bag_bootstrap = "first")
    expect_identical(f$ind, a$ind)
    expect_equal(f$var, a$var, tolerance = 1e-12); expect_equal(f$CI, a$CI, tolerance = 1e-12)
    for (bb in c("rotate", "all")) {
      r <- tb_fit(3, "chosen", leaf = leaf, bag_bootstrap = bb)
      expect_identical(r$ind, a$ind)
      expect_true(all(is.finite(r$var$Mean)) && !isTRUE(all.equal(r$var$Mean, a$var$Mean)))
    }
  }
  # full refit: "rotate" and "first" refit one run (new folds), "all" refits n_bag runs
  a <- tb_fit(2, "chosen", refit = "full", bag_bootstrap = "first")
  r <- tb_fit(2, "chosen", refit = "full", bag_bootstrap = "rotate")
  expect_identical(r$var, a$var)
  g <- tb_fit(2, "chosen", refit = "full", bag_bootstrap = "all")
  expect_true(all(is.finite(g$var$Mean)) && !isTRUE(all.equal(g$var$Mean, a$var$Mean)))
})

test_that("tune_bags = \"finalists\" stops with uncertainty = \"simulation\"", {
  d <- tb_data()
  expect_error(povmap::megb(fixed = y ~ x1 + x2, smp_data = d$smp, pop_data = d$pop, domains = "dom",
                            tune_bags = "finalists", uncertainty = "simulation"), "finalists")
})
