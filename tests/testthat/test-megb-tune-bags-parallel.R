# The finalists bootstrap on PSOCK workers equals the sequential loop. The workers load the installed povmap.
testthat::skip_if_not_installed("fastmegb")
testthat::skip_if_not("megb_tune_bags" %in% getNamespaceExports("fastmegb"))
test_that("parallel finalists bootstrap is identical to the sequential loop", {
  skip_on_cran()
  skip_if(exists(".__DEVTOOLS__", envir = asNamespace("povmap"), inherits = FALSE), "povmap is loaded from source")
  old <- Sys.getenv("OMP_NUM_THREADS"); Sys.setenv(OMP_NUM_THREADS = "1"); on.exit(Sys.setenv(OMP_NUM_THREADS = old), add = TRUE)
  set.seed(42)
  D <- 30; n_pop <- 25
  pop <- data.frame(dom = factor(rep(sprintf("d%02d", 1:D), each = n_pop)), x1 = rnorm(D * n_pop), x2 = runif(D * n_pop))
  pop$y <- plogis(0.8 * pop$x1 - 0.5 * pop$x2^2 + rnorm(D, 0, 0.3)[as.integer(pop$dom)] + rnorm(nrow(pop), 0, 0.5))
  smp <- do.call(rbind, lapply(split(pop, pop$dom)[1:24], function(d) d[sample(nrow(d), 8), ]))
  fit <- function(cores, tr, bb, tb = "finalists") {
    o <- options(fastmegb.tune_cores = 1); on.exit(options(o))
    suppressMessages(suppressWarnings(povmap::megb(
      fixed = y ~ x1 + x2, smp_data = smp, pop_data = pop[, c("dom", "x1", "x2")], domains = "dom", transformation = tr,
      mse = TRUE, B = 4, bootstrap_cores = cores, seed = 11, n_bag = 2, tune = TRUE, tune_bags = tb, bag_bootstrap = bb,
      em_maxit = 4L, cv_nfold = 4L, gradient_params = list(nrounds = 60, nthread = 1),
      tune_grid = fastmegb::megb_tune_grid(max_depth = c(1, 2, 3), min_child_weight = c(1, 10)))))
  }
  for (tr in c("no", "arcsin")) for (bb in c("rotate", "all")) {
    a <- fit(0, tr, bb); b <- fit(2, tr, bb)
    for (nm in c("ind", "var", "CI")) expect_identical(a[[nm]], b[[nm]], info = paste(nm, tr))
  }
  a <- fit(0, "no", "rotate", "chosen"); b <- fit(2, "no", "rotate", "chosen")
  for (nm in c("ind", "var", "CI")) expect_identical(a[[nm]], b[[nm]], info = paste(nm, "chosen rotate"))
})
