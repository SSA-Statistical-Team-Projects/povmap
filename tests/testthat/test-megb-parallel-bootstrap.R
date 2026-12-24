testthat::skip_if_not_installed("fastmegb")
# The workers load the installed povmap. Under devtools::test() or testthat::test_local() the main process runs the source tree
# (pkgload), so the build check in .megb_par_init() stops every worker by design. These tests then need the installed package.
skip_if_dev_povmap <- function() {
  dev <- exists(".__DEVTOOLS__", envir = asNamespace("povmap"), inherits = FALSE)   # pkgload's marker, as pkgload::is_dev_package() checks
  testthat::skip_if(dev, "povmap is loaded from source; the PSOCK workers would load the installed build")
}
# bootstrap_cores > 1 with bootstrap_refit = "leaves_only" runs the replicates on a PSOCK cluster. The replicate draws no random numbers, so the
# result must be identical (not just close) to the sequential loop for the same seed. Needs the installed package on the workers.
test_that("parallel leaves_only bootstrap is identical to the sequential loop", {
  skip_on_cran(); skip_if_not_installed("xgboost"); skip_if_not_installed("collapse"); skip_if_not_installed("jsonlite")
  skip_if_not("povmap" %in% rownames(utils::installed.packages())); skip_if_dev_povmap()
  set.seed(42)
  D <- 40; n_pop <- 30; n_smp <- 6
  pop <- data.frame(dom = factor(rep(sprintf("d%02d", 1:D), each = n_pop)),
                    x1 = rnorm(D * n_pop), x2 = runif(D * n_pop), w = rpois(D * n_pop, 20) + 1)
  u <- rnorm(D, 0, 0.3)
  pop$y <- 1 + 0.8 * pop$x1 - 0.5 * pop$x2^2 + u[as.integer(pop$dom)] + rnorm(nrow(pop), 0, 0.5)
  smp <- do.call(rbind, lapply(split(pop, pop$dom)[1:30], function(d) d[sample(nrow(d), n_smp), ]))
  smp$wt <- runif(nrow(smp), 0.5, 2)
  gp <- list(eta = 0.1, max_depth = 3, subsample = 0.8, colsample_bytree = 0.9, nrounds = 60, nthread = 1)
  old <- Sys.getenv("OMP_NUM_THREADS"); Sys.setenv(OMP_NUM_THREADS = "1"); on.exit(Sys.setenv(OMP_NUM_THREADS = old), add = TRUE)
  fit <- function(cores, leaf, tr) {
    o <- options(povmap.leaves_only.leaf_aggregate = leaf); on.exit(options(o))
    suppressMessages(suppressWarnings(povmap::megb(
      fixed = y ~ x1 + x2, smp_data = smp, smp_weights = "wt", pop_data = pop[, c("dom", "x1", "x2", "w")],
      pop_weights = "w", domains = "dom", transformation = tr, mse = TRUE, B = 6, bootstrap_refit = "leaves_only",
      bootstrap_cores = cores, na.rm = FALSE, seed = 11, gradient_params = gp)))
  }
  for (cfg in list(list(TRUE, "no"), list(FALSE, "no"))) {   # leaf aggregation and per-cell prediction
    a <- fit(0, cfg[[1]], cfg[[2]]); b <- fit(2, cfg[[1]], cfg[[2]])
    for (nm in c("ind", "MSE", "var", "CI")) expect_identical(a[[nm]], b[[nm]], info = paste(nm, cfg[[1]], cfg[[2]]))
  }
})

# The configuration of the Nigeria / DRC runs: arcsin with the plain back-transform (no leaf shortcut: per-cell predictions), logit raking to group targets,
# bench_target = "truth", boot_area_var = "centred" and boot_synthetic = TRUE.
test_that("parallel leaves_only bootstrap is identical for arcsin plain, logit raking, truth target, centred area variance and boot_synthetic", {
  skip_on_cran(); skip_if_not_installed("xgboost"); skip_if_not_installed("collapse"); skip_if_not_installed("jsonlite")
  skip_if_not("povmap" %in% rownames(utils::installed.packages())); skip_if_dev_povmap()
  set.seed(43)
  D <- 40; n_pop <- 30; n_smp <- 6
  dom <- factor(rep(sprintf("d%02d", 1:D), each = n_pop))
  pop <- data.frame(dom = dom, x1 = rnorm(D * n_pop), x2 = runif(D * n_pop), w = rpois(D * n_pop, 20) + 1)
  pop$grp <- paste0("g", (as.integer(pop$dom) - 1) %/% 10 + 1)                       # four benchmark groups of ten domains
  u <- rnorm(D, 0, 0.3)
  pop$y <- stats::plogis(-0.3 + 0.7 * pop$x1 - 0.5 * pop$x2 + u[as.integer(pop$dom)] + rnorm(nrow(pop), 0, 0.3))
  sampled <- sprintf("d%02d", c(1:8, 11:18, 21:28, 31:38))                           # eight unsampled domains, two in each group
  smp <- do.call(rbind, lapply(split(pop, pop$dom)[sampled], function(d) d[sample(nrow(d), n_smp), ]))
  smp$wt <- runif(nrow(smp), 0.5, 2)
  bm <- vapply(split(smp, smp$grp), function(d) stats::weighted.mean(d$y, d$wt), 0)
  gp <- list(eta = 0.1, max_depth = 3, subsample = 0.8, colsample_bytree = 0.9, nrounds = 60, nthread = 1)
  old <- Sys.getenv("OMP_NUM_THREADS"); Sys.setenv(OMP_NUM_THREADS = "1"); on.exit(Sys.setenv(OMP_NUM_THREADS = old), add = TRUE)
  fit <- function(cores) suppressMessages(suppressWarnings(povmap::megb(
    fixed = y ~ x1 + x2, smp_data = smp, smp_weights = "wt", pop_data = pop[, c("dom", "x1", "x2", "w", "grp")], pop_weights = "w", domains = "dom",
    transformation = "arcsin", arcsin_backtransform = "plain", mse = TRUE, B = 6, bootstrap_refit = "leaves_only", bootstrap_cores = cores, na.rm = FALSE,
    seed = 11, gradient_params = gp, benchmark = bm, benchmark_type = "logit_raking", benchmark_level = "grp", bench_target = "truth", perturb_benchmark = FALSE,
    benchmark_target_se = setNames(rep(0.03, length(bm)), names(bm)), boot_area_var = "centred", boot_synthetic = TRUE)))
  a <- fit(0); b <- fit(2)
  for (nm in c("ind", "ind_bench", "var", "var_bench", "CI", "CI_bench", "boot_diag")) expect_identical(a[[nm]], b[[nm]], info = nm)
  expect_false(is.null(a$boot_diag$synthetic))                                        # boot_synthetic was in effect
})

test_that("the parallel bootstrap reports failed replicates and refuses a worker with a different build", {
  skip_on_cran(); skip_if_not("povmap" %in% rownames(utils::installed.packages()))
  # a worker that loaded another povmap / xgboost than the main process stops the call (checked without a cluster: the worker-side check is a plain function)
  id <- povmap:::.megb_pkg_id()
  expect_null(povmap:::.megb_par_init(NULL, id))
  expect_error(povmap:::.megb_par_init(NULL, modifyList(id, list(povmap_version = "0.0.0"))), "different build")
  expect_error(povmap:::.megb_par_init(NULL, modifyList(id, list(remote_sha = "deadbeef"))), "different build")
  expect_error(povmap:::.megb_par_init(NULL, modifyList(id, list(povmap_lib = "Z:/elsewhere"))), "different build")
  expect_error(povmap:::.megb_par_init(NULL, modifyList(id, list(fastmegb_lib = "Z:/elsewhere"))), "different build")
  expect_error(povmap:::.megb_par_init(NULL, modifyList(id, list(lightgbm_version = "0.0.1"))), "different build")
  skip_if_dev_povmap()
  # replicates that come back empty are counted and their messages returned in a warning (here every replicate fails: the state sent to the worker is empty)
  old <- Sys.getenv("OMP_NUM_THREADS"); Sys.setenv(OMP_NUM_THREADS = "1"); on.exit(Sys.setenv(OMP_NUM_THREADS = old), add = TRUE)
  S <- list(y_star_smp = matrix(1, 3, 3), opt_em = FALSE, MaxIterations = 1L)
  expect_warning(res <- povmap:::.megb_leaf_rep_parallel(3L, S, 1L), "3 of 3 replicates failed on the workers.*leaf EM failed at iter")
  expect_length(res, 3L)
  expect_true(all(vapply(res, function(r) is.null(r$Mean_boot) && is.null(r$fail), NA)))   # the failure text is not left in the replicate lists
})

# bootstrap_refit = "full" refits every replicate, and the refit draws random numbers (the cross-validation folds). Each replicate has its own seed,
# drawn from `seed`, so the sequential loop and any number of workers give identical results.
test_that("the full-refit bootstrap does not depend on bootstrap_cores", {
  skip_on_cran(); skip_if_not_installed("xgboost"); skip_if_not_installed("furrr")
  skip_if_not("povmap" %in% rownames(utils::installed.packages()))
  set.seed(44)
  D <- 24; n_pop <- 25; n_smp <- 6
  pop <- data.frame(dom = factor(rep(sprintf("d%02d", 1:D), each = n_pop)), x1 = rnorm(D * n_pop), x2 = runif(D * n_pop))
  pop$y <- 1 + 0.8 * pop$x1 - 0.5 * pop$x2^2 + rnorm(D, 0, 0.3)[as.integer(pop$dom)] + rnorm(nrow(pop), 0, 0.5)
  smp <- do.call(rbind, lapply(split(pop, pop$dom)[1:20], function(d) d[sample(nrow(d), n_smp), ]))
  gp <- list(eta = 0.3, max_depth = 2, subsample = 0.8, nrounds = 20, nthread = 1)
  old <- Sys.getenv("OMP_NUM_THREADS"); Sys.setenv(OMP_NUM_THREADS = "1"); on.exit(Sys.setenv(OMP_NUM_THREADS = old), add = TRUE)
  fit <- function(cores) suppressMessages(suppressWarnings(povmap::megb(
    fixed = y ~ x1 + x2, smp_data = smp, pop_data = pop[, c("dom", "x1", "x2")], domains = "dom", mse = TRUE, B = 3,
    bootstrap_refit = "full", bootstrap_cores = cores, seed = 5, gradient_params = gp, tune = FALSE, em_maxit = 3, cv_nfold = 4)))
  a <- fit(0); b <- fit(2); c3 <- fit(3)
  for (nm in c("ind", "var", "CI")) {
    expect_identical(a[[nm]], b[[nm]], info = nm)
    expect_identical(b[[nm]], c3[[nm]], info = nm)
  }
  # the replicate seeds are fixed by seed, and the helper leaves the caller's random number state as it was
  s <- povmap:::.megb_replicate_seeds(5, 3)
  expect_identical(s, povmap:::.megb_replicate_seeds(5, 3))
  set.seed(2); st <- .Random.seed; invisible(povmap:::.megb_with_seed(9, runif(2))); expect_identical(.Random.seed, st)
})

# boot_var_model = "predicted" runs the bootstrap twice, the first time for the refitting variance (refit_var in mse_megb()).
test_that("parallel leaves_only bootstrap is identical with boot_var_model = \"predicted\"", {
  skip_on_cran(); skip_if_not_installed("lightgbm")
  skip_if_not("povmap" %in% rownames(utils::installed.packages())); skip_if_dev_povmap()
  set.seed(5); D <- 30; P <- data.frame(dom = rep(sprintf("d%02d", 1:D), each = 12)); n <- nrow(P)
  P$ea <- seq_len(n); P$x1 <- rnorm(n); P$x2 <- rnorm(n)
  P$p <- plogis(-1.5 + 0.8 * P$x1 + rnorm(D, 0, 0.4)[rep(1:D, each = 12)] + rnorm(n, 0, 0.5))
  S <- P[P$dom <= "d24" & rep(1:12, D) <= 5, ]; S$y <- rbinom(nrow(S), 12, S$p) / 12
  S$s2 <- mean(S$y * (1 - S$y)) / 11
  fit <- function(cores, bags) suppressMessages(suppressWarnings(povmap::megb(
    y ~ x1 + x2, smp_data = S, pop_data = P[, c("dom", "ea", "x1", "x2")], domains = "dom", mse = TRUE, B = 12,
    tune = FALSE, n_bag = 2, bag_bootstrap = bags, ea_noise_var = "s2", ea_id = "ea", boot_var_model = "predicted",
    bootstrap_cores = cores, seed = 11)))
  for (bags in c("first", "all")) {
    a <- fit(0, bags); b <- fit(2, bags)
    for (nm in c("ind", "MSE", "var", "CI")) expect_identical(a[[nm]], b[[nm]], info = paste(nm, bags))
    expect_identical(a$boot_diag$boot_area_var$refit_var, b$boot_diag$boot_area_var$refit_var)
  }
})
