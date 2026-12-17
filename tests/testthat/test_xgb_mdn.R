# xgb(bootstrap_method = "mdn"): the residual bootstrap of Merfeld, Dang and Newhouse (2025), as in the replication
# script xgbootstrap_weightedbs.R. The helper is checked against a literal re-implementation of the script's steps,
# and xgb() is checked to use it and to leave the default path unchanged.

src <- readLines(test_path("test_xgb_oof_pools.R"))
eval(parse(text = src[seq_len(grep("^cfg_b <-", src))]))

mdn_hp <- list(nrounds = 15, max_depth = 2, eta = 0.3, min_child_weight = 1, lambda = 1, colsample_bytree = 0.6,
               colsample_bylevel = 1, colsample_bynode = 1, subsample = 0.6)
mdn_fit <- function(d, ...) {
  a <- utils::modifyList(c(list(fixed = y ~ x1 + x2, smp_data = d$smp, smp_weights = "wt", pop_data = d$pop,
                                pop_weights = "npop", domains = "dom", sub_domains = "sub", transformation = "arcsin",
                                bootstrap = TRUE, B = 50, L = 10, seed = 11), mdn_hp), list(...))
  suppressWarnings(suppressMessages(utils::capture.output(res <- do.call(povmap::xgb, a))))
  res
}

## The script's steps, written out as condensed from xgbootstrap_weightedbs.R
paper_boot <- function(sub_hat, pop_sub, pop_area, pop_w, labels, smp_sub, smp_area, smp_w, draw_w, transformation, B) {
  if (transformation == "arcsin") sub_hat <- pmin(pmax(sub_hat, 0), asin(1))
  areas <- unique(pop_area)
  area_hat <- sapply(areas, function(a) weighted.mean(sub_hat[pop_area == a], pop_w[pop_area == a]))
  subs <- unique(smp_sub)
  subarea_direct <- sapply(subs, function(s) weighted.mean(labels[smp_sub == s], smp_w[smp_sub == s]))
  s_areas <- unique(smp_area)
  area_direct <- sapply(s_areas, function(a) weighted.mean(labels[smp_area == a], smp_w[smp_area == a]))
  subarea_residuals <- subarea_direct - sub_hat[match(subs, pop_sub)]
  area_residuals <- area_direct - area_hat[match(s_areas, areas)]
  pop_subarea_d <- sapply(subs, function(s) sum(draw_w[smp_sub == s])); pop_subarea_d <- pop_subarea_d / sum(pop_subarea_d)
  pop_area_d <- sapply(s_areas, function(a) sum(draw_w[smp_area == a])); pop_area_d <- pop_area_d / sum(pop_area_d)
  subarea_residuals <- subarea_residuals - weighted.mean(subarea_residuals, pop_subarea_d)
  area_residuals <- area_residuals - weighted.mean(area_residuals, pop_area_d)
  bs <- matrix(NA, B, length(areas))
  for (j in 1:B) {
    s <- sub_hat + sample(subarea_residuals, length(sub_hat), prob = pop_subarea_d, replace = TRUE)
    ad <- sample(area_residuals, length(areas), prob = pop_area_d, replace = TRUE)
    if (transformation == "arcsin") {
      cell <- sin(pmin(pmax(s + ad[match(pop_area, areas)], 0), asin(1)))^2
      bs[j, ] <- sapply(areas, function(a) weighted.mean(cell[pop_area == a], pop_w[pop_area == a]))
    } else {
      bs[j, ] <- sapply(areas, function(a) weighted.mean(s[pop_area == a], pop_w[pop_area == a])) + ad
    }
  }
  if (transformation == "arcsin") {
    point <- sapply(areas, function(a) weighted.mean(sin(sub_hat[pop_area == a])^2, pop_w[pop_area == a]))
    sh <- point - colMeans(bs)
    lo <- pmax(apply(bs, 2, quantile, .025) + sh, 0); hi <- pmin(apply(bs, 2, quantile, .975) + sh, 1)
  } else {
    point <- area_hat; lo <- apply(bs, 2, quantile, .025); hi <- apply(bs, 2, quantile, .975)
  }
  data.frame(Domain = areas, Mean = point, Lower = lo, Upper = hi, Var = apply(bs, 2, var))
}

test_that("the helper reproduces the script's steps exactly, for \"no\" and \"arcsin\"", {
  d <- make_pool_data()
  set.seed(3)
  pop <- d$pop; smp <- d$smp
  pop$hat_t <- asin(sqrt(plogis(-1 + 0.8 * pop$x1))) + rnorm(nrow(pop), 0, 0.05)
  smp$y_t <- asin(sqrt(smp$y)); smp$dw <- smp$wt * sample(5:15, nrow(smp), replace = TRUE)
  for (tr in c("no", "arcsin")) {
    set.seed(9)
    ref <- paper_boot(pop$hat_t, pop$sub, pop$dom, pop$npop, smp$y_t, smp$sub, smp$dom, smp$wt, smp$dw, tr, B = 40)
    set.seed(9)
    got <- povmap:::.xgb_mdn_bootstrap(
      pop = data.frame(sub = pop$sub, domain = pop$dom, w = pop$npop, hat_t = pop$hat_t),
      smp = data.frame(sub = smp$sub, domain = smp$dom, y_t = smp$y_t, w = smp$wt, dw = smp$dw),
      transformation = tr, B = 40, conf_level = 0.95, weighted_draws = TRUE, domains_out = ref$Domain)$table
    expect_equal(got$Mean, unname(ref$Mean), tolerance = 1e-12)
    expect_equal(got$Lower, unname(ref$Lower), tolerance = 1e-12)
    expect_equal(got$Upper, unname(ref$Upper), tolerance = 1e-12)
    expect_equal(got$Var, unname(ref$Var), tolerance = 1e-12)
  }
})

test_that("xgb(bootstrap_method = \"mdn\") uses the paper's pools and intervals", {
  skip_if_not_installed("xgboost")
  d <- make_pool_data()
  d$smp$dw <- d$smp$wt * 10
  e <- mdn_fit(d, bootstrap_method = "mdn", draw_weights = "dw", weightedBS = TRUE)
  expect_identical(e$bootstrap_method, "mdn")
  expect_true(all(e$CI$Lower <= e$ind$Mean & e$ind$Mean <= e$CI$Upper))
  expect_true(all(e$CI$Lower >= 0 & e$CI$Upper <= 1))
  expect_true(all(e$var$Mean > 0))
  ## the pools are centred on their draw probabilities
  expect_equal(sum(e$mdn_pools$sub$resid * e$mdn_pools$sub$prob), 0, tolerance = 1e-12)
  expect_equal(sum(e$mdn_pools$area$resid * e$mdn_pools$area$prob), 0, tolerance = 1e-12)
  ## the point estimate is the population-weighted mean of the back-transformed, clamped cell predictions
  X <- as.matrix(d$pop[, c("x1", "x2")])
  h <- pmin(pmax(predict(e$model, X), 0), asin(1))
  pt <- tapply(sin(h)^2 * d$pop$npop, d$pop$dom, sum) / tapply(d$pop$npop, d$pop$dom, sum)
  expect_equal(e$ind$Mean, as.numeric(pt[as.character(e$ind$Domain)]), tolerance = 1e-10)
  ## the intervals are wider than those of the default bootstrap with in-sample pools
  e_in <- mdn_fit(d, area_pool = "in_sample", weightedBS = TRUE)
  expect_gt(mean(e$CI$Upper - e$CI$Lower), mean(e_in$CI$Upper - e_in$CI$Lower))
  ## reproducible; weightedBS = FALSE draws with equal probabilities; draw_weights defaults to smp_weights
  expect_identical(mdn_fit(d, bootstrap_method = "mdn", draw_weights = "dw")$CI, e$CI)
  eq <- mdn_fit(d, bootstrap_method = "mdn", weightedBS = FALSE)
  expect_equal(eq$mdn_pools$area$prob, rep(1 / nrow(eq$mdn_pools$area), nrow(eq$mdn_pools$area)))
  ew <- mdn_fit(d, bootstrap_method = "mdn")
  pw <- tapply(d$smp$wt, d$smp$dom, sum)
  expect_equal(ew$mdn_pools$area$prob, as.numeric(pw[ew$mdn_pools$area$domain] / sum(pw)))
  ## area_draw_weight: "population" (the default) is the summed EA draw weight w_j h_j, i.e. the estimated population;
  ## "mdn_legacy" is (sum of design weights w_j) x (sum of sampled households h_j); sub-area draws are unchanged
  set.seed(5); d$smp$hh <- sample(3:12, nrow(d$smp), replace = TRUE); d$smp$dw <- d$smp$wt * d$smp$hh
  ep <- mdn_fit(d, bootstrap_method = "mdn", draw_weights = "dw")
  expect_identical(mdn_fit(d, bootstrap_method = "mdn", draw_weights = "dw", area_draw_weight = "population")$CI, ep$CI)
  pop_a <- tapply(d$smp$wt * d$smp$hh, d$smp$dom, sum)
  expect_equal(ep$mdn_pools$area$prob, as.numeric(pop_a[ep$mdn_pools$area$domain] / sum(pop_a)))
  el <- mdn_fit(d, bootstrap_method = "mdn", draw_weights = "dw", area_draw_weight = "mdn_legacy", draw_households = "hh")
  leg_a <- tapply(d$smp$wt, d$smp$dom, sum) * tapply(d$smp$hh, d$smp$dom, sum)
  expect_equal(el$mdn_pools$area$prob, as.numeric(leg_a[el$mdn_pools$area$domain] / sum(leg_a)))
  expect_equal(el$mdn_pools$sub$prob, ep$mdn_pools$sub$prob)
  expect_equal(sum(el$mdn_pools$area$resid * el$mdn_pools$area$prob), 0, tolerance = 1e-12)
  expect_false(isTRUE(all.equal(el$CI, ep$CI)))
  ## no effect under weightedBS = FALSE
  expect_identical(mdn_fit(d, bootstrap_method = "mdn", weightedBS = FALSE, area_draw_weight = "mdn_legacy",
                           draw_households = "hh")$CI, eq$CI)
  expect_error(mdn_fit(d, area_draw_weight = "mdn_legacy", draw_households = "hh"), "only with bootstrap_method")
  expect_error(mdn_fit(d, bootstrap_method = "mdn", area_draw_weight = "mdn_legacy"), "needs draw_households")
  expect_error(mdn_fit(d, bootstrap_method = "mdn", draw_households = "hh"), "only with area_draw_weight")
  ## transformation "no"
  e_no <- mdn_fit(d, bootstrap_method = "mdn", transformation = "no")
  expect_true(all(e_no$CI$Lower <= e_no$CI$Upper))
})

test_that("the default path is unchanged and the option's limits are enforced", {
  skip_if_not_installed("xgboost")
  d <- make_pool_data()
  e0 <- mdn_fit(d, area_pool = "in_sample")
  e1 <- mdn_fit(d, area_pool = "in_sample", bootstrap_method = "povmap")
  e0$out_call <- e1$out_call <- NULL; e0$model <- e1$model <- NULL
  expect_identical(e1, e0)
  expect_null(e0$bootstrap_method)
  expect_error(mdn_fit(d, bootstrap_method = "mdn", benchmark = "Mean", benchmark_level = "reg"), "no benchmarking")
  expect_error(mdn_fit(d, bootstrap_method = "mdn", bootstrap_type = "case"), "residual bootstrap")
  expect_error(mdn_fit(d, bootstrap_method = "mdn", area_pool = "out_of_fold"), "own residual pools")
  expect_error(mdn_fit(d, bootstrap_method = "mdn", transformation = "log"), "\"no\" and \"arcsin\"")
  expect_error(mdn_fit(d, draw_weights = "wt"), "only with bootstrap_method")
  expect_error(mdn_fit(d, bootstrap_method = "mdn", draw_weights = "nope"), "column of smp_data")
})
