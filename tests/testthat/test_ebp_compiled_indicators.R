# ebp's standard indicators in compiled code (R/ebp_indicators_compiled.R, src/ebp_indicators.cpp)
# give the same numbers, to the last bit, as the R functions of framework_ebp().

# The R functions of framework_ebp()'s indicator_list (non data.table version).
.ref_ind <- list(
  Mean = function(y, pop_weights, threshold) t(weighted.mean(y, pop_weights)),
  Head_Count = function(y, pop_weights, threshold) t(weighted.mean(y < threshold, pop_weights)),
  Poverty_Gap = function(y, pop_weights, threshold)
    sum((1 - (y[y < threshold]/threshold)) * pop_weights[y < threshold]) / sum(pop_weights),
  Poverty_Severity = function(y, pop_weights, threshold)
    sum((1 - y[y < threshold]/threshold)^2 * pop_weights[y < threshold]) / sum(pop_weights),
  Gini = function(y, pop_weights, threshold) {
    n <- length(y); pop_weights <- pop_weights[order(y)]; y <- sort(y)
    auc <- sum((cumsum(c(0, (y * pop_weights)[1:(n-1)])) + ((y * pop_weights) / 2)) * pop_weights)
    auc <- (auc / sum(pop_weights)) / sum((y * pop_weights))
    1 - (2* auc)
  },
  Quintile_Share = function(y, pop_weights, threshold) {
    quant14 <- povmap:::wtd.quantile(x = y, weights = pop_weights, probs = c(0.2, 0.8))
    iq1 <- y <= quant14[1]; iq4 <- y > quant14[2]
    t((sum(pop_weights[iq4] * y[iq4]) / sum(pop_weights[iq4])) / (sum(pop_weights[iq1] * y[iq1]) / sum(pop_weights[iq1])))
  },
  Minimum = function(y, pop_weights, threshold) t(min(y)),
  Maximum = function(y, pop_weights, threshold) t(max(y)),
  Quantiles = function(y, pop_weights, threshold) {
    if (length(unique(pop_weights)) == 1 & 1 %in% unique(pop_weights)) t(quantile(x = y, probs = c(0.05, .10, .25, .5, .75, .9, 0.95)))
    else t(povmap:::wtd.quantile(x = y, weights = pop_weights, probs = c(0.05, .10, .25, .5, .75, .9, 0.95)))
  })

.ref_all <- function(y, f, w, thr) {
  unname(matrix(unlist(lapply(.ref_ind, function(g) matrix(unlist(mapply(y = split(y, f), pop_weights = split(w, f), g,
    MoreArgs = list(threshold = thr), SIMPLIFY = FALSE)), nrow = nlevels(f), byrow = TRUE))), nrow = nlevels(f)))
}
.cpp_all <- function(y, f, w, thr) {
  fw <- list(indicator_list = .ref_ind, indicator_names = povmap:::.mc_ind_names, threshold = thr)
  K <- povmap:::.mc_compiled_setup(fw, f, w, split(w, f))
  unname(povmap:::.mc_compiled_ind(y, K))
}

test_that("the compiled indicators equal the R functions to the last bit", {
  set.seed(3)
  for (rep in 1:12) {
    sizes <- c(1, 1, 2, 3, 5, sample(10:400, 40, TRUE))
    f <- factor(rep(sprintf("d%02d", seq_along(sizes)), sizes))
    n <- length(f)
    y <- exp(rnorm(n, 9, 1))
    if (rep %% 3 == 0) y <- round(y, -3)                       # ties in y
    w <- switch(rep %% 4 + 1, rep(1, n), runif(n, 0.5, 3), round(runif(n, 0.5, 4)), rep(c(1, 2), length.out = n))
    if (rep %% 4 == 0) w[f %in% levels(f)[1:10]] <- 1          # unit weights in some domains only
    if (rep %% 5 == 0) w[f == levels(f)[7]] <- 0               # a domain without weight
    thr <- unname(quantile(y, 0.3))
    a <- suppressWarnings(.ref_all(y, f, w, thr)); b <- .cpp_all(y, f, w, thr)
    expect_identical(b, a)
  }
})

test_that("the compiled path steps aside where it does not apply", {
  f <- factor(c("a", "a", "b")); w <- c(1, 1, 1)
  fw <- list(indicator_list = .ref_ind, indicator_names = povmap:::.mc_ind_names, threshold = 1)
  expect_false(is.null(povmap:::.mc_compiled_setup(fw, f, w, split(w, f))))
  fw_c <- fw; fw_c$indicator_list$My <- function(y, pop_weights, threshold) 1
  fw_c$indicator_names <- c(fw$indicator_names, "My")
  expect_null(povmap:::.mc_compiled_setup(fw_c, f, w, split(w, f)))
  expect_null(povmap:::.mc_compiled_setup(fw, factor(c("a", "a", "b"), levels = c("a", "b", "c")), w, split(w, f)))
  K <- povmap:::.mc_compiled_setup(fw, f, w, split(w, f))
  expect_null(povmap:::.mc_compiled_ind(c(1, NA, 2), K))
  withr::local_options(povmap.mc_compiled = FALSE)
  expect_null(povmap:::.mc_compiled_setup(fw, f, w, split(w, f)))
})

test_that("ebp() gives the same results with the compiled indicators", {
  skip_on_cran()
  data("eusilcA_smp", package = "povmap", envir = environment())
  data("eusilcA_pop", package = "povmap", envir = environment())
  pop <- eusilcA_pop; smp <- eusilcA_smp
  set.seed(5); pop$pw <- round(runif(nrow(pop), 0.5, 4), 1); smp$pw <- 1
  fit <- function(...) suppressWarnings(suppressMessages(ebp(fixed = eqIncome ~ gender + eqsize + cash + self_empl,
    pop_data = pop, pop_domains = "district", smp_data = smp, smp_domains = "district", L = 3, B = 2, MSE = TRUE,
    seed = 1, ...)))
  for (args in list(list(), list(weights = "weight", transformation = "log"), list(pop_weights = "pw"),
                    list(custom_indicator = list(my_max = function(y, pop_weights, threshold) max(y))))) {
    on <- do.call(fit, args)
    off <- withr::with_options(list(povmap.mc_compiled = FALSE), do.call(fit, args))
    expect_identical(on$ind, off$ind)
    expect_identical(on$MSE, off$MSE)
  }
})
