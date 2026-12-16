synth <- function(seed, additive, D = 150, n_ea = 60, n_smp_dom = 100, n_smp_ea = 15, p = 20, hh = 8) {
  set.seed(seed); N <- D * n_ea
  X <- matrix(rnorm(N * p), N, p, dimnames = list(NULL, paste0("x", 1:p)))
  dom <- rep(sprintf("d%03d", 1:D), each = n_ea)
  xm <- rnorm(D)[as.integer(factor(dom))]
  eta <- if (additive) -1 + 0.4 * X[, 1] - 0.3 * X[, 2] + 0.2 * X[, 3] + 0.3 * xm
         else -1 + 0.6 * X[, 1] - 0.4 * X[, 2] + 0.3 * xm + 0.4 * X[, 3] * (X[, 4] > 0) + 0.3 * pmax(X[, 5], 0)
  eta <- eta + rnorm(D, 0, 0.3)[as.integer(factor(dom))] + rnorm(N, 0, if (additive) 0.5 else 0.3)
  pop <- data.frame(dom = dom, X, xm = xm, y = rbinom(N, if (additive) hh else 15, plogis(eta)) / (if (additive) hh else 15))
  sdoms <- sort(sample(unique(dom), n_smp_dom))
  smp <- do.call(rbind, lapply(sdoms, function(d) { r <- pop[pop$dom == d, ]; r[sample(nrow(r), n_smp_ea), ] }))
  smp$w <- runif(nrow(smp), 0.5, 2)
  list(smp = smp, pop = pop, outcome = "y", cov = c(paste0("x", 1:p), "xm"), tr = "no",
       truth = tapply(pop$y, pop$dom, mean))
}
data("eusilcA_pop", package = "povmap")
eusilc <- function(seed, what, frac = 0.08) {
  set.seed(seed); pop <- eusilcA_pop; pop$dom <- as.character(pop$district)
  pop$pov <- as.numeric(pop$eqIncome < 0.6 * median(pop$eqIncome))
  doms <- unique(pop$dom); sdoms <- sample(doms, 70)
  smp <- do.call(rbind, lapply(sdoms, function(d) { r <- pop[pop$dom == d, ]; k <- min(nrow(r), max(8, round(nrow(r) * frac)))
    s <- r[sample(nrow(r), k), ]; s$w <- nrow(r) / k; s }))
  cv <- c("eqsize","cash","self_empl","unempl_ben","age_ben","surv_ben","sick_ben","dis_ben","rent","fam_allow","house_allow","cap_inv","tax_adj")
  if (what == "pov") list(smp = smp, pop = pop, outcome = "pov", cov = cv, tr = "no", truth = tapply(pop$pov, pop$dom, mean))
  else list(smp = smp, pop = pop, outcome = "eqIncome", cov = cv, tr = "log", truth = tapply(pop$eqIncome, pop$dom, mean))
}
# Rare binary outcome (about 4 percent), for cases like migration in Colombia.
synth_rare <- function(seed, D = 150, n_ea = 60, n_smp_dom = 100, n_smp_ea = 15, p = 20) {
  set.seed(seed); N <- D * n_ea
  X <- matrix(rnorm(N * p), N, p, dimnames = list(NULL, paste0("x", 1:p)))
  dom <- rep(sprintf("d%03d", 1:D), each = n_ea)
  xm <- rnorm(D)[as.integer(factor(dom))]
  eta <- -3.6 + 0.7 * X[, 1] - 0.5 * X[, 2] + 0.5 * xm + 0.6 * X[, 3] * (X[, 4] > 0) + 0.4 * pmax(X[, 5], 0) +
    rnorm(D, 0, 0.5)[as.integer(factor(dom))]
  pop <- data.frame(dom = dom, X, xm = xm, y = rbinom(N, 1, plogis(eta)))
  sdoms <- sort(sample(unique(dom), n_smp_dom))
  smp <- do.call(rbind, lapply(sdoms, function(d) { r <- pop[pop$dom == d, ]; r[sample(nrow(r), n_smp_ea), ] }))
  smp$w <- runif(nrow(smp), 0.5, 2)
  list(smp = smp, pop = pop, outcome = "y", cov = c(paste0("x", 1:p), "xm"), tr = "no",
       truth = tapply(pop$y, pop$dom, mean))
}
# Larger samples (about 3 times the rows), to test rules that depend on n.
make <- function(design, seed) switch(design, synth_rare = synth_rare(seed),
  synth_int_l = synth(seed, FALSE, n_smp_ea = 45), eusilc_pov_l = eusilc(seed, "pov", frac = 0.24),
  synth_add = synth(seed, TRUE), synth_int = synth(seed, FALSE),
  eusilc_pov = eusilc(seed, "pov"), eusilc_log = eusilc(seed, "log"))
