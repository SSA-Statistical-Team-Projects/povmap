# Synthetic data for the ebp error-option tests: log-normal welfare with skewed household errors,
# 40 areas of 200 households, 32 of them sampled with 12 households each, and unequal weights.
ebp_opts_data <- function(seed = 1, D = 40, Ns = 200, ns = 12, unsampled = 8) {
  set.seed(seed)
  dom <- rep(seq_len(D), each = Ns)
  x1 <- rnorm(D * Ns); x2 <- rbinom(D * Ns, 1, 0.4)
  u <- rnorm(D, 0, 0.3)
  e <- (rchisq(D * Ns, 4) - 4) / sqrt(8) * 0.5
  y <- exp(1 + 0.5 * x1 + 0.3 * x2 + u[dom] + e)
  pop <- data.frame(dom = dom, x1 = x1, x2 = x2, y = y)
  idx <- unlist(lapply(seq_len(D - unsampled), function(d) sample(which(dom == d), ns)))
  smp <- pop[idx, ]
  smp$w <- runif(nrow(smp), 1, 3)
  list(pop = pop[, c("dom", "x1", "x2")], smp = smp)
}

ebp_opts_run <- function(dat, L = 20, ...) {
  out <- NULL
  utils::capture.output(out <- suppressMessages(ebp(
    fixed = y ~ x1 + x2, pop_data = dat$pop, pop_domains = "dom",
    smp_data = dat$smp, smp_domains = "dom", weights = "w", weights_type = "gls",
    transformation = "log", L = L, threshold = 2.5, seed = 7, ...)))
  out
}
