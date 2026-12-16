# Pilot statistics per sample, to test whether they predict the tuned depth and leaf weight.
suppressMessages({library(fastmegb); library(lightgbm)}); source("/tmp/w/designs4.R")
res <- list()
for (des in c("synth_add","synth_int","eusilc_pov","eusilc_log","synth_rare","eusilc_pov_l","synth_int_l")) for (seed in 1:10) {
  D <- make(des, seed); X <- megb_design(D$smp, D$pop, D$cov)$smp
  y <- megb_transformation(D$tr, D$smp[[D$outcome]])$forward(D$smp[[D$outcome]]); dom <- factor(D$smp$dom)
  # one-way ANOVA ICC of y by domain
  nd <- table(dom); k <- length(nd); n <- length(y); n0 <- (n - sum(nd^2) / n) / (k - 1)
  msb <- sum(nd * (tapply(y, dom, mean) - mean(y))^2) / (k - 1); msw <- sum((y - ave(y, dom))^2) / (n - k)
  icc <- max(0, (msb - msw) / n0) / (max(0, (msb - msw) / n0) + msw)
  w <- D$smp$w; kish <- n / (sum(w)^2 / sum(w^2))
  # pilot LightGBM (depth 6, 200 rounds, eta 0.1) on y minus domain mean: informative covariates by gain
  yr <- y - ave(y, dom)
  b <- lgb.train(list(objective = "regression", max_depth = 6, num_leaves = 63, learning_rate = 0.1, min_data_in_leaf = 20,
                      verbose = -1, num_threads = 1), lgb.Dataset(X, label = yr), nrounds = 200)
  imp <- lgb.importance(b); g <- sort(imp$Gain, decreasing = TRUE); cg <- cumsum(g) / sum(g)
  # pilot interaction share: depth-1 vs depth-3 in-sample-free CV error on yr
  cvf <- function(d) { r <- lgb.cv(list(objective = "regression", max_depth = d, num_leaves = 2^d, learning_rate = 0.1,
            min_data_in_leaf = 20, verbose = -1, num_threads = 1), lgb.Dataset(X, label = yr), nrounds = 300, nfold = 5,
            early_stopping_rounds = 10, verbose = -1); r$best_score }
  res[[length(res) + 1]] <- data.frame(design = des, seed = seed, n = n, nbar = n / k, icc = icc, kish_deff = kish,
    n_imp80 = which(cg >= 0.8)[1], n_imp95 = which(cg >= 0.95)[1], ybar = mean(y), sd_y = sd(y),
    cv_gain_d3_vs_d1 = 1 - cvf(3) / cvf(1))
}
p <- do.call(rbind, res); write.csv(p, "/tmp/w/pilot.csv", row.names = FALSE)
print(aggregate(. ~ design, p[, -2], function(z) round(mean(z), 3)))
