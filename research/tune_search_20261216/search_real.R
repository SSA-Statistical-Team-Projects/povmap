# Real-fit test of continuous search spaces for megb tuning (Dec 16).
# For each (design, seed) the outer folds and fit seeds are those of megb_tune(seed = seed),
# so scores are on the same footing as the tune49.R full-grid runs of the same sample, and
# the grid strategies (halving on 36 or 49 settings) can be taken from the replay.
# Two continuous searches over max_depth (whole numbers 1 to 12) and min_child_weight
# (log scale, 1 to min(3000, rows / 3)), each scored on split 1, then the reference and the
# 5 best on split 2, chosen by the reference rule of megb_tune:
#   bo:   Bayesian optimisation, GP (Matern 5/2 with nugget) + expected improvement,
#         6 starting settings (reference, 4 corners, centre), then one at a time to 16.
#   rand: 20 random settings plus the reference.
# The true accuracy of each pick comes from an untuned megb_sae fit (n_bag 1), as in tune49.R.
# Usage: Rscript --no-init-file search_real.R <lib or -> <outdir> <designs comma-separated> <seeds e.g. 1:5>
args <- commandArgs(TRUE); lib <- args[1]; out <- args[2]
designs <- strsplit(args[3], ",")[[1]]; seeds <- eval(parse(text = args[4]))
if (!is.na(lib) && lib != "-") .libPaths(c(strsplit(lib, ";")[[1]], .libPaths()))
suppressMessages({library(fastmegb); library(DiceKriging)})
dir.create(out, showWarnings = FALSE, recursive = TRUE)
cat("fastmegb", format(packageVersion("fastmegb")), "from", find.package("fastmegb"),
    "| lightgbm", format(packageVersion("lightgbm")), "\n")
here <- dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
eval(parse(text = readLines(file.path(here, "designs.R"))))

K <- 5L; NSPLIT <- 2L; DMAX <- 12
ref <- c(max_depth = 2, min_child_weight = 10)

setup <- function(D, seed) {
  X <- megb_design(D$smp, D$pop, D$cov)$smp
  y <- megb_transformation(D$tr, D$smp[[D$outcome]])$forward(D$smp[[D$outcome]])
  dom <- as.character(D$smp$dom); w <- D$smp$w; doms <- sort(unique(dom))
  set.seed(seed)   # as in megb_tune: the folds come first from set.seed(seed)
  folds <- vapply(seq_len(NSPLIT), function(i) sample(rep_len(seq_len(K), length(doms))), integer(length(doms)))
  folds <- matrix(folds, nrow = length(doms), dimnames = list(doms, NULL))
  control <- megb_control(); control$keep_fold_models <- TRUE; control$n_bag <- 1L
  n_train <- min(vapply(seq_len(NSPLIT), function(sp) min(vapply(seq_len(K), function(k) sum(folds[, sp] != k), 0L)), 0L))
  if (control$cv_folds == "domain" && control$cv_nfold > n_train) control$cv_nfold <- n_train
  list(y = y, X = X, domain = dom, w = w, weights = w, params = megb_params(), control = control,
       folds = folds, seed = seed, one_thread = TRUE, doms = doms,
       dmean = tapply(w * y, dom, sum) / tapply(w, dom, sum), n_d = as.numeric(table(dom)[doms]))
}
# Weighted squared errors of held-out domain means for one setting on one split
# (5 fits), exactly as megb_tune's .tune_task computes them.
eval_split <- function(td, cfg, sp) {
  td$grid <- as.data.frame(as.list(cfg)); se <- setNames(numeric(length(td$doms)), td$doms); secs <- 0
  td$tasks <- data.frame(fold = seq_len(K), split = sp, config = 1L)
  for (i in seq_len(K)) {
    r <- fastmegb:::.tune_task(i, td); pm <- r$pm
    se[names(pm)] <- (pm - td$dmean[names(pm)])^2 * td$n_d[match(names(pm), td$doms)]; secs <- secs + r$secs
  }
  list(se = se, secs = secs)
}
pick_ref <- function(SE, n_d) {   # SE: domains x candidates x splits, candidate 1 = reference
  se2 <- apply(SE, c(1, 2), mean); score <- colSums(se2) / sum(n_d); dif <- (se2 - se2[, 1]) / mean(n_d)
  dm <- colMeans(dif); ds <- apply(dif, 2, sd) / sqrt(nrow(dif)); b <- which.min(score)
  if (dm[b] < -ds[b]) b else 1L
}
to_x <- function(cfg, mmax) cbind((cfg[, 1] - 1) / (DMAX - 1), log10(cfg[, 2]) / log10(mmax))
cand_grid <- function(mmax) as.matrix(expand.grid(max_depth = 1:DMAX,
  min_child_weight = signif(10^seq(0, log10(mmax), length.out = 60), 3)))

search <- function(td, method, mmax, budget, k = 5L) {
  C <- cand_grid(mmax); cfgs <- matrix(ref, 1, dimnames = list(NULL, names(ref))); res <- list(); fits <- 0; secs <- 0
  ev <- function(cfg) { r <- eval_split(td, cfg, 1L); fits <<- fits + K; secs <<- secs + r$secs; r$se }
  res[[1]] <- ev(ref)
  if (method == "rand") {
    for (j in seq_len(budget - 1)) {
      cfg <- c(max_depth = sample.int(DMAX, 1), min_child_weight = signif(10^runif(1, 0, log10(mmax)), 3))
      cfgs <- rbind(cfgs, cfg); res[[length(res) + 1]] <- ev(cfg)
    }
  } else {
    init <- rbind(c(1, 1), c(DMAX, 1), c(1, mmax), c(DMAX, mmax), c(round((1 + DMAX) / 2), signif(sqrt(mmax), 3)))
    for (j in seq_len(nrow(init))) { cfg <- setNames(init[j, ], names(ref)); cfgs <- rbind(cfgs, cfg); res[[length(res) + 1]] <- ev(cfg) }
    while (nrow(cfgs) < budget) {
      yv <- vapply(res, sum, 0) / sum(td$n_d); ys <- (yv - mean(yv)) / sd(yv)
      m <- tryCatch(suppressWarnings(km(~1, design = data.frame(to_x(cfgs, mmax)), response = ys, covtype = "matern5_2",
                    nugget.estim = TRUE, control = list(trace = FALSE))), error = function(e) NULL)
      seen <- paste(cfgs[, 1], cfgs[, 2]); left <- C[!paste(C[, 1], C[, 2]) %in% seen, , drop = FALSE]
      if (is.null(m)) cfg <- left[sample.int(nrow(left), 1), ] else {
        pr <- predict(m, newdata = data.frame(to_x(left, mmax)), type = "UK", checkNames = FALSE)
        z <- (min(ys) - pr$mean) / pmax(pr$sd, 1e-9); ei <- (min(ys) - pr$mean) * pnorm(z) + pr$sd * dnorm(z)
        cfg <- left[which.max(ei), ]
      }
      cfg <- setNames(as.numeric(cfg), names(ref)); cfgs <- rbind(cfgs, cfg); res[[length(res) + 1]] <- ev(cfg)
    }
  }
  s1 <- vapply(res, sum, 0); others <- setdiff(order(s1), 1L); fin <- c(1L, others[seq_len(min(k, length(others)))])
  SE <- array(NA_real_, c(length(td$doms), length(fin), NSPLIT))
  for (j in seq_along(fin)) {
    SE[, j, 1] <- res[[fin[j]]]; r <- eval_split(td, cfgs[fin[j], ], 2L); fits <- fits + K; secs <- secs + r$secs
    SE[, j, 2] <- r$se
  }
  ch <- fin[pick_ref(SE, td$n_d)]
  list(chosen = cfgs[ch, ], evaluated = cbind(as.data.frame(cfgs), score1 = s1 / sum(td$n_d)), fits = fits, secs = secs)
}
accuracy <- function(D, cfg, seed) {
  f <- as.formula(paste(D$outcome, "~", paste(D$cov, collapse = " + ")))
  p <- utils::modifyList(megb_params(), as.list(cfg))
  e <- suppressMessages(suppressWarnings(megb_sae(f, D$smp, D$pop[, c("dom", D$cov)], "dom", smp_weights = "w",
         transformation = D$tr, params = p, control = megb_control(n_bag = 1L), seed = seed, tune = FALSE, predict_nthread = 1)))
  est <- setNames(e$ind$Mean, e$ind$Domain); tru <- D$truth[names(est)]; uns <- !e$ind$sampled
  rel <- if (D$tr == "log") 100 * (est / tru - 1) else 100 * (est - tru)
  c(rmse_all = sqrt(mean(rel^2)), rmse_uns = sqrt(mean(rel[uns]^2)))
}
for (design in designs) for (seed in seeds) {
  fn <- file.path(out, sprintf("real_%s_%02d.rds", design, seed)); if (file.exists(fn)) next
  D <- make(design, seed); td <- setup(D, seed); mmax <- min(3000, floor(nrow(D$smp) / 3))
  set.seed(2000 + seed)
  NB <- as.integer(Sys.getenv("BO_N", "16")); NR <- as.integer(Sys.getenv("RAND_N", "21")); KF <- as.integer(Sys.getenv("N_FIN", "5"))
  r <- list(bo = search(td, "bo", mmax, NB, KF), rand = search(td, "rand", mmax, NR, KF))
  for (m in names(r)) r[[m]]$acc <- accuracy(D, r[[m]]$chosen, seed)
  saveRDS(list(design = design, seed = seed, mmax = mmax, res = r), fn)
  cat(sprintf("%s seed %d | bo d%g/m%g %.0fs %.2f | rand d%g/m%g %.0fs %.2f\n", design, seed,
              r$bo$chosen[1], r$bo$chosen[2], r$bo$secs, r$bo$acc[2], r$rand$chosen[1], r$rand$chosen[2], r$rand$secs, r$rand$acc[2]))
}
