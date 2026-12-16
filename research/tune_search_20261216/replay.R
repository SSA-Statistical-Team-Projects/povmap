# Replay of tuning search strategies on full-search outputs of tune49.R (Dec 16).
# Each .rds holds SE2 (domains x 49 settings x 2 splits, weighted squared errors of
# held-out domain means), n_d, table (with seconds per setting, summed over its 10 fits),
# acc (true RMSE of an untuned fit at every setting) and the tuning seed, from which the
# outer folds are rebuilt exactly as megb_tune draws them. Any search over the grid can
# then be replayed for free: a setting's score on any set of (split, fold) units is a sum
# of SE2 entries, and its cost is its share of the recorded seconds.
# Usage: Rscript replay.R <outdir with .rds> [n_random_draws]
suppressMessages(library(DiceKriging))
args <- commandArgs(TRUE); out <- args[1]
R_DRAWS <- if (length(args) > 1) as.integer(args[2]) else 40L
K_OUT <- 5L; CORES <- 8L

## ---- one sample ---------------------------------------------------------------
prep <- function(r) {
  doms <- dimnames(r$SE2)[[1]]; G <- dim(r$SE2)[2]
  set.seed(r$seed)
  folds <- vapply(1:2, function(i) sample(rep_len(seq_len(K_OUT), length(doms))), integer(length(doms)))
  # unit scores: U[g, u], u = (split - 1) * 5 + fold, ordered split 1 folds 1..5, then split 2
  U <- matrix(0, G, 2 * K_OUT)
  for (s in 1:2) for (k in seq_len(K_OUT)) {
    ii <- folds[, s] == k
    U[, (s - 1) * K_OUT + k] <- colSums(r$SE2[ii, , s, drop = FALSE])
  }
  tab <- r$table
  list(U = U, SE2 = r$SE2, n_d = r$n_d, folds = folds, G = G, tab = tab,
       x = cbind(log2(tab$max_depth), log10(tab$min_child_weight)),
       fit_secs = tab$seconds / (2 * K_OUT), acc = r$acc,
       in36 = tab$max_depth <= 8 & tab$min_child_weight <= 300,
       # leaf-cap ratio: 2^depth over the most leaves a fit on ~72% of the rows can have
       r = 2^tab$max_depth / (0.72 * sum(r$n_d) / tab$min_child_weight))
}

# The reference rule of megb_tune over candidate rows `fin` (row 1 = reference), with
# every candidate scored on both splits.
pick <- function(P, fin) {
  fin <- sort(unique(c(1L, fin)))
  se2 <- apply(P$SE2[, fin, , drop = FALSE], c(1, 2), mean)
  score <- colSums(se2) / sum(P$n_d); dif <- (se2 - se2[, 1]) / mean(P$n_d)
  dm <- colMeans(dif); ds <- apply(dif, 2, sd) / sqrt(nrow(dif)); b <- which.min(score)
  fin[if (dm[b] < -ds[b]) b else 1L]
}

# A ledger of which (setting, unit) fits have been run, for cost accounting. Stages are
# sequential batches; wall time of a batch on CORES workers ~ max(sum/CORES, longest fit).
ledger <- function(P) list(done = matrix(FALSE, P$G, 2 * K_OUT), wall = 0)
run <- function(L, P, g, units) {
  need <- matrix(FALSE, P$G, 2 * K_OUT); need[cbind(rep(g, each = length(units)), rep(units, length(g)))] <- TRUE
  need <- need & !L$done
  if (any(need)) {
    s <- P$fit_secs[row(need)[need]]
    L$wall <- L$wall + max(sum(s) / CORES, max(s))
    L$done <- L$done | need
  }
  L
}
unit_score <- function(P, g, units) rowSums(P$U[g, units, drop = FALSE])
result <- function(P, L, chosen) c(chosen = chosen, fits = sum(L$done),
  cpu = sum(L$done * P$fit_secs), wall = L$wall)

# Successive halving: all `cands` on split 1, the reference plus the k best on split 2.
halving <- function(P, cands, k, L = ledger(P)) {
  cands <- sort(unique(c(1L, cands)))
  L <- run(L, P, cands, 1:K_OUT)
  s1 <- unit_score(P, cands, 1:K_OUT); others <- setdiff(cands[order(s1)], 1L)
  fin <- c(1L, others[seq_len(min(k, length(others)))])
  L <- run(L, P, fin, K_OUT + 1:K_OUT)
  result(P, L, pick(P, fin))
}
full <- function(P, cands) { L <- run(ledger(P), P, sort(unique(c(1L, cands))), 1:(2 * K_OUT)); result(P, L, pick(P, cands)) }

# Successive halving over folds as the resource (a Hyperband bracket). rungs gives the
# number of units at each rung, keep the number of settings kept after each rung (the
# reference always kept as well). The last rung must be all 10 units.
sh_folds <- function(P, cands, rungs = c(1, 3, 10), keep = c(16, 5), L = ledger(P)) {
  alive <- sort(unique(c(1L, cands)))
  for (j in seq_along(rungs)) {
    u <- seq_len(rungs[j]); L <- run(L, P, alive, u)
    if (j < length(rungs)) {
      sc <- unit_score(P, alive, u) / rungs[j]
      others <- setdiff(alive[order(sc)], 1L)
      alive <- sort(c(1L, others[seq_len(min(keep[j], length(others)))]))
    }
  }
  result(P, L, pick(P, alive))
}

# Hyperband (Li et al. 2018) with R = 10 units and eta = 3, configurations drawn at random
# from the grid. Brackets s = 2, 1, 0. Finishers of all brackets (on all 10 units) go into
# the reference rule.
hyperband <- function(P, eta = 3) {
  Rr <- 2 * K_OUT; smax <- floor(log(Rr, eta)); L <- ledger(P); fin <- 1L
  pool <- sample(2:P$G)
  for (s in smax:0) {
    n <- ceiling((smax + 1) / (s + 1) * eta^s); r <- Rr * eta^(-s)
    cands <- pool[seq_len(min(n, length(pool)))]; pool <- setdiff(pool, cands)
    if (!length(cands)) next
    for (i in 0:s) {
      ri <- min(Rr, max(1L, round(r * eta^i))); u <- seq_len(ri)
      L <- run(L, P, cands, u)
      if (i < s) {
        sc <- unit_score(P, cands, u)
        cands <- cands[order(sc)][seq_len(max(1, floor(length(cands) / eta)))]
      }
    }
    L <- run(L, P, cands, 1:Rr); fin <- c(fin, cands)
  }
  L <- run(L, P, 1L, 1:Rr)
  result(P, L, pick(P, fin))
}

# Bayesian optimisation on split 1 (5 fits per setting): a GP (Matern 5/2, nugget) on
# (log2 depth, log10 weight), expected improvement over the unevaluated grid settings,
# `n_init` starting settings, then one at a time (q = 1) or in batches of q by the
# kriging believer. After `budget` settings, the reference and the k best on split 1
# go to split 2 and the reference rule.
bo <- function(P, budget, k = 5L, q = 1L, init = NULL, cands = seq_len(P$G)) {
  if (is.null(init)) init <- .bo_init(P, cands)
  L <- ledger(P); ev <- sort(unique(c(1L, init)))
  L <- run(L, P, ev, 1:K_OUT)
  while (length(ev) < budget) {
    left <- setdiff(cands, ev); if (!length(left)) break
    nq <- min(q, budget - length(ev), length(left)); new <- integer(0)
    yv <- unit_score(P, ev, 1:K_OUT) / sum(P$n_d); ys <- (yv - mean(yv)) / sd(yv)
    xe <- P$x[ev, , drop = FALSE]
    for (j in seq_len(nq)) {
      m <- tryCatch(suppressWarnings(km(~1, design = data.frame(xe), response = ys, covtype = "matern5_2",
                    nugget.estim = TRUE, control = list(trace = FALSE))), error = function(e) NULL)
      lf <- setdiff(left, new)
      if (is.null(m)) { nx <- lf[sample.int(length(lf), 1)] } else {
        pr <- predict(m, newdata = data.frame(P$x[lf, , drop = FALSE]), type = "UK", checkNames = FALSE)
        best <- min(ys); z <- (best - pr$mean) / pmax(pr$sd, 1e-9)
        ei <- (best - pr$mean) * pnorm(z) + pr$sd * dnorm(z); nx <- lf[which.max(ei)]
        if (nq > 1) { xe <- rbind(xe, P$x[nx, , drop = FALSE]); ys <- c(ys, pr$mean[which.max(ei)]) }
      }
      new <- c(new, nx)
    }
    L <- run(L, P, new, 1:K_OUT); ev <- sort(c(ev, new))
    if (nq > 1) { xe <- P$x[ev, , drop = FALSE] }
  }
  s1 <- unit_score(P, ev, 1:K_OUT); others <- setdiff(ev[order(s1)], 1L)
  fin <- c(1L, others[seq_len(min(k, length(others)))])
  L <- run(L, P, fin, K_OUT + 1:K_OUT)
  result(P, L, pick(P, fin))
}
# Starting design: reference plus the four corners and the centre of the grid.
.bo_init <- function(P, cands) {
  x <- P$x[cands, , drop = FALSE]; r <- apply(x, 2, range)
  tg <- rbind(c(r[1, 1], r[1, 2]), c(r[2, 1], r[1, 2]), c(r[1, 1], r[2, 2]), c(r[2, 1], r[2, 2]), colMeans(r))
  unique(cands[apply(tg, 1, function(t) which.min(colSums((t(x) - t)^2)))])
}

# Local search on the grid: from the reference, score the untried neighbours (one step
# in depth and/or weight) on split 1, move to the best if it beats the current, stop
# otherwise. Then halving among everything tried.
local_search <- function(P, k = 5L, cands = seq_len(P$G)) {
  dv <- sort(unique(P$tab$max_depth[cands])); mv <- sort(unique(P$tab$min_child_weight[cands]))
  pos <- cbind(match(P$tab$max_depth, dv), match(P$tab$min_child_weight, mv))
  L <- ledger(P); cur <- 1L; ev <- 1L; L <- run(L, P, 1L, 1:K_OUT)
  repeat {
    nb <- cands[abs(pos[cands, 1] - pos[cur, 1]) <= 1 & abs(pos[cands, 2] - pos[cur, 2]) <= 1]
    new <- setdiff(nb, ev); if (!length(new)) break
    L <- run(L, P, new, 1:K_OUT); ev <- c(ev, new)
    s <- unit_score(P, ev, 1:K_OUT); b <- ev[which.min(s)]
    if (b == cur) break else cur <- b
  }
  s1 <- unit_score(P, ev, 1:K_OUT); others <- setdiff(ev[order(s1)], 1L)
  fin <- c(1L, others[seq_len(min(k, length(others)))])
  L <- run(L, P, fin, K_OUT + 1:K_OUT)
  result(P, L, pick(P, fin))
}

## ---- strategies ---------------------------------------------------------------
strategies <- function(P) {
  all <- seq_len(P$G); s36 <- which(P$in36); pr1 <- sort(unique(c(1L, which(P$r <= 1))))
  det <- list(
    none = function() result(P, ledger(P), 1L),
    full49 = function() full(P, all), full36 = function() full(P, s36),
    halv36_k8 = function() halving(P, s36, 8), halv49_k8 = function() halving(P, all, 8),
    halv49_k5 = function() halving(P, all, 5), halv49_k3 = function() halving(P, all, 3),
    race49_f1_m18_k5 = function() sh_folds(P, all, c(1, 5, 10), c(17, 5)),
    sh49_1_3_10 = function() sh_folds(P, all, c(1, 3, 10), c(16, 5)),
    sh49_2_5_10 = function() sh_folds(P, all, c(2, 5, 10), c(16, 5)),
    sh49_1_2_5_10 = function() sh_folds(P, all, c(1, 2, 5, 10), c(24, 10, 4)),
    local49_k5 = function() local_search(P, 5),
    bo49_n12_k5 = function() bo(P, 12, 5), bo49_n16_k5 = function() bo(P, 16, 5),
    bo49_n20_k5 = function() bo(P, 20, 5),
    bo49_n16_q4_k5 = function() bo(P, 16, 5, q = 4L),
    # pruned grids: drop cells whose depth cannot be used (r > 1), reference kept
    p1_halv_k5 = function() halving(P, pr1, 5),
    p1_sh_1_3_10 = function() sh_folds(P, pr1, c(1, 3, 10), c(8, 4)),
    p1_sh_1_2_5_10 = function() sh_folds(P, pr1, c(1, 2, 5, 10), c(12, 6, 3)),
    p1_sh_2_5_10 = function() sh_folds(P, pr1, c(2, 5, 10), c(8, 4)),
    p1_local_k5 = function() local_search(P, 5, pr1),
    p1_bo_n12_k5 = function() bo(P, 12, 5, cands = pr1),
    p36_sh_1_2_5_10 = function() sh_folds(P, s36, c(1, 2, 5, 10), c(18, 8, 4)))
  rnd <- list(
    rand49_m12_k5 = function() halving(P, sample(all[-1], 11), 5),
    rand49_m18_k5 = function() halving(P, sample(all[-1], 17), 5),
    rand49_m24_k8 = function() halving(P, sample(all[-1], 23), 8),
    hyperband49 = function() hyperband(P))
  list(det = det, rnd = rnd)
}

if (!isTRUE(getOption("replay.lib_only"))) {
rows <- list()
files <- list.files(out, "\\.rds$", full.names = TRUE)
for (fn in files) {
  r <- readRDS(fn); P <- prep(r); S <- strategies(P)
  set.seed(1000 + r$seed)
  add <- function(name, v, draw = 0L) rows[[length(rows) + 1L]] <<- data.frame(
    design = r$design, seed = r$seed, method = name, draw = draw,
    depth = P$tab$max_depth[v["chosen"]], mcw = P$tab$min_child_weight[v["chosen"]],
    fits = v["fits"], cpu = v["cpu"], wall = v["wall"],
    rmse_all = P$acc[v["chosen"], 1], rmse_uns = P$acc[v["chosen"], 2], row.names = NULL)
  for (m in names(S$det)) add(m, S$det[[m]]())
  for (m in names(S$rnd)) for (i in seq_len(R_DRAWS)) add(m, S$rnd[[m]](), i)
  # oracle: best true accuracy in the grid
  o <- which.min(P$acc[, 1]); rows[[length(rows) + 1L]] <- data.frame(design = r$design, seed = r$seed,
    method = "oracle49", draw = 0L, depth = P$tab$max_depth[o], mcw = P$tab$min_child_weight[o],
    fits = NA, cpu = NA, wall = NA, rmse_all = P$acc[o, 1], rmse_uns = P$acc[o, 2])
  cat(basename(fn), "done\n")
}
d <- do.call(rbind, rows)
write.csv(d, file.path(out, "replay_long.csv"), row.names = FALSE)

## ---- summary ------------------------------------------------------------------
# Random strategies: average over draws within each sample first.
a <- aggregate(cbind(fits, cpu, wall, rmse_all, rmse_uns) ~ design + seed + method, d, mean, na.action = na.pass)
f49 <- a[a$method == "full49", c("design", "seed", "rmse_all", "rmse_uns", "cpu")]
names(f49)[3:5] <- c("f_all", "f_uns", "f_cpu")
h36 <- a[a$method == "halv36_k8", c("design", "seed", "rmse_all", "rmse_uns")]; names(h36)[3:4] <- c("h_all", "h_uns")
a <- merge(merge(a, f49), h36)
a$d_all_full <- a$rmse_all - a$f_all; a$d_uns_full <- a$rmse_uns - a$f_uns
a$d_all_h36 <- a$rmse_all - a$h_all; a$d_uns_h36 <- a$rmse_uns - a$h_uns
same <- merge(d[d$draw <= 1, c("design", "seed", "method", "depth", "mcw")],
              setNames(d[d$method == "full49", c("design", "seed", "depth", "mcw")], c("design", "seed", "fd", "fm")))
same$match <- same$depth == same$fd & same$mcw == same$fm
ms <- function(z) sprintf("%+.3f (%.3f)", mean(z), sd(z) / sqrt(length(z)))
ord <- c("none", "oracle49", "full49", "full36", "halv36_k8", "halv49_k8", "halv49_k5", "halv49_k3",
         "race49_f1_m18_k5", "sh49_1_3_10", "sh49_2_5_10", "sh49_1_2_5_10", "local49_k5",
         "rand49_m12_k5", "rand49_m18_k5", "rand49_m24_k8", "hyperband49",
         "bo49_n12_k5", "bo49_n16_k5", "bo49_n20_k5", "bo49_n16_q4_k5",
         "p1_halv_k5", "p1_sh_1_3_10", "p1_sh_1_2_5_10", "p1_sh_2_5_10", "p1_local_k5", "p1_bo_n12_k5", "p36_sh_1_2_5_10")
ord <- intersect(ord, unique(a$method))
for (des in c("ALL", sort(unique(a$design)))) {
  b <- if (des == "ALL") a else a[a$design == des, ]
  cat("\n==== ", des, " (", length(unique(paste(b$design, b$seed))), " samples) ====\n", sep = "")
  tb <- do.call(rbind, lapply(ord, function(m) { x <- b[b$method == m, ]
    data.frame(method = m, fits = round(mean(x$fits), 0), cpu_rel = round(mean(x$cpu / x$f_cpu), 2),
               wall8 = round(mean(x$wall), 0), rmse_all = round(mean(x$rmse_all), 3), rmse_uns = round(mean(x$rmse_uns), 3),
               all_vs_full49 = ms(x$d_all_full), uns_vs_full49 = ms(x$d_uns_full),
               all_vs_halv36 = ms(x$d_all_h36), uns_vs_halv36 = ms(x$d_uns_h36),
               worst_uns_vs_full = round(max(x$d_uns_full), 2)) }))
  print(tb, row.names = FALSE)
}
cat("\nShare of samples choosing the same setting as full49 (first draw for random methods)\n")
print(round(tapply(same$match, list(same$method, same$design), mean)[setdiff(ord, "oracle49"), ], 2))
cat("\nPicks of full49 (depth/mcw)\n"); f <- d[d$method == "full49", ]
print(table(f$design, paste0("d", f$depth, "/m", f$mcw)))
cat("\nPicks of the oracle (best true accuracy)\n"); f <- d[d$method == "oracle49", ]
print(table(f$design, paste0("d", f$depth, "/m", f$mcw)))
}
