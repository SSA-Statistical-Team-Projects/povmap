# Checks of theory-based pruning of the megb tuning grid on tune49.R outputs (Dec 16).
# Usage: Rscript --no-init-file theory.R <outdir with .rds>   (replay.R must be in the same folder)
# (1) Redundant cells: a depth-d tree has up to 2^d leaves, but with leaves of at least
#     mcw (in rows, since weights are rescaled) a fit on n_fit rows has at most n_fit / mcw.
#     r = 2^d / (n_fit / mcw). When r is well above 1 the extra depth cannot add leaves, so
#     the cell should behave like the shallower one. Checked by comparing neighbouring depths.
# (2) Leaf size relative to the domain sample size and the outcome: the accuracy surface
#     over mcw / (mean rows per domain), by design.
# (3) Depth from a pilot: does split-1 score of depth 1 vs 2 vs 3 (at the reference
#     weight) predict the depth of the best true accuracy?
# Plus replays of halving on grids pruned by (1).
here <- dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
out <- commandArgs(TRUE)[1]
options(replay.lib_only = TRUE); source(file.path(here, "replay.R"))
f_fit <- 0.8 * 0.9            # outer fold keeps 4/5, inner CV fold keeps 9/10
pairs <- list(); picks <- list(); surf <- list(); pilot <- list(); prun <- list()
for (fn in list.files(out, "\\.rds$", full.names = TRUE)) {
  r <- readRDS(fn); P <- prep(r); tab <- P$tab; n <- sum(P$n_d); nbar <- mean(P$n_d)
  rr <- 2^tab$max_depth / (f_fit * n / tab$min_child_weight)
  sc <- rowSums(P$U) / (2 * sum(P$n_d))                     # full 2-split score
  dv <- sort(unique(tab$max_depth))
  for (j in 2:length(dv)) for (m in unique(tab$min_child_weight)) {
    a <- which(tab$max_depth == dv[j - 1] & tab$min_child_weight == m); b <- which(tab$max_depth == dv[j] & tab$min_child_weight == m)
    pairs[[length(pairs) + 1]] <- data.frame(design = r$design, seed = r$seed, deep = dv[j], mcw = m, r = rr[b],
      dscore_rel = abs(sc[b] / sc[a] - 1), dacc_all = abs(P$acc[b, 1] - P$acc[a, 1]), dacc_uns = abs(P$acc[b, 2] - P$acc[a, 2]))
  }
  f49 <- pick(P, seq_len(P$G)); o <- which.min(P$acc[, 1])
  picks[[length(picks) + 1]] <- data.frame(design = r$design, seed = r$seed, n = n, nbar = nbar,
    full_d = tab$max_depth[f49], full_m = tab$min_child_weight[f49], full_r = rr[f49],
    orc_d = tab$max_depth[o], orc_m = tab$min_child_weight[o], orc_r = rr[o])
  surf[[length(surf) + 1]] <- data.frame(design = r$design, seed = r$seed, depth = tab$max_depth,
    mcw = tab$min_child_weight, m_rel = tab$min_child_weight / nbar, rmse_all = P$acc[, 1], rmse_uns = P$acc[, 2], score = sc)
  s1 <- unit_score(P, seq_len(P$G), 1:K_OUT); ref_m <- tab$min_child_weight[1]
  g <- function(d) which(tab$max_depth == d & tab$min_child_weight == ref_m)
  pilot[[length(pilot) + 1]] <- data.frame(design = r$design, seed = r$seed,
    d2_minus_d1 = (s1[g(2)] - s1[g(1)]) / s1[g(1)], d3_minus_d2 = (s1[g(3)] - s1[g(2)]) / s1[g(2)],
    orc_d = tab$max_depth[o], full_d = tab$max_depth[f49])
  for (R0 in c(1, 2, 4, Inf)) {
    keep <- which(rr <= R0 | seq_len(P$G) == 1L)
    for (k in c(5L, 8L)) {
      v <- halving(P, keep, k)
      prun[[length(prun) + 1]] <- data.frame(design = r$design, seed = r$seed, R0 = R0, k = k, n_set = length(keep),
        fits = v["fits"], cpu = v["cpu"], rmse_all = P$acc[v["chosen"], 1], rmse_uns = P$acc[v["chosen"], 2],
        f_all = P$acc[f49, 1], f_uns = P$acc[f49, 2], row.names = NULL)
    }
  }
}
pairs <- do.call(rbind, pairs); picks <- do.call(rbind, picks); surf <- do.call(rbind, surf)
pilot <- do.call(rbind, pilot); prun <- do.call(rbind, prun)
cat("(1) Neighbouring depths at the same mcw, by r of the deeper cell (2^d over the leaf cap)\n")
pairs$rbin <- cut(pairs$r, c(0, 0.25, 0.5, 1, 2, 4, Inf))
print(aggregate(cbind(dscore_rel, dacc_all, dacc_uns) ~ rbin, pairs, function(z) round(mean(z), 4)))
cat("\nBy design\n"); print(aggregate(cbind(dscore_rel, dacc_uns) ~ design + rbin, pairs, function(z) round(mean(z), 4)))
cat("\nr of the full-search pick and of the oracle pick (share above 1, 2, 4)\n")
print(aggregate(cbind(full_r_gt1 = full_r > 1, full_r_gt2 = full_r > 2, orc_r_gt1 = orc_r > 1, orc_r_gt2 = orc_r > 2) ~ design, picks, mean))
cat("\nRows and mean rows per domain by design\n"); print(aggregate(cbind(n, nbar) ~ design, picks, mean))
cat("\nHalving on grids pruned to r <= R0 (reference always kept): settings, fits, and RMSE vs full49 pick\n")
prun$d_all <- prun$rmse_all - prun$f_all; prun$d_uns <- prun$rmse_uns - prun$f_uns
ms <- function(z) sprintf("%+.3f (%.3f)", mean(z), sd(z) / sqrt(length(z)))
print(do.call(rbind, lapply(split(prun, list(prun$R0, prun$k)), function(x) data.frame(R0 = x$R0[1], k = x$k[1],
  n_set = round(mean(x$n_set), 1), fits = round(mean(x$fits)), cpu = round(mean(x$cpu)),
  all_vs_full49 = ms(x$d_all), uns_vs_full49 = ms(x$d_uns), worst_uns = round(max(x$d_uns), 2)))), row.names = FALSE)
cat("\n(2) True RMSE (all domains) by mcw relative to mean rows per domain, averaged over depths 1-4, by design\n")
s2 <- surf[surf$depth <= 4, ]
print(round(tapply(s2$rmse_all, list(s2$design, s2$mcw), mean), 3))
cat("\nmcw / mean rows per domain:\n"); print(round(tapply(surf$m_rel, list(surf$design, surf$mcw), mean), 2))
cat("\nTrue RMSE (all) surface, mean over samples, rows depth, columns mcw\n")
for (des in unique(surf$design)) { cat(des, "\n"); x <- surf[surf$design == des, ]
  print(round(tapply(x$rmse_all, list(x$depth, x$mcw), mean), 3)) }
cat("\nOracle and full-search picks by design (depth/mcw)\n")
print(table(picks$design, paste0("d", picks$orc_d, "/m", picks$orc_m)))
print(table(picks$design, paste0("d", picks$full_d, "/m", picks$full_m)))
cat("\n(3) Pilot: relative split-1 score change from depth 1 to 2 and 2 to 3 at the reference weight, vs oracle depth\n")
print(pilot[order(pilot$design, pilot$seed), ], row.names = FALSE, digits = 3)
cat("\nCorrelation of the pilot d2-d1 score change with log2 oracle depth:",
    round(cor(pilot$d2_minus_d1, log2(pilot$orc_d), method = "spearman"), 2), "\n")
