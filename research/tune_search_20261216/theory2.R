# Second set of theory checks on tune49.R outputs (Dec 16).
# Usage: Rscript --no-init-file theory2.R <outdir with .rds>   (replay.R in the same folder)
# (A) Reusing a pick: does the setting chosen on one sample do as well on another sample of
#     the same design (a survey's replicates), or on another outcome of the same sample
#     (eusilcA poverty vs log income share the sample rows for a given seed)?
# (B) Stability: how often full-search picks agree across seeds of a design.
# (C) A per-sample CSV of picks, to merge with pilot statistics computed elsewhere.
here <- dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
out <- commandArgs(TRUE)[1]
options(replay.lib_only = TRUE); source(file.path(here, "replay.R"))
S <- list()
for (fn in list.files(out, "\\.rds$", full.names = TRUE)) {
  r <- readRDS(fn); P <- prep(r)
  S[[length(S) + 1]] <- list(design = r$design, seed = r$seed, P = P, f49 = pick(P, seq_len(P$G)),
                             orc = which.min(P$acc[, 1]), n = sum(P$n_d))
}
key <- function(P, g) paste0("d", P$tab$max_depth[g], "/m", P$tab$min_child_weight[g])
rowof <- function(P, d, m) which(P$tab$max_depth == d & P$tab$min_child_weight == m)
picks <- do.call(rbind, lapply(S, function(s) data.frame(design = s$design, seed = s$seed, n = s$n,
  full_d = s$P$tab$max_depth[s$f49], full_m = s$P$tab$min_child_weight[s$f49],
  orc_d = s$P$tab$max_depth[s$orc], orc_m = s$P$tab$min_child_weight[s$orc],
  rmse_full = s$P$acc[s$f49, 1], rmse_ref = s$P$acc[1, 1], rmse_orc = s$P$acc[s$orc, 1])))
write.csv(picks, file.path(out, "picks_per_sample.csv"), row.names = FALSE)
cat("(C) picks per sample\n"); print(picks, row.names = FALSE, digits = 4)

cat("\n(A1) Reusing the pick of another seed of the same design (all ordered pairs)\n")
rows <- list()
for (i in seq_along(S)) for (j in seq_along(S)) if (i != j && S[[i]]$design == S[[j]]$design) {
  Pi <- S[[i]]$P; Pj <- S[[j]]$P; g <- rowof(Pi, Pj$tab$max_depth[S[[j]]$f49], Pj$tab$min_child_weight[S[[j]]$f49])
  rows[[length(rows) + 1]] <- data.frame(design = S[[i]]$design, d_all = Pi$acc[g, 1] - Pi$acc[S[[i]]$f49, 1],
    d_uns = Pi$acc[g, 2] - Pi$acc[S[[i]]$f49, 2], ref_all = Pi$acc[1, 1] - Pi$acc[S[[i]]$f49, 1])
}
a <- do.call(rbind, rows)
print(aggregate(cbind(d_all, d_uns, ref_all) ~ design, a, function(z) round(mean(z), 3)))
cat("d_all: RMSE of the borrowed pick minus the sample's own full-search pick. ref_all: same for no tuning.\n")
cat("\n(A1b) Reusing the most common pick of the other seeds (leave one out)\n")
rows <- list()
for (i in seq_along(S)) {
  oth <- which(vapply(S, `[[`, "", "design") == S[[i]]$design & seq_along(S) != i)
  k <- table(vapply(oth, function(j) key(S[[j]]$P, S[[j]]$f49), "")); top <- names(k)[which.max(k)]
  Pi <- S[[i]]$P; g <- which(key(Pi, seq_len(Pi$G)) == top)
  rows[[length(rows) + 1]] <- data.frame(design = S[[i]]$design, d_all = Pi$acc[g, 1] - Pi$acc[S[[i]]$f49, 1],
    d_uns = Pi$acc[g, 2] - Pi$acc[S[[i]]$f49, 2])
}
a <- do.call(rbind, rows); print(aggregate(cbind(d_all, d_uns) ~ design, a, function(z) sprintf("%+.3f (%.3f)", mean(z), sd(z) / sqrt(length(z)))))

cat("\n(A2) Reusing the pick of the other eusilcA outcome on the same sample (same seed)\n")
for (pr in list(c("eusilc_log", "eusilc_pov"), c("eusilc_pov", "eusilc_log"))) {
  dd <- c()
  for (i in which(vapply(S, `[[`, "", "design") == pr[2])) {
    j <- which(vapply(S, `[[`, "", "design") == pr[1] & vapply(S, `[[`, 0, "seed") == S[[i]]$seed)
    if (!length(j)) next
    Pi <- S[[i]]$P; Pj <- S[[j]]$P; g <- rowof(Pi, Pj$tab$max_depth[S[[j]]$f49], Pj$tab$min_child_weight[S[[j]]$f49])
    dd <- c(dd, Pi$acc[g, 1] - Pi$acc[S[[i]]$f49, 1])
  }
  if (length(dd)) cat(sprintf("pick from %s used for %s: RMSE all %+.3f (SE %.3f), n = %d\n", pr[1], pr[2],
                              mean(dd), sd(dd) / sqrt(length(dd)), length(dd)))
}
cat("\n(B) Stability: share of seed pairs of a design whose full-search picks agree, and the modal pick\n")
for (des in unique(picks$design)) {
  k <- paste0("d", picks$full_d, "/m", picks$full_m)[picks$design == des]
  pr <- combn(length(k), 2); ag <- mean(k[pr[1, ]] == k[pr[2, ]])
  cat(sprintf("%-14s agree %.2f  modal %s (%d of %d)  depth agree %.2f\n", des, ag, names(which.max(table(k))),
              max(table(k)), length(k), mean(picks$full_d[picks$design == des][pr[1, ]] == picks$full_d[picks$design == des][pr[2, ]])))
}
