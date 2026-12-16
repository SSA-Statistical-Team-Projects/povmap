# Wider tuning grid test (Dec 16). One full 2-split search over the 49-setting grid
# (depth 1,2,3,4,6,8,10 x mcw 1,10,30,50,100,300,1000) per sample, with the per-domain,
# per-split squared errors captured, so halving on the 36-setting default grid and on
# the 49-setting grid can both be replayed exactly. Also the accuracy of every setting
# (untuned megb_sae fit, n_bag 1). Engine is the fastmegb default (LightGBM extra trees).
# Usage: Rscript --no-init-file tune49.R <lib> <outdir> <cores> <designs comma-separated> <seeds e.g. 1:20>
args <- commandArgs(TRUE); lib <- args[1]; out <- args[2]; cores <- as.integer(args[3])
designs <- strsplit(args[4], ",")[[1]]; seeds <- eval(parse(text = args[5]))
if (!is.na(lib) && lib != "-") .libPaths(c(lib, .libPaths()))
suppressMessages({library(fastmegb); library(povmap)})
dir.create(out, showWarnings = FALSE, recursive = TRUE)
cat("fastmegb", format(packageVersion("fastmegb")), "from", find.package("fastmegb"), "\n")

# Capture se2 (domains x settings x splits) just before it is averaged over the splits.
ns <- asNamespace("fastmegb")
walk <- function(e) {
  if (is.call(e)) {
    if (identical(e, quote(se2 <- apply(se2, c(1, 2), mean, na.rm = TRUE))))
      return(quote({ assign(".SE2", se2, envir = globalenv()); se2 <- apply(se2, c(1, 2), mean, na.rm = TRUE) }))
    for (i in seq_along(e)) if (!is.null(e[[i]])) e[[i]] <- walk(e[[i]])
  }
  e
}
f <- get(".megb_tune_stage", ns); nb <- walk(body(f))
stopifnot(!identical(nb, body(f)))
body(f) <- nb; unlockBinding(".megb_tune_stage", ns); assign(".megb_tune_stage", f, envir = ns)

# ---- designs: copied from tune_wide.R ----
src <- readLines(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "designs.R"))
eval(parse(text = src))

grid <- megb_tune_grid(max_depth = c(1, 2, 3, 4, 6, 8, 10), min_child_weight = c(1, 10, 30, 50, 100, 300, 1000))
accuracy <- function(D, p, seed) {
  f <- as.formula(paste(D$outcome, "~", paste(D$cov, collapse = " + ")))
  e <- suppressMessages(suppressWarnings(megb_sae(f, D$smp, D$pop[, c("dom", D$cov)], "dom", smp_weights = "w",
          transformation = D$tr, params = p, control = megb_control(n_bag = 1L), seed = seed, tune = FALSE, predict_nthread = cores)))
  est <- setNames(e$ind$Mean, e$ind$Domain); tru <- D$truth[names(est)]; uns <- !e$ind$sampled
  rel <- if (D$tr == "log") 100 * (est / tru - 1) else 100 * (est - tru)
  c(rmse_all = sqrt(mean(rel^2)), rmse_uns = sqrt(mean(rel[uns]^2)))
}
for (design in designs) for (seed in seeds) {
  fn <- file.path(out, sprintf("%s_%02d.rds", design, seed))
  if (file.exists(fn)) next
  D <- make(design, seed)
  X <- megb_design(D$smp, D$pop, D$cov)$smp
  tr <- megb_transformation(D$tr, D$smp[[D$outcome]])
  y <- tr$forward(D$smp[[D$outcome]]); dom <- as.character(D$smp$dom); w <- D$smp$w
  t0 <- proc.time()[["elapsed"]]
  tu <- suppressMessages(suppressWarnings(megb_tune(y, X, dom, weights = w, grid = grid, n_splits = 2, search = "full",
                                                    seed = seed, cores = cores)))
  secs <- proc.time()[["elapsed"]] - t0
  SE2 <- get(".SE2", globalenv()); rm(".SE2", envir = globalenv())
  tab <- tu$table
  acc <- t(vapply(seq_len(nrow(tab)), function(g)
    accuracy(D, utils::modifyList(megb_params(), as.list(tab[g, c("max_depth", "min_child_weight")])), seed), c(0, 0)))
  saveRDS(list(design = design, seed = seed, table = tab, SE2 = SE2, acc = acc, secs = secs,
               n_d = as.numeric(table(dom)[dimnames(SE2)[[1]]])), fn)
  cat(sprintf("%s seed %d  %.0fs  full picks depth %g mcw %g\n", design, seed, secs,
              tab$max_depth[tab$chosen], tab$min_child_weight[tab$chosen]))
}
