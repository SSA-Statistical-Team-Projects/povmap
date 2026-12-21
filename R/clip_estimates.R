# Clipping of area estimates to the valid range of the statistic (megb() and xgb(), argument clip).
#
# The population mean of values that lie in [a, b] lies in [a, b]. Moving an estimate outside that range to the
# nearest bound therefore never moves it farther from the truth. megb() and xgb() estimate the mean of the outcome y,
# so the range comes from the support of y: "auto" gives [0, 1] when every y lies in [0, 1] (a 0/1 indicator, a
# share, a headcount or FGT rate, a Gini), [0, Inf) when every y is at least 0 (an income, a Theil index), and no
# clipping otherwise. The sample range [min(y), max(y)] is not used, because the population can reach values the
# sample does not (a share whose sample maximum is 0.97 still has 1 as its bound).

# Internal: the bounds c(lower, upper) that clip = gives for the outcome y, or NULL for no clipping. Bounds of
# -Inf and Inf on both sides are NULL too, so that every clip setting without a finite bound leaves the output as
# it was.
.resolve_clip_range <- function(clip, y, arg = "clip") {
  if (is.null(clip) || isFALSE(clip)) return(NULL)
  if (isTRUE(clip)) return(c(0, 1))
  if (is.character(clip)) {
    if (length(clip) != 1L || clip != "auto")
      stop(arg, " must be \"auto\", TRUE, FALSE or a vector c(lower, upper).", call. = FALSE)
    y <- y[is.finite(y)]
    if (!length(y)) return(NULL)
    if (min(y) >= 0 && max(y) <= 1) return(c(0, 1))
    if (min(y) >= 0) return(c(0, Inf))
    return(NULL)
  }
  if (!is.numeric(clip) || length(clip) != 2L || anyNA(clip) || clip[1] > clip[2])
    stop(arg, " must be \"auto\", TRUE, FALSE or a vector c(lower, upper) with lower <= upper.", call. = FALSE)
  clip <- as.numeric(clip)
  if (!is.finite(clip[1]) && !is.finite(clip[2])) return(NULL)
  clip
}

# Internal: x clipped to bounds (NA stays NA). Keeps the dimensions of a matrix.
.clip_values <- function(x, bounds) {
  if (is.null(bounds) || is.null(x)) return(x)
  x[] <- pmin(pmax(x, bounds[1]), bounds[2])
  x
}

# Internal: the number of finite values of x below and above the bounds.
.clip_count <- function(x, bounds) {
  if (is.null(bounds) || is.null(x)) return(c(below = 0L, above = 0L))
  x <- x[!is.na(x)]
  c(below = sum(x < bounds[1]), above = sum(x > bounds[2]))
}

# Internal: the table of clipped areas, one row per estimate and bound, from named vectors of the unclipped estimates.
.clip_table <- function(est, bounds) {
  if (!length(est)) return(data.frame(estimate = character(0), bound = character(0), value = numeric(0),
                                      n_areas = integer(0), stringsAsFactors = FALSE))
  do.call(rbind, lapply(names(est), function(nm) {
    n <- .clip_count(est[[nm]], bounds)
    data.frame(estimate = nm, bound = c("lower", "upper"), value = bounds, n_areas = as.integer(n),
               stringsAsFactors = FALSE)
  }))
}

# Internal: the message megb() and xgb() give when some areas were clipped.
.clip_message <- function(fun, tab, bounds) {
  tab <- tab[tab$n_areas > 0L, , drop = FALSE]
  if (!nrow(tab)) return(invisible(NULL))
  parts <- sprintf("%s: %d below %s, %d above %s",
                   unique(tab$estimate),
                   vapply(unique(tab$estimate), function(e) sum(tab$n_areas[tab$estimate == e & tab$bound == "lower"]), 0L),
                   format(bounds[1]),
                   vapply(unique(tab$estimate), function(e) sum(tab$n_areas[tab$estimate == e & tab$bound == "upper"]), 0L),
                   format(bounds[2]))
  message(sprintf("%s(): area estimates clipped to [%s, %s] (%s). See $clip.", fun, format(bounds[1]),
                  format(bounds[2]), paste(parts, collapse = "; ")))
  invisible(NULL)
}

# Internal: how far clipping moved the benchmarked estimates off their benchmark targets. For each benchmark group,
# the population-weighted mean of the benchmarked estimates before clipping (which the benchmark set to the target)
# and after clipping, with the weights benchmark_xgb_level() aggregates with (the domain's population total).
# domains: the domain of each element of before and after.
.clip_bench_gap <- function(domains, before, after, fwk, benchmark_level) {
  pop <- fwk$pop_data
  dom_col <- fwk$domains
  w_all <- if (!is.null(fwk$pop_weights) && fwk$pop_weights %in% names(pop)) as.numeric(pop[[fwk$pop_weights]])
           else rep(1, nrow(pop))
  dom_pop <- as.character(pop[[dom_col]])
  w_dom <- tapply(w_all, dom_pop, sum)
  domains <- as.character(domains)
  w <- as.numeric(w_dom[domains])
  grp <- if (is.null(benchmark_level)) rep("national", length(domains)) else {
    cw <- unique(data.frame(d = dom_pop, g = as.character(pop[[benchmark_level]]), stringsAsFactors = FALSE))
    cw$g[match(domains, cw$d)]
  }
  ok <- !is.na(grp) & is.finite(w) & is.finite(before) & is.finite(after)
  if (!any(ok)) return(NULL)
  g <- grp[ok]
  wm <- function(v) tapply(v[ok] * w[ok], g, sum) / tapply(w[ok], g, sum)
  b <- wm(before); a <- wm(after)
  nclip <- tapply(before[ok] != after[ok], g, sum)
  out <- data.frame(group = names(b), Mean_bench_before_clip = as.numeric(b), Mean_bench_after_clip = as.numeric(a[names(b)]),
                    gap = as.numeric(a[names(b)] - b), n_clipped = as.integer(nclip[names(b)]),
                    stringsAsFactors = FALSE)
  names(out)[1] <- if (is.null(benchmark_level)) "level" else benchmark_level
  rownames(out) <- NULL
  out
}
