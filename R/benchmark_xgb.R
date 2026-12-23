# Internal documentation -------------------------------------------------------

# Benchmark function for the EBP with a national value--------------------------

# This function is called within the EBP-function and the agruments benchmark
# and benchmark_type are documented there.



# Benchmark function for the EBP with a variable domain value ------------------

# This function is called within the EBP-function and the agruments benchmark
# and benchmark_type are documented there.

# .cache: optional environment for callers that benchmark many replicates of one fit (megb's bootstrap). The domain list and the domain -> benchmark-group
# crosswalk depend only on framework$pop_data, so they are computed on the first call and reused; the values are the ones computed without the cache.
benchmark_xgb_level <- function (point_estim, framework, fixed, benchmark,
                                 benchmark_type, benchmark_level,benchmark_weights = NULL, .cache = NULL,
                                 boundary = "agresti_coull") {

  # Alignment guard. The point estimates must carry their domain labels (point_estim$ind$Domain): they are matched
  # to domains BY NAME below, so their order is free, but they must cover exactly the domains of pop_data, once each.
  # Unlabelled estimates are refused. Assuming unique(pop_data[[domains]]) order benchmarked every bootstrap replicate
  # of megb() under another domain's group whenever the estimates were in a different order (povmap 1.0.6 and earlier).
  if (is.null(point_estim$ind$Domain)) {
    stop("benchmark_xgb_level: point_estim$ind needs a 'Domain' column with the domain labels of the estimates; ",
         "estimates are matched to domains by name, never by position.")
  }
  .pe_dom  <- as.character(point_estim$ind$Domain)
  .pop_dom <- if (!is.null(.cache) && !is.null(.cache$pop_dom)) .cache$pop_dom else as.character(unique(framework$pop_data[[framework$domains]]))
  if (!is.null(.cache) && is.null(.cache$pop_dom)) .cache$pop_dom <- .pop_dom
  if (length(.pe_dom) != length(point_estim$ind$Mean) || anyDuplicated(.pe_dom) || !setequal(.pe_dom, .pop_dom)) {
    stop(sprintf(paste0("benchmark_xgb_level: the labelled point estimates do not ",
      "cover the domains of pop_data[['%s']] exactly once (%d labels, %d domains, %d not in pop_data)."),
      framework$domains, length(.pe_dom), length(.pop_dom), length(setdiff(.pe_dom, .pop_dom))))
  }

  if (!is.numeric(benchmark)) {
    benchmark_ <- collapse::fmean(framework$smp_data[[paste0(fixed[2])]],g=framework$smp_data[,benchmark_level],w=framework$smp_data[,framework$smp_weights])
    benchmark_ <- data.frame(benchmark_,names(benchmark_))
    colnames(benchmark_) <- c("Mean",benchmark_level)
  }
    else {
  benchmark_ <- as.data.frame(benchmark)
  benchmark_[,benchmark_level] <- names(benchmark)
  colnames(benchmark_) <- c("Mean",benchmark_level)
    }


  # Label each point estimate with its domain (the labels the guard above has verified).
  dom_labels <- .pe_dom
  benchmark_df <- data.frame(point_estim$ind$Mean, dom_labels, 1:length(point_estim$ind$Mean))
  colnames(benchmark_df) <- c("point_estim",framework$domains,"order")
  crosswalk <- if (!is.null(.cache) && !is.null(.cache$crosswalk)) .cache$crosswalk else {
    cw <- data.frame(unique(framework$pop_data[,c(framework$domains,benchmark_level)]))
    colnames(cw) <- c(framework$domains,benchmark_level)
    if (!is.null(.cache)) .cache$crosswalk <- cw
    cw
  }
  benchmark_df <- merge(benchmark_df,crosswalk,by=framework$domains,all.x=T,sort=F)
  benchmark_df <- merge(benchmark_df,benchmark_,by=benchmark_level,all.x=T,sort=F)
  # unfortunately because it is a many to one merge the sort order is not preserved, so we need to reorder by hand
  benchmark_df <- benchmark_df[order(benchmark_df$order),]
  # Domain population totals, matched to benchmark_df BY NAME. They were bound by
  # position, but fsum() returns groups in sorted order when collapse's `sort`
  # option is TRUE (its default, and the state of every PSOCK bootstrap worker)
  # and in first-appearance order when it is FALSE (set by xgb() on the master),
  # so on a worker each domain took another domain's population weight.
  popwts <- collapse::fsum(framework$pop_data[,framework$pop_weights],g=framework$pop_data[,framework$domains],use.g.names=TRUE)
  benchmark_df[[framework$pop_weights]] <- as.numeric(popwts[as.character(benchmark_df[[framework$domains]])])
  if (anyNA(benchmark_df[[framework$pop_weights]]))
    stop("benchmark_xgb_level: no population total for some domains of the point estimates")
  weighted_pe <- data.frame(collapse::fmean(benchmark_df$point_estim,g=benchmark_df[,benchmark_level],w=benchmark_df[,framework$pop_weights],TRA=1))
  colnames(weighted_pe) <- "weighted_pe"
  benchmark_df <- data.frame(benchmark_df,weighted_pe)

  if (benchmark_type == "ratio" | benchmark_type=="ratio_bound") {
      #ratio benchmarking
        benchmark_df$xgb_bench <- benchmark_df$point_estim*(benchmark_df$Mean/benchmark_df$weighted_pe)
        # For benchmark levels with no survey data, do no benchmarking
        benchmark_df$xgb_bench[is.na(benchmark_df$Mean)]<-benchmark_df$point_estim[is.na(benchmark_df$Mean)]
  }
  if (benchmark_type=="ratio_complement") {
          factors_complement <- (1-benchmark_df$Mean)/(1-benchmark_df$weighted_pe)
          benchmark_df$xgb_bench <- 1-(1-benchmark_df$point_estim)*factors_complement
          benchmark_df$xgb_bench[is.na(benchmark_df$Mean)]<-benchmark_df$point_estim[is.na(benchmark_df$Mean)]
  }
  if (benchmark_type=="logit_raking") {
    eps <- 1e-7
    pe_clamped <- pmax(eps, pmin(1 - eps, benchmark_df$point_estim))
    logit_pe <- log(pe_clamped / (1 - pe_clamped))
    benchmark_df$xgb_bench <- benchmark_df$point_estim  # initialize
    levels <- unique(benchmark_df[, benchmark_level])
    # Agresti-Coull boundary target (NOT upstream, opt-in; default off = unchanged): options(povmap.bench_boundary_ac = <named numeric vector, design-effective n per benchmark group>)
    # replaces a target at or below eps / at or above 1 - eps by (n p + 2) / (n + 4), p the target clipped to [0, 1], and rakes to it (the clamp of the ward predictions is unchanged).
    # Applies to the real fit and to every replicate, which both come through here. Groups without an n keep the boundary rule below.
    .ac_n <- getOption("povmap.bench_boundary_ac")
    # boundary = "model" (megb() and xgb() argument bench_boundary) pools the target with the group's own model-based mean instead of with 1/2:
    # (n p + 4 m) / (n + 4), m the population-weighted mean of the estimates clamped to [0, 1]. The weight 4 is the Agresti-Coull one, whose rule is
    # the case m = 1/2. It then always computes n, also under povmap.bench_boundary_ac = FALSE, and uses n = 1 for a group without one.
    # boundary = "estimated" does the same with an estimated weight k instead of 4 (.bench_boundary_weight()): (n p + k m) / (n + k).
    .bd_model <- boundary %in% c("model", "estimated")
    if (.bd_model && isFALSE(.ac_n)) .ac_n <- NULL
    # Default ON (2026-11-05): when the option is unset, n is the Kish effective sample size of the sample weights in the benchmark group, divided by the pooled DEFF (at least 1) of options(povmap.bench_boundary_deff) (scalar), else computed from options(povmap.bench_boundary_se) (named direct SEs per group), else 1. Opt out with options(povmap.bench_boundary_ac = FALSE). A supplied named vector overrides.
    if (is.null(.ac_n)) {
      if (is.null(.cache$ac_n)) {
        .sw <- if (is.null(framework$smp_weights)) rep(1, nrow(framework$smp_data)) else framework$smp_data[[framework$smp_weights]]; .sg <- as.character(framework$smp_data[[benchmark_level]])
        .dd <- getOption("povmap.bench_boundary_deff")
        .se <- getOption("povmap.bench_boundary_se")
        if (is.null(.dd) && !is.null(.se)) {
          # pooled DEFF as in the overnight runs: deff_g = se_g^2 * neff_g / (p_g (1 - p_g)), median over groups with 0.02 < p < 0.98, at least 1
          .neff <- tapply(.sw, .sg, function(w) { w <- w[is.finite(w)]; sum(w)^2 / sum(w^2) })
          .pg <- tapply(seq_along(.sw), .sg, function(i) stats::weighted.mean(framework$smp_data[[paste0(fixed[2])]][i], .sw[i], na.rm = TRUE))
          .sev <- as.numeric(.se[names(.neff)]); .dg <- .sev^2 * as.numeric(.neff) / (as.numeric(.pg) * (1 - as.numeric(.pg)))
          .ok <- is.finite(.dg) & as.numeric(.pg) > 0.02 & as.numeric(.pg) < 0.98
          .dd <- if (any(.ok)) max(stats::median(.dg[.ok]), 1) else 1
        }
        if (is.null(.dd)) .dd <- 1   # no design information in the package: supply povmap.bench_boundary_deff or povmap.bench_boundary_se
        .dd <- max(.dd, 1e-8)
        .cache$ac_n <- tapply(.sw, .sg, function(w) { w <- w[is.finite(w)]; max(sum(w)^2 / sum(w^2) / .dd, 1) })
      }
      .ac_n <- .cache$ac_n
    } else if (isFALSE(.ac_n)) .ac_n <- NULL
    .bd_wt <- NULL
    if (boundary == "estimated") {
      .first <- match(levels, benchmark_df[, benchmark_level]); .tg <- benchmark_df$Mean[.first]
      if (any(.tg <= eps | .tg >= 1 - eps, na.rm = TRUE)) {
        if (is.null(.cache$phi)) .cache$phi <- .bench_boundary_phi(framework$smp_data[[paste0(fixed[2])]],
          if (is.null(framework$smp_weights)) NULL else framework$smp_data[[framework$smp_weights]], framework$smp_data[[benchmark_level]])
        .gm <- vapply(levels, function(l) { i <- which(benchmark_df[, benchmark_level] == l)
          stats::weighted.mean(pe_clamped[i], w = benchmark_df[i, framework$pop_weights]) }, numeric(1))
        .bd_wt <- .bench_boundary_weight(pmin(pmax(.tg, 0), 1), .gm, as.numeric(.ac_n[as.character(levels)]), .cache$phi)
      }
    }
    for (lev in levels) {
      idx <- benchmark_df[, benchmark_level] == lev
      target <- benchmark_df$Mean[idx][1]
      if (is.na(target)) {
        benchmark_df$xgb_bench[idx] <- benchmark_df$point_estim[idx]
        next
      }
      if (.bd_model && (target <= eps || target >= 1 - eps)) {
        .nn <- as.numeric(.ac_n[as.character(lev)]); if (length(.nn) != 1L || !is.finite(.nn)) .nn <- 1
        .mm <- stats::weighted.mean(pe_clamped[idx], w = benchmark_df[idx, framework$pop_weights])
        .kk <- if (is.null(.bd_wt)) 4 else .bd_wt$k
        .t0 <- min(max(target, 0), 1); target <- (.nn * .t0 + .kk * .mm) / (.nn + .kk)
        if (isTRUE(.cache$record_boundary)) {
          .row <- data.frame(group = as.character(lev), target = .t0, n = .nn, model_mean = .mm, model_weight = .kk, target_used = target, stringsAsFactors = FALSE)
          if (!is.null(.bd_wt)) .row <- cbind(.row, phi = .bd_wt$phi, rho_raw = .bd_wt$rho_raw, rho = .bd_wt$rho)
          .cache$boundary <- rbind(.cache$boundary, .row)
        }
      } else if (!is.null(.ac_n) && (target <= eps || target >= 1 - eps) && !is.na(.ac_n[as.character(lev)]) && is.finite(.ac_n[as.character(lev)])) {
        .nn <- as.numeric(.ac_n[as.character(lev)]); target <- (.nn * min(max(target, 0), 1) + 2) / (.nn + 4)
      }
      # Boundary targets: logit raking cannot reach exactly 0 or 1
      if (target <= eps) {
        benchmark_df$xgb_bench[idx] <- 0
        next
      }
      if (target >= 1 - eps) {
        benchmark_df$xgb_bench[idx] <- 1
        next
      }
      wts <- benchmark_df[idx, framework$pop_weights]
      logit_i <- logit_pe[idx]
      # Find additive shift c such that weighted mean of logit_inv(logit_i + c) = target
      obj <- function(c) {
        adjusted <- exp(logit_i + c) / (1 + exp(logit_i + c))
        weighted.mean(adjusted, w = wts) - target
      }
      # Check if shift is needed
      if (abs(obj(0)) < 1e-12) {
        benchmark_df$xgb_bench[idx] <- pe_clamped[idx]
        next
      }
      sol <- uniroot(obj, interval = c(-50, 50), tol = 1e-10)
      adjusted <- exp(logit_i + sol$root) / (1 + exp(logit_i + sol$root))
      benchmark_df$xgb_bench[idx] <- adjusted
    }
  }
  if (benchmark_type=="ratio_bound") {
    max <- collapse::fmax(benchmark_df$xgb_bench,g=benchmark_df[,benchmark_level],TRA=1)
    factors_complement <- (1-benchmark_df$Mean)/(1-benchmark_df$weighted_pe)
    benchmark_df$xgb_bench[max>1] <- 1-(1-benchmark_df$point_estim[max>1])*factors_complement[max>1]
    benchmark_df$xgb_bench[is.na(benchmark_df$Mean)]<-benchmark_df$point_estim[is.na(benchmark_df$Mean)]
  }

# check
#a <- collapse::fmean(benchmark_df$xgb_bench,g=benchmark_df$state_,w=benchmark_df$population)

  if (is.list(point_estim)) {
    point_estim_bench <- data.frame(benchmark_df$point_estim, benchmark_df$xgb_bench)
  } else {
    point_estim_bench <- as.matrix(data.frame(benchmark_df$point_estim, benchmark_df$xgb_bench))
  }
  colnames(point_estim_bench)[1:2] <- c("Mean","Mean_bench")
  return(point_estim_bench)
}

# Weight of the model for benchmark targets of exactly 0 or 1 under bench_boundary = "estimated", in sample rows.
# t: the targets of all benchmark groups; m: their population-weighted means of the estimates before benchmarking; n: effective
# number of sample rows; phi: see .bench_boundary_phi(). Groups without a target or a sample row do not count.
# The sampling variance of t is about phi m (1 - m) / n, and the variance of the model's error at group level is taken as
# rho m (1 - m). rho is the mean squared gap between t and m net of the sampling variance (rho_raw, not below 0), pooled over the
# groups and pulled to rho0 with the weight of S0 groups, because few groups say little about it and rho_raw is often 0.
# The best linear combination of t and m then gives m the weight k = phi / rho against n for t.
.bench_boundary_weight <- function(t, m, n, phi, rho0 = 0.05, S0 = 10) {
  ok <- is.finite(t) & is.finite(m) & is.finite(n); t <- t[ok]; m <- m[ok]; n <- n[ok]
  q <- m * (1 - m); S <- length(t)
  rho_raw <- if (S) max(0, sum((t - m)^2 - phi * q / n) / sum(q)) else 0
  rho <- (S * rho_raw + S0 * rho0) / (S + S0)
  list(k = phi / rho, phi = phi, rho_raw = rho_raw, rho = rho)
}

# Variance of a sample row's outcome within a benchmark group as a share of its upper bound p (1 - p), pooled over the groups.
# About 1 for a 0/1 outcome, lower for a poverty gap or for EA means. 1 when the sample does not give it.
.bench_boundary_phi <- function(y, w, g) {
  if (is.null(w)) w <- rep(1, length(y))
  ok <- is.finite(y) & is.finite(w) & w > 0 & !is.na(g)
  v <- vapply(split(which(ok), as.character(g[ok])), function(i) {
    p <- stats::weighted.mean(y[i], w[i]); n <- sum(w[i])^2 / sum(w[i]^2)
    c(if (n > 1 + 1e-8) stats::weighted.mean((y[i] - p)^2, w[i]) * n / (n - 1) else NA_real_, p * (1 - p))
  }, numeric(2))
  use <- is.finite(v[1, ]); phi <- min(1, sum(v[1, use]) / sum(v[2, use]))
  if (is.finite(phi) && phi > 0) phi else 1
}
