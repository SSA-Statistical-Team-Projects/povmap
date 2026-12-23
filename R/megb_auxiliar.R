# Internal helper: domain summary info used by megb_em
data_info <- function(dom_name, pop, smp) {
  in_dom    <- unique(smp[[dom_name]])
  total_dom <- unique(pop[[dom_name]])
  oosamp    <- !total_dom %in% in_dom

  list(
    n_surv  = length(smp[[dom_name]]),
    n_pop   = length(pop[[dom_name]]),
    d_out   = sum(oosamp),
    d_in    = length(in_dom),
    d_total = length(total_dom),
    ni_smp  = table(smp[[dom_name]]),
    ni_pop  = table(pop[[dom_name]]),
    dom_name = dom_name
  )
}

# Internal: conditional variance of the area random effect, per domain, from the lmer fit that
# predicts it (so the two cannot disagree). For a domain with data this is lme4's conditional
# (posterior) variance of the BLUP, sigma_b^2 (1 - gamma_i) with gamma_i = sigma_b^2 W_i /
# (sigma_b^2 W_i + sigma_e^2), W_i the domain's summed weights (n_i when unweighted); for a
# domain without data predict(allow.new.levels = TRUE) sets the effect to 0 and the variance
# is the full sigma_b^2. Returns a numeric vector aligned to `domains`.
.megb_re_condvar <- function(lmefit, domains) {
  re <- lme4::ranef(lmefit, condVar = TRUE)
  if (length(re) != 1L || ncol(re[[1L]]) != 1L)
    stop("megb: the random-effect variance correction supports a single random intercept.")
  pv  <- as.numeric(attr(re[[1L]], "postVar"))
  sb2 <- as.data.frame(lme4::VarCorr(lmefit))$vcov[1L]
  out <- rep(sb2, length(domains))
  m   <- match(as.character(domains), rownames(re[[1L]]))
  out[!is.na(m)] <- pv[m[!is.na(m)]]
  out
}

# Internal: the Jensen-corrected back-transformation used by megb() and its bootstrap. It takes the
# transformed prediction and re_var, the conditional variance of the area random effect behind it
# (see .megb_re_condvar), which is added to sigma2_e; re_var = 0 gives the unit-error-only form.
# Built with a lean captured environment (scalars + the package namespace) so parallel workers
# do not serialise the full megb() scope (~1.5 GiB).
.megb_make_corrected_bt <- function(sigma2_e, transformation, ls_lambda = NULL, arcsin_plain = FALSE) {
  # arcsin_plain = TRUE (megb(arcsin_backtransform = "plain"), arcsin only): the plain sin^2, with no Jensen term and no
  # random-effect variance, for every use of the back-transformation (point estimate, bootstrap area estimates and truth,
  # benchmark target). The same function REStat's wrapper _ct4_megb_task_bt.R puts in place of the exact form.
  if (isTRUE(arcsin_plain) && identical(transformation, "arcsin")) {
    # opt-in (NOT upstream, default off): options(povmap.boot_ea.bt = TRUE, povmap.boot_ea.var = <sigma^2_eta>) back-transforms with the exact normal mean E[sin^2(x)], x ~ N(theta, ea_var + re_var),
    # i.e. 1/2 - 1/2 cos(2 theta) exp(-2 (ea_var + re_var)): ea_var is the EA-level effect inside the area, re_var the area effect's conditional variance (sampled areas) or sigma_u^2 (unsampled).
    # sigma2_e = 0 (the fixed benchmark target built in megb()) stays plain. Applied wherever corrected_bt is: point estimate, replicate estimates, and the world truth.
    .eav <- getOption("povmap.boot_ea.var")
    if (isTRUE(getOption("povmap.boot_ea.bt", FALSE)) && is.numeric(.eav) && length(.eav) == 1L && is.finite(.eav) && .eav >= 0 && sigma2_e > 0) {
      eb_bt <- function(hat_t, re_var = 0) arcsin_expected_back(hat_t, .eav + re_var)
      attr(eb_bt, "uses_re_var") <- TRUE
      environment(eb_bt) <- list2env(list(.eav = .eav), parent = getNamespace("povmap"))
      return(eb_bt)
    }
    plain_bt <- function(hat_t, re_var = 0) arcsin_transform_back(hat_t)
    attr(plain_bt, "uses_re_var") <- FALSE
    environment(plain_bt) <- list2env(list(), parent = getNamespace("povmap"))
    return(plain_bt)
  }
  corrected_bt <- function(hat_t, re_var = 0) {
    s2 <- .sigma2 + re_var
    if (all(s2 == 0) || .transf %in% c("no", "logistic")) {
      return(switch(.transf,
        "no"        = hat_t,
        "log"       = exp(hat_t),
        "log.shift" = exp(hat_t) - .ls_lam,
        "arcsin"    = arcsin_transform_back(hat_t),
        "logistic"  = logit_transform_back(hat_t),
        "poisson"   = expm1(hat_t),
        hat_t
      ))
    }
    switch(.transf,
      "log"       = exp(hat_t + 0.5 * s2),
      "log.shift" = exp(hat_t + 0.5 * s2) - .ls_lam,
      "poisson"   = pmax(0, expm1(hat_t + 0.5 * s2)),
      "arcsin"    = arcsin_expected_back(hat_t, s2),
      hat_t
    )
  }
  # The random-effect variance enters only for the log, log.shift, poisson and arcsin back-transformations;
  # for 'no' and 'logistic' callers skip .megb_re_condvar (see .megb_re_var).
  attr(corrected_bt, "uses_re_var") <- transformation %in% c("log", "log.shift", "poisson", "arcsin")
  environment(corrected_bt) <- list2env(
    list(.sigma2 = sigma2_e, .transf = transformation,
         .ls_lam = if (transformation == "log.shift") ls_lambda else NULL),
    parent = getNamespace("povmap")
  )
  corrected_bt
}

# Internal: re_var argument for a corrected_bt: the conditional random-effect variances when the
# back-transformation uses them, otherwise zeros (untransformed and logistic megb run as before).
.megb_re_var <- function(corrected_bt, lmefit, domains) {
  # lmefit may be a fastmegb::megb_fit, whose conditional variances average over the
  # EM iterates its predictions average over.
  if (isTRUE(attr(corrected_bt, "uses_re_var")) && inherits(lmefit, "megb_fit")) {
    .require_fastmegb()
    return(fastmegb::megb_condvar(lmefit, domains))
  }
  if (isTRUE(attr(corrected_bt, "uses_re_var"))) .megb_re_condvar(lmefit, domains)
  else rep(0, length(domains))
}

# Internal: the benchmark groups that have a target in the real fit. benchmark_xgb_level leaves every other group
# unbenchmarked (Mean_bench = Mean), for example a group with no sampled unit under internal benchmarking, or a group
# missing from (or NA in) a supplied target. The bootstrap must leave those groups unbenchmarked too, so it draws no
# target error for them and needs no standard error for them. The rule is the one benchmark_xgb_level applies: a
# numeric target counts where it is finite, and an internal target counts where the weighted sample mean of the
# outcome is finite. `benchmark` is the user's benchmark, or a data.frame with columns benchmark_level and Mean.
.megb_bench_target_groups <- function(benchmark, fwk, benchmark_level, fixed) {
  if (is.data.frame(benchmark))
    benchmark <- stats::setNames(as.numeric(benchmark[["Mean"]]), as.character(benchmark[[benchmark_level]]))
  if (is.numeric(benchmark)) return(unique(names(benchmark)[is.finite(benchmark)]))
  y <- fwk$smp_data[[paste0(fixed[2])]]
  g <- as.character(fwk$smp_data[[benchmark_level]])
  w <- if (is.null(fwk$smp_weights)) rep(1, length(y)) else fwk$smp_data[[fwk$smp_weights]]
  ok <- is.finite(y) & is.finite(w) & !is.na(g)
  m <- tapply(y[ok] * w[ok], g[ok], sum) / tapply(w[ok], g[ok], sum)
  names(m)[is.finite(m)]
}

# Internal: the benchmark group of each domain, NA where the group has no target, so that perturb_benchmark leaves it alone.
.megb_keep_targeted <- function(grp, target_groups) {
  grp <- as.character(grp)
  if (!is.null(target_groups)) grp[!grp %in% target_groups] <- NA_character_
  grp
}

# Internal: the B x G draws of the benchmark-target error, N(0, se_g^2), shared by perturb_benchmark and
# bench_target = "truth". Generated once from a stream of their own (seed + 7919); the caller RNG state is restored.
# Returns list(draws = B x G matrix named by group, with attribute "se" the per-group SD). `what` prefixes the messages.
.megb_bench_draws <- function(benchmark_target_se, groups, B, seed, allow_zero, what = "perturb_benchmark") {
  nm <- names(benchmark_target_se)
  if (is.null(nm)) stop(what, ": benchmark_target_se must be a named vector keyed by benchmark_level group.")
  se <- stats::setNames(rep(NA_real_, length(groups)), groups)
  hit <- intersect(groups, nm)
  se[hit] <- as.numeric(benchmark_target_se[hit])
  .check_benchmark_se(se[hit], "benchmark_target_se", allow_zero)
  if (anyNA(se)) stop(sprintf("%s: benchmark_target_se is missing %d of %d benchmark groups: %s", what,
                              sum(is.na(se)), length(se), paste(names(se)[is.na(se)], collapse = ", ")))
  old <- if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) get(".Random.seed", envir = globalenv()) else NULL
  on.exit(if (is.null(old)) { if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv()) }
          else assign(".Random.seed", old, envir = globalenv()), add = TRUE)
  set.seed(as.integer(seed) + 7919L)
  pert <- matrix(stats::rnorm(B * length(se), mean = 0, sd = rep(se, each = B)), nrow = B, ncol = length(se),
                 dimnames = list(NULL, names(se)))
  list(draws = pert, se = stats::setNames(as.numeric(se), names(se)))
}

# Internal: the clamp for a benchmark target or a perturbed replicate. The lower clamp only where the transformation is
# undefined at or below 0 (arcsin, log, poisson); log.shift (defined above -lambda), logistic and "no" are not clamped.
# The upper clamp is for arcsin only.
.megb_bench_bounds <- function(transformation) {
  c(lo = if (transformation %in% c("arcsin", "log", "poisson")) 1e-9 else -Inf,
    hi = if (transformation == "arcsin") 1 - 1e-9 else Inf)
}

# Internal: bench_target = "truth". The target of each replicate: the simulated truth of every benchmark group,
# aggregated from the domain truths with the weights benchmark_xgb_level aggregates the estimate with (the domain
# population totals), plus that replicate's draw of the target error, clamped. tau_pc: D x B domain truths on the
# original scale (rows in the order of `domains`); dom_group / dom_w: group and population total of each domain, named
# by domain label; draws: B x G (columns named by group). Returns a G x B matrix (rows named by group); column b is
# the target of replicate b. dist = "beta" (se: the G standard errors, named by group) turns the same draws into beta
# draws inside (0, 1), see .megb_beta_target(), and lo and hi are not used.
.megb_target_star <- function(tau_pc, domains, dom_group, dom_w, draws, lo = -Inf, hi = Inf, dist = "normal", se = NULL) {
  dom_chr <- as.character(domains)
  g_of <- as.character(dom_group[match(dom_chr, names(dom_group))])
  w <- as.numeric(dom_w[match(dom_chr, names(dom_w))])
  if (anyNA(w)) stop("bench_target = \"truth\": no population total for some domains of the bootstrap truth.")
  groups <- colnames(draws)
  T0 <- matrix(NA_real_, nrow = length(groups), ncol = ncol(tau_pc), dimnames = list(groups, NULL))
  for (k in seq_along(groups)) {
    r <- which(g_of == groups[k])
    T0[k, ] <- colSums(tau_pc[r, , drop = FALSE] * w[r]) / sum(w[r])
  }
  if (identical(dist, "beta")) return(.megb_beta_target(T0, t(draws), se[groups]))
  pmin(pmax(T0 + t(draws), lo), hi)
}

# Internal: bench_target_dist = "beta". Replicate targets inside (0, 1) for an outcome bounded by 0 and 1, binary or not.
# m: G x B simulated group truths; draws: G x B draws from N(0, se^2); se: length G. Each target is the quantile of a beta
# distribution with mean m and standard deviation se at the probability pnorm(draws / se), so no new random numbers are
# used, and away from 0 and 1 the target is close to m + draws. Two cases have no such beta distribution, or only one with
# its mass piled up at a bound. (1) When se is large relative to the distance of m to the nearer bound, the standard
# deviation is reduced to the largest one whose beta density stays finite at that bound (smaller shape parameter 1, a
# standard deviation of about that distance). The mean stays m. (2) A truth outside (0, 1), which transformation = "no"
# can give, is moved to the nearest of eps and 1 - eps. The targets themselves are kept in [eps, 1 - eps], inside the
# range where benchmark_xgb_level(benchmark_type = "logit_raking") applies its rule for targets on the boundary (1e-7).
# Returns the targets, with attributes "reduced" and "outside", G x B logical matrices that mark cases (1) and (2).
.megb_beta_target <- function(m, draws, se, eps = 1e-6) {
  se <- matrix(as.numeric(se), nrow(m), ncol(m))
  outside <- m <= 0 | m >= 1
  mc <- pmin(pmax(m, eps), 1 - eps)
  d  <- pmin(mc, 1 - mc)                          # distance to the nearer bound
  vmax <- d^2 * (1 - d) / (1 + d)                 # variance of the beta with mean mc and smaller shape 1
  reduced <- se^2 > vmax
  k  <- mc * (1 - mc) / pmin(se^2, vmax) - 1      # sum of the two shapes
  out <- mc
  r <- which(se > 0)
  out[r] <- stats::qbeta(stats::pnorm(draws[r] / se[r]), (mc * k)[r], ((1 - mc) * k)[r])
  out[] <- pmin(pmax(out, eps), 1 - eps)
  structure(out, reduced = reduced & !outside, outside = outside)
}

# Internal: megb()'s bench_target_dist. explicit: whether the user gave it. "beta" needs a drawn target
# (bench_target = "truth" in the bootstrap) and an outcome and targets in [0, 1]. An explicit "beta" that does not
# apply is an error. A "beta" that is only the default falls back to "normal", so the default can be changed in
# megb()'s signature alone.
.megb_resolve_target_dist <- function(dist, explicit, drawn, y = NULL, targets = NULL) {
  if (dist != "beta") return("normal")
  y <- y[is.finite(y)]; targets <- targets[is.finite(targets)]
  why <- if (!drawn) "it needs a benchmark, bench_target = \"truth\", mse = TRUE and uncertainty = \"bootstrap\""
         else if (length(y) && (min(y) < 0 || max(y) > 1)) "the outcome has values outside [0, 1]"
         else if (length(targets) && (min(targets) < 0 || max(targets) > 1)) "some benchmark targets lie outside [0, 1]"
  if (is.null(why)) return("beta")
  if (explicit) stop("bench_target_dist = \"beta\" does not apply: ", why, ".", call. = FALSE)
  "normal"
}

# Internal: the table bench_target_check of a fit with bench_target_dist = "beta", one row per benchmark group.
# truth: G x B group truths; target: the beta targets of .megb_target_star(); draws: B x G normal draws of the target error.
.megb_target_check <- function(truth, target, draws, se) {
  g <- rownames(target); normal <- truth + t(draws[, g, drop = FALSE])
  data.frame(group = g, target_se = as.numeric(se[g]),
             truth_mean = rowMeans(truth), target_mean = rowMeans(target),
             error_rmse = sqrt(rowMeans((target - truth)^2)),
             normal_below_0 = rowMeans(normal <= 1e-7), normal_above_1 = rowMeans(normal >= 1 - 1e-7),
             se_reduced = rowMeans(attr(target, "reduced")), truth_outside = rowMeans(attr(target, "outside")),
             row.names = NULL, stringsAsFactors = FALSE)
}

# Internal: benchmark-target perturbation for megb, the same method as perturb_benchmark in xgb.
# A B x n_groups matrix of N(0, se^2) draws is generated once, before anything is applied, so parallel
# bootstrap workers need no RNG and the draws depend only on the seed. They are drawn from a stream of their
# own (seed + 7919), and the caller RNG state is restored, so perturb_benchmark = FALSE and TRUE leave the
# bootstrap itself unchanged. The draws are added to the benchmarked replicates, group by group, on the
# transformed scale (increment = draw x the local slope .perturb_slope, as in xgb) and back-transformed; for
# transformation "no" they are added directly. The truth side (tau_star_orig_bench) is not perturbed.
.megb_perturb_bench <- function(mse_est, benchmark_target_se, allow_zero, B, seed, dom_group,
                                transformation, transform_outcome, back_transform_outcome) {
  M <- mse_est$tau_b_bench
  grp_row <- as.character(dom_group)
  groups <- unique(grp_row[!is.na(grp_row)])
  bd <- .megb_bench_draws(benchmark_target_se, groups, B, seed, allow_zero, "perturb_benchmark")
  pert <- bd$draws; se <- bd$se
  keep <- if (is.null(mse_est$bench_keep)) seq_len(ncol(M)) else mse_est$bench_keep
  mse_est$tau_b_bench_unperturbed <- M
  b <- .megb_bench_bounds(transformation); lo <- b[["lo"]]; hi <- b[["hi"]]
  for (g in groups) {
    r <- which(grp_row == g)
    if (!length(r)) next
    noise <- matrix(pert[keep, g], nrow = length(r), ncol = ncol(M), byrow = TRUE)
    if (transformation == "no") {
      M[r, ] <- M[r, , drop = FALSE] + noise
    } else {
      dzdp <- .perturb_slope(mean(M[r, ], na.rm = TRUE), as.numeric(se[g]), transformation, transform_outcome)
      tb <- transform_outcome(pmin(pmax(as.vector(M[r, , drop = FALSE]), lo), hi))$y
      tb <- tb + as.vector(noise) * as.numeric(dzdp)
      M[r, ] <- matrix(back_transform_outcome(tb), nrow = length(r), ncol = ncol(M))
    }
  }
  mse_est$tau_b_bench <- M
  mse_est$benchmark_perturbation <- pert
  if (!is.null(mse_est$MSE_bench_estimates) && !is.null(mse_est$tau_star_orig_bench)) {
    mse_est$MSE_bench_estimates$Mean <- rowMeans((mse_est$tau_star_orig_bench - M)^2, na.rm = TRUE)
  }
  mse_est
}

# Internal: keep only the named columns of a data frame (data.table and non-data-frames returned unchanged).
# Used to cut what megb ships to parallel bootstrap workers; row order and column contents are untouched.
.megb_keep_cols <- function(df, cols) {
  if (!is.data.frame(df) || inherits(df, "data.table")) return(df)
  df[, intersect(names(df), cols), drop = FALSE]
}

# Internal: the framework as benchmark_fn needs it. benchmark_xgb_level / benchmark_ebp_national read only the
# domain, benchmark-level, outcome and weight columns of pop_data and smp_data (plus the small summary slots), so
# the census columns are dropped. Without this every parallel worker received a second full copy of the census.
.megb_lean_framework <- function(fwk, benchmark_level = NULL) {
  cols <- unique(c(fwk$domains, fwk$smp_domains, benchmark_level, fwk$pop_weights, fwk$smp_weights,
                   fwk$benchmark_weights, fwk$outcome, fwk$aggregate_to))
  fwk$pop_data <- .megb_keep_cols(fwk$pop_data, cols)
  fwk$smp_data <- .megb_keep_cols(fwk$smp_data, cols)
  fwk
}

# ── Nested-b consistency (NOT upstream, opt-in; default off = unchanged) ─────────────────────────────────────────────
# options(povmap.boot_ea.consist = TRUE) (needs povmap.boot_ea.var, .n_pop, .hh) makes the random-effect fit, the shrinkage and the e* pool use the nested sampling-error
# variance of an area's mean, b_i = ea_var (1/n_i - 1/N_i) + hh / n_eff_i (floored at povmap.boot_ea.floor x s2ref / n_eff_i), instead of the pooled sigma_e^2 / n_i.
# lme4 weights do this: the area's rows get weight w_ij * kappa_i with kappa_i = s2ref / (b_i * sum_j w_ij), so the fitted area-mean error variance is b_i * sigma^2 / s2ref
# (s2ref = ea_var + hh, the reference EA-level variance; sigma^2 ~ s2ref when the model holds). Returns a list per area, NULL when the option is off.
.megb_ea_nested_b <- function(dom, w = NULL) {
  if (!isTRUE(getOption("povmap.boot_ea.consist", FALSE))) return(NULL)
  ev <- getOption("povmap.boot_ea.var"); hh <- getOption("povmap.boot_ea.hh"); npm <- getOption("povmap.boot_ea.n_pop")
  if (!(is.numeric(ev) && length(ev) == 1L && is.finite(ev) && ev >= 0 && is.numeric(hh) && length(hh) == 1L && is.finite(hh) && hh >= 0 && !is.null(names(npm))))
    stop("povmap.boot_ea.consist needs povmap.boot_ea.var, .hh and .n_pop")
  dom <- as.character(dom); if (is.null(w)) w <- rep(1, length(dom))
  lev <- unique(dom); f <- factor(dom, levels = lev)
  n_i <- as.numeric(table(f)); a_i <- as.numeric(tapply(w, f, sum)); n_eff <- a_i^2 / as.numeric(tapply(w^2, f, sum))
  N_i <- as.numeric(npm[lev]); if (anyNA(N_i)) stop("povmap.boot_ea.n_pop misses some sampled areas")
  s2ref <- ev + hh; b0 <- s2ref / n_eff
  b_i <- pmax(ev * (1 / n_i - 1 / N_i) + hh / n_eff, getOption("povmap.boot_ea.floor", 0.05) * b0)
  list(lev = lev, f = f, n_i = n_i, a_i = a_i, n_eff = n_eff, N_i = N_i, s2ref = s2ref, b_i = b_i, ev = ev)
}
# lmer weights: w_ij * kappa_i (NULL weights = unit weights); returns w unchanged when the option is off
.megb_ea_lmm_weights <- function(dom, w = NULL) {
  nb <- .megb_ea_nested_b(dom, w); if (is.null(nb)) return(w)
  kap <- nb$s2ref / (nb$b_i * nb$a_i)
  (if (is.null(w)) 1 else w) * kap[as.integer(nb$f)]
}
# row scale of the e* draws: the drawn area mean then has variance t_i = b_i - ea_var (N_i - n_i) / N_i^2 (floored at 5% of b_i), because the world truth adds eta*
# (variance ea_var (N_i - n_i) / N_i^2) on top, so that the world's error d* - truth has the estimator's variance b_i. pool_sd: SD of the centred residual pool.
.megb_ea_e_scale <- function(dom, w, pool_sd) {
  nb <- .megb_ea_nested_b(dom, w); if (is.null(nb)) return(NULL)
  t_i <- pmax(nb$b_i - nb$ev * pmax(nb$N_i - nb$n_i, 0) / nb$N_i^2, 0.05 * nb$b_i)
  sc <- sqrt(t_i * nb$n_eff) / pool_sd
  sc[as.integer(nb$f)]
}

# Internal: the bounds megb(clip = ) clips the back-transformed unit predictions to, or NULL for none.
# FALSE (the default) or NULL: none. TRUE: [0, 1]. A vector c(lower, upper): those bounds.
.megb_resolve_clip <- function(clip) {
  if (is.null(clip) || isFALSE(clip)) return(NULL)
  if (isTRUE(clip)) return(c(0, 1))
  if (!is.numeric(clip) || length(clip) != 2L || anyNA(clip) || clip[1] > clip[2])
    stop("clip_units must be TRUE, FALSE or a vector c(lower, upper) with lower <= upper.")
  as.numeric(clip)
}

# Internal: a back-transformation whose output is clipped to bounds = c(lower, upper). It keeps the
# attributes of bt (uses_re_var, errors), except that "identity" is FALSE, because a clipped
# back-transformation is not linear (the leaves_only bootstrap then predicts every row). attr "unclipped"
# holds bt itself. The closure's frame holds only bt, lo, hi and keep, because the function is sent to bootstrap workers.
.megb_clip_bt <- function(bt, bounds) {
  force(bt); lo <- bounds[1]; hi <- bounds[2]; rm(bounds)
  keep <- attributes(bt)[setdiff(names(attributes(bt)), "srcref")]
  do.call(structure, c(list(function(hat_t, re_var = 0) pmin(pmax(bt(hat_t, re_var), lo), hi)),
                       keep[setdiff(names(keep), c("identity", "clip", "unclipped"))],
                       list(identity = FALSE, clip = c(lo, hi), unclipped = bt)))
}

# Internal: under transformation "no", warn when an outcome in [0, 1] (a proportion) gives domain estimates outside
# [0, 1]. Counts the Mean column and, when present, Mean_bench. The estimates are not changed. clipped: whether
# megb() clipped the unit predictions, in which case only benchmarking can move an estimate outside [0, 1].
.megb_warn_out_of_range <- function(ind, y, clipped = FALSE) {
  y <- y[is.finite(y)]
  if (!length(y) || min(y) < 0 || max(y) > 1) return(invisible(NULL))
  cols <- intersect(c("Mean", "Mean_bench"), names(ind))
  msgs <- character(0)
  for (cl in cols) {
    v <- ind[[cl]]
    lo <- sum(v < 0, na.rm = TRUE); hi <- sum(v > 1, na.rm = TRUE)
    if (lo + hi > 0)
      msgs <- c(msgs, sprintf("%s: %d of %d domains outside [0, 1] (%d below 0, %d above 1)",
                              cl, lo + hi, sum(!is.na(v)), lo, hi))
  }
  if (length(msgs))
    warning("The outcome lies in [0, 1], but some estimates do not. ", paste(msgs, collapse = "; "),
            ". The estimates are left unchanged. ",
            if (clipped) "The unit predictions were clipped to [0, 1], so benchmarking moved these estimates. Use clip = \"auto\" to clip the area estimates, another benchmark_type, or transformation = \"arcsin\" or \"logistic\"."
            else "Clip the area estimates with clip = \"auto\" (the default), or use transformation = \"arcsin\" or \"logistic\".",
            call. = FALSE)
  invisible(NULL)
}

# Internal: the back-transformation of megb()'s point estimate. errors = "empirical" smears the rescaled
# out-of-fold residuals of the fastmegb fit (smear = fit$smear: m_exp = mean exp(e), m_cos = mean cos(2e),
# m_sin = mean sin(2e)), with the area effect still normal with variance re_var. The formulas are those of
# fastmegb's back transformation. Falls back to corrected_bt (normal errors) where smearing does not apply
# or the moments are missing, with a message in the latter case. attr "errors" records what was used.
.megb_point_bt <- function(corrected_bt, errors, transformation, smear = NULL, ls_lambda = NULL,
                           arcsin_plain = FALSE) {
  normal <- function() { attr(corrected_bt, "errors") <- "normal"; corrected_bt }
  if (!identical(errors, "empirical") || !transformation %in% c("log", "log.shift", "poisson", "arcsin") ||
      (isTRUE(arcsin_plain) && identical(transformation, "arcsin")))
    return(normal())
  if (is.numeric(smear)) smear <- as.list(smear)   # fastmegb stores fit$smear as a named numeric vector
  ok <- is.list(smear) && all(vapply(c("m_exp", "m_cos", "m_sin"), function(k)
          is.numeric(smear[[k]]) && length(smear[[k]]) == 1L && is.finite(smear[[k]]), logical(1)))
  if (!ok) {
    message("megb(): errors = \"empirical\" needs the smearing moments of a fastmegb fit (lightgbm or xgboost engine and a ",
            "fastmegb version with megb_control(errors)). The point estimate uses normal errors instead.")
    return(normal())
  }
  m_exp <- smear$m_exp; m_cos <- smear$m_cos; m_sin <- smear$m_sin
  lam <- if (identical(transformation, "log.shift")) ls_lambda else 0
  f <- switch(transformation,
    "log"       = function(hat_t, re_var = 0) exp(hat_t + 0.5 * re_var) * m_exp,
    "log.shift" = function(hat_t, re_var = 0) exp(hat_t + 0.5 * re_var) * m_exp - lam,
    "poisson"   = function(hat_t, re_var = 0) pmax(0, exp(hat_t + 0.5 * re_var) * m_exp - 1),
    "arcsin"    = function(hat_t, re_var = 0) {
      mu <- pmax(0, pmin(hat_t, pi / 2))
      0.5 - 0.5 * exp(-2 * re_var) * (cos(2 * mu) * m_cos - sin(2 * mu) * m_sin)
    })
  environment(f) <- list2env(list(m_exp = m_exp, m_cos = m_cos, m_sin = m_sin, lam = lam),
                             parent = getNamespace("povmap"))
  attr(f, "uses_re_var") <- TRUE
  attr(f, "errors") <- "empirical"
  f
}
