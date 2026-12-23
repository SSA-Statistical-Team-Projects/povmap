.check_benchmark_se <- function(se, what, allow_zero, tol = 0) {
  # `tol` is 0 for a supplied SE (a caller's exact zero) and tiny for the internal estimate, which is computed from
  # deviations around a weighted mean and so is about 1e-15, not exactly 0, when every unit has the same outcome.
  # A zero, negative or non-finite standard error makes the benchmark-target perturbation meaningless (rnorm()
  # with sd = 0 adds nothing; a negative or non-finite sd gives NaN). The package does not substitute a value:
  # the right one depends on what the caller knows (e.g. the effective sample size behind an Agresti-Coull SE).
  show <- function(g) paste0(paste(utils::head(g, 10), collapse = ", "), if (length(g) > 10) sprintf(" (and %d more)", length(g) - 10) else "")
  g <- names(se)
  bad <- g[!is.finite(se) | se < 0]
  if (length(bad)) stop(sprintf(
    "perturb_benchmark: %s must be finite and non-negative; invalid for %d benchmark group(s): %s. Supply a valid standard error for them.",
    what, length(bad), show(bad)), call. = FALSE)
  zero <- g[se <= tol]
  if (length(zero)) {
    if (!isTRUE(allow_zero)) stop(sprintf(
      paste0("perturb_benchmark: %s is zero for %d benchmark group(s): %s. ",
             "With a zero standard error the perturbation adds no uncertainty there, and the intervals of those ",
             "domains collapse towards the benchmark target. This happens when the direct estimate sits on the ",
             "boundary of its range, e.g. a proportion of exactly 0 or 1. Supply a boundary-corrected standard ",
             "error, such as an Agresti-Coull standard error for a proportion at 0 or 1 (it needs the effective ",
             "sample size, which only you have). To proceed deliberately with a zero, set allow_zero_benchmark_se = TRUE."),
      what, length(zero), show(zero)), call. = FALSE)
    warning(sprintf("perturb_benchmark: allow_zero_benchmark_se = TRUE; %s is zero for %d group(s) (%s), so the perturbation adds no uncertainty there.",
                    what, length(zero), show(zero)), call. = FALSE)
  }
  invisible(se)
}

# Horvitz-Thompson variance of a weighted mean for each group.
# Returns a named numeric vector of variances (one entry per group).
# Formula: V_HT(ȳ_g) = n_g / ((n_g-1) * (Σw)²) * Σ w²(y - ȳ)²
# Equivalent to the with-replacement linearisation used by survey::svymean.
ht_var_weighted_mean <- function(y, w, g) {
  # Horvitz-Thompson / Hajek variance of a weighted MEAN (ratio estimator
  # yhat = sum(w y) / sum(w)) under Poisson sampling:
  #   sigma_hat^2 = (1 / (sum w)^2) * sum_i w_i (w_i - 1) (y_i - yhat)^2
  # The residual (y_i - yhat) is REQUIRED: sum w(w-1) y_i^2 is the variance of
  # the TOTAL (sum w y); for the ratio mean the deviations from the estimated
  # mean must be used, otherwise the variance scales with E[y^2] rather than the
  # dispersion of y and is grossly inflated for outcomes whose mean is far from
  # zero (e.g. a proportion near 0.6: ~7x too large in variance, ~3x in SE).
  # Census-validated: the centered form reproduces the design-based province
  # cluster-robust (Taylor) SE used elsewhere in the project (0.043 vs 0.044 for
  # DRC poverty); the uncentered form gave 0.144.
  g <- as.character(g)
  groups <- unique(g)
  result <- setNames(numeric(length(groups)), groups)
  for (grp in groups) {
    idx  <- g == grp
    y_g  <- y[idx];  w_g <- w[idx];  n_g <- sum(idx)
    if (n_g < 2L) { result[grp] <- NA_real_; next }
    ybar_g <- sum(w_g * y_g) / sum(w_g)
    result[grp] <- sum(w_g * (w_g - 1) * (y_g - ybar_g)^2) / sum(w_g)^2
  }
  result
}

# Forward and inverse maps for interval_scale = "transformed". They are self-contained and defined for the
# whole real line on the way back, so that every back-transformed bound is valid: arcsin returns to [0, 1]
# (as arcsin_transform_back does), log to the positive half line, sqrt to the non-negative one. They do not
# use the data-dependent shift of log_transform(): a log outcome must be positive, and the forward map floors
# its argument at a tiny positive number so that a replicate that is exactly 0 does not give -Inf.
.interval_scale_fns <- function(transformation) {
  switch(transformation,
    "no"     = list(to = function(y) y, from = function(t) t),
    "arcsin" = list(to = function(y) asin(sqrt(pmin(pmax(y, 0), 1))),
                    from = function(t) sin(pmax(0, pmin(t, pi / 2)))^2),
    "log"    = list(to = function(y) log(pmax(y, 1e-12)), from = function(t) exp(t)),
    "sqrt"   = list(to = function(y) sqrt(pmax(y, 0)), from = function(t) pmax(t, 0)^2),
    stop("interval_scale = \"transformed\" is implemented for transformation \"no\", \"arcsin\", \"log\" and \"sqrt\", not \"",
         transformation, "\".", call. = FALSE))
}

# Interval for one domain on the transformed scale. `est` is the point estimate, `rep_est` its replicates
# and `rep_truth` the simulated truths (NULL for the unbenchmarked interval, which uses the spread of the
# replicates around their own mean). The errors are centred on the transformed scale, their quantiles are
# added to the transformed estimate (the convention of the natural-scale interval) and the bounds are
# back-transformed. method = "basic" subtracts the reversed quantiles instead (the basic bootstrap interval for an
# error defined as estimate minus truth): [est - q(1 - a/2), est - q(a/2)].
.interval_transformed <- function(est, rep_est, rep_truth = NULL, fns, conf_level, method = "plus") {
  d <- if (is.null(rep_truth)) fns$to(rep_est) else fns$to(rep_est) - fns$to(rep_truth)
  d <- d - mean(d)
  q <- stats::quantile(d, probs = c((1 - conf_level) / 2, 1 - (1 - conf_level) / 2), names = FALSE)
  if (identical(method, "basic")) c(lower = fns$from(fns$to(est) - q[2]), upper = fns$from(fns$to(est) - q[1]))
  else c(lower = fns$from(fns$to(est) + q[1]), upper = fns$from(fns$to(est) + q[2]))
}

# Delta-method slope dz/dp of the transformation at a benchmark group's mean benchmarked rate. xgb() uses it to turn the
# rate-scale benchmark-target SE into an increment on the transformed scale (benchmark-target perturbation).
# For arcsin the slope, 1 / (2 sqrt(p (1 - p))), is unbounded at 0 and 1. A group benchmarked to a target on the boundary has
# its mean benchmarked rate there; the slope was then taken at about 1e-9, i.e. about 100 (a finite difference over 1e-4), so a positive target SE (e.g. an
# Agresti-Coull SE of 0.5 percentage points) became a perturbation of order a radian: half the replicates ended at 0 and the
# rest spread over (0, 1), and the upper bounds of the group's domains reached 0.1 to 0.6. (With an SE of exactly 0 the product
# was 0 and hid this.) The slope is now taken at no less than the target SE from either bound: the rate is clamped into
# [se, 1 - se]. A group whose mean rate lies at least one SE from the boundary is unchanged (the clamp does not bind), as are
# the other transformations. Found by the DRC audit (ROUND3_RESULTS_20261008.md, section 4).
.perturb_slope <- function(pbar, se, transformation, transform_outcome) {
  lo <- 1e-9
  hi <- if (transformation == "arcsin") 1 - 1e-9 else Inf
  pbar <- min(max(pbar, lo), hi)
  if (transformation == "arcsin" && is.finite(se) && se > 0)
    pbar <- if (se >= 0.5) 0.5 else min(max(pbar, se), 1 - se)
  eps <- 1e-4
  p_hi <- min(pbar + eps, hi); p_lo <- max(pbar - eps, lo)
  as.numeric((transform_outcome(p_hi)$y - transform_outcome(p_lo)$y) / (p_hi - p_lo))
}

# Population-weighted mean of a per-cell bootstrap quantity within each domain.
# collapse::fmean() reads g = NULL as "no grouping" and w = NULL as "no
# weights", so a grouping or weight looked up with $ by a column name the data
# frame does not have (df$name is NULL, not an error) returns ONE unweighted
# mean of every cell, which then recycles across all domains. That is how the
# benchmarked bootstrap truth was computed from 7f9deb0 until this fix:
# B_sub$domains and B_sub$wts do not exist, because sub_predictions names its
# columns after fwk$domains and fwk$pop_weights. Refuse NULL or mis-sized
# arguments so the failure is loud.
.boot_domain_wmean <- function(x, g, w, what) {
  n <- length(x)
  if (n == 0L)
    stop(sprintf("bootstrap aggregation of %s: the values are NULL or empty.", what), call. = FALSE)
  if (is.null(g))
    stop(sprintf("bootstrap aggregation of %s: the domain grouping is NULL. Was it looked up by a column name the data does not contain?", what), call. = FALSE)
  if (is.null(w))
    stop(sprintf("bootstrap aggregation of %s: the population weight is NULL. Was it looked up by a column name the data does not contain?", what), call. = FALSE)
  if (length(g) != n)
    stop(sprintf("bootstrap aggregation of %s: the domain grouping has length %d, the values %d.", what, length(g), n), call. = FALSE)
  if (length(w) != n)
    stop(sprintf("bootstrap aggregation of %s: the population weight has length %d, the values %d.", what, length(w), n), call. = FALSE)
  collapse::fmean(x = x, g = g, w = w)
}

# Tested-version notice.
# The xgb point estimate and bootstrap are sensitive to the xgboost version:
# cross-version prediction drift is diffuse (~0.05 median per ward between
# 1.7.7.1 and 3.1.2.1 on identical data) and is NOT fixable by setting
# base_score/tree_method/max_bin explicitly. povmap's results were validated
# against xgboost 3.1.2.1, so estimates produced on another version may differ
# from published ones even on identical data and tuning.
#
# This used to stop(). It no longer does: pinning to a single version makes the
# package unusable on every future xgboost release, which is a worse problem than
# the drift it guards against. The finding is preserved as a one-time warning so
# the user can judge whether cross-version comparability matters for their use.
# Suppress with options(povmap.skip_xgb_version_check = TRUE).
.povmap_xgb_tested <- "3.1.2.1"
.povmap_xgb_warned <- new.env(parent = emptyenv())
.assert_xgb_version <- function() {
  if (isTRUE(getOption("povmap.skip_xgb_version_check", FALSE))) return(invisible(NULL))
  found <- as.character(utils::packageVersion("xgboost"))
  if (identical(found, .povmap_xgb_tested)) return(invisible(NULL))
  # warn once per session: three entry points call this, and xgb_tune/xgb_cv call
  # it inside loops, so a per-call warning would bury the message it is making.
  if (isTRUE(.povmap_xgb_warned$done)) return(invisible(NULL))
  .povmap_xgb_warned$done <- TRUE
  warning(sprintf(
    paste0("xgboost %s detected; povmap's xgb results were validated against %s.\n",
           "  Point estimates and bootstrap intervals are version-sensitive: drift of\n",
           "  ~0.05 median per ward was observed between 1.7.7.1 and 3.1.2.1 on identical\n",
           "  data and tuning, and is not removable by setting base_score, tree_method or\n",
           "  max_bin. Results remain internally consistent on any single version; only\n",
           "  cross-version comparisons are affected.\n",
           "  (Silence with options(povmap.skip_xgb_version_check = TRUE).)"),
    found, .povmap_xgb_tested), call. = FALSE)

  invisible(NULL)
}

#' Extreme gradient boosting for domain-level averages
#'
#' The function \code{xgb} employs extreme gradient boosting to estimate domain-level averages, particularly
#' for small area estimation (SAE) applications. The model is specified
#' at the sub-area level (any geopgraphic level more disaggregated than the target areas),
#' as implemented by \cite{Merfeld, Dang, and Newhouse (2025)} To estimate the mean squared
#' error (MSE), a nonparametric residual bootstrap approach is utilized, as described
#' in \cite{Krennmair and Schmid (2022)} and \cite{Merfeld, Dang, and Newhouse (2025)}.
#'
#' @param fixed a two-sided linear formula object describing the
#' fixed-effects part of the model with the dependent variable on the left
#' of a ~ operator and the explanatory variables on the right, separated
#' by + operators. All variables (except for \code{domains} and \code{subdomains})
#' must be numeric.
#' @param smp_data a data frame that needs to comprise all variables including
#' \code{domains} and \code{sub_domains}.
#' @param smp_weights a character string containing the name of the variable that
#' indicates weights in the \code{smp_data}. The variable has to be numeric.
#' Defaults to \code{NULL}, which gives every sample row the same weight.
#' @param pop_data a data frame that needs to comprise all variables including
#' \code{domains} and \code{sub_domains}.
#' @param pop_weights a character string containing the name of the variable that
#' indicates population weights in \code{pop_data}. The variable has to be
#'  numeric. Defaults to \code{NULL}.
#' @param domains a character string containing the name of a variable
#' that indicates domains in \code{smp_data} and \code{pop_data}. The variable can be
#' numeric or a factor.
#' @param sub_domains character string specifying the variable name that denotes
#' sub-domains within the dataset. This variable must have unique values across
#' observations.
#' @param transformation a character string. Transformation
#' types for the dependent variable: (i) no transformation ("no");
#' (ii) log transformation ("log"); (iii) Arcsin transformation ("arcsin");
#' (iv) log-shift transformation ("log.shift"); (v) logistic transformation ("logistic");
#' (vi) Poisson log1p transformation for count data ("poisson").
#' Defaults to \code{"no"}.
#' @param bootstrap If TRUE, implements bootstrap procedure to estimate variance.
#' Defaults to TRUE.
#' @param bootstrap_type character spring specifying the type of bootstrap implemented.
#' (i) "case" requests a cluster case resampling bootstrap while (ii) "residual" requests a
#' cluster residual bootstrap. Defaults to "residual".
#' @param B a number determining the number of bootstrap populations in the
#' nonparametric residual bootstrap approach used in the MSE estimation. The
#' number must be greater than 1. Defaults to 200. For practical applications,
#' values larger than 200 are recommended.
#' @param L a number determining the number of Monte-Carlo residual bootstrap simulations to run to generate
#' point estimates when using a transformation. Defaults to 100.
#' @param weightedBS If TRUE and smp_weights is specified, gives each area and subarea weight proportional to
#' their sample weight when implementing the cluster residual bootstrap. If FALSE, gives each area and subarea
#' equal weight. Defaults to FALSE (the shared estimation convention, v0.6).
#' @param boot_estimates If TRUE, point_estimates are set equal to the average of the bootstrap replications. If set to FALSE, point estimates
#' are set equal to the XGboost prediction. Defaults to FALSE.
#' @param center_residuals If TRUE, the mean of the residuals during the bootstrap are subtracted from the residuals prior to the bootstrapping procedure.
#' Defaults to FALSE. This switch governs the bootstrap only. The point estimate
#' always draws from centred pools, and with \code{transformation = "no"} it draws
#' nothing and returns the deterministic aggregate of the fitted predictions.
#' @param cpus Number of cores to parallelize across. Defaults to 1 (no parallelization). With bootstrap_method = "simulation" the replications run on cpus workers and give the same draws as on one core. Starting the workers takes some seconds, so this pays off for large B or large data.
#' @param smearing one of \code{"naive"} (default) or \code{"corrected"}. \code{"naive"}
#' uses the residuals as they are drawn. \code{"corrected"} scales the drawn residuals
#' so that the sampling part of their variance is removed before back-transformation.
#' @param verbose logical. If \code{TRUE}, diagnostic messages are printed. Defaults to
#' \code{FALSE}.
#' @param conf_level confidence level for the confidence interval. Defaults to 0.95.
#' @param nrounds maximum number of boosting iterations. Defaults to 100.
#' @param max_depth maximum depth of a tree. Increasing this value will result
#' in a more complex model, increasing the likelihood of overfitting. A value of
#'  0 indicates no limit on the depth. Defaults to 4.
#' @param colsample_bytree subsample ratio of columns when constructing
#' each tree. Subsampling occurs once for every tree constructed. Range of (0, 1].
#' Defaults to 0.6.
#' @param colsample_bylevel subsample ratio of columns for each level.
#' Subsampling occurs once for every new depth level reached in a tree. Columns
#' are subsampled from the set of columns chosen for the current tree. Range of (0, 1].
#' Defaults to 0.6.
#' @param colsample_bynode subsample ratio of columns for each node (split).
#' Subsampling occurs once every time a new split is evaluated. Columns are
#' subsampled from the set of columns chosen for the current level. Range of (0, 1].
#' Defaults to 0.6.
#' @param subsample subsample ratio of the training instances. Subsampling will occur once in every boosting iteration.
#' Range of (0, 1]. Defaults to 0.6.
#' @param min_child_weight minimum sum of instance weight required in a child node.
#' If the tree partitioning step produces a leaf node with a sum of instance weight
#'  less than \code{min_child_weight}, then the building process will cease further
#'   partitioning. A larger value of \code{min_child_weight} leads to a more
#'   conservative algorithm. Defaults to 1.
#' @param eta step size shrinkage. After each boosting step, one can obtain the
#' weights of new features directly, and the parameter \code{eta} is used to shrink
#' these feature weights, thereby making the boosting process more conservative.
#' Range of [0, 1]. Defaults to 0.3.
#' @param gamma minimum loss reduction needed to create an additional partition on
#' a leaf node of the tree. A larger value of \code{gamma} corresponds to a more
#' conservative algorithm. Defaults to 0.
#' @param max_delta_step maximum allowed step size for adjusting the output of each
#' leaf. If the value is set to 0, it indicates that there is no constraint. Defaults to 0.
#' @param lambda L2 regularization term on weights. Increasing this value will result in a more conservative model.
#' Defaults to 1.
#' @param alpha L1 regularization term on weights. Increasing this value will result in a more conservative model.
#' Defaults to 0.
#' @param na.rm if \code{TRUE}, observations with \code{NA} values are deleted
#' from the population and sample data. For the XGB procedure complete
#' observations are required. Defaults to \code{FALSE}.
#' @param seed an integer to set the seed for the random number generator, see Details.
#' #' Defaults to 123
#' @param ydump if not null, specifies a file name to save XGboost predictions. Defaults to NULL.
#' @param benchmark The input depends on the type of benchmarking to be
#' performed.
#' (i) Benchmarking with a fixed value:
#' (a) with one value for each indicator: a named vector containing the numeric
#' benchmark value(s). The names of the vector matchs to the chosen indicators.
#' Benchmarking is available for \code{"Mean"} and \code{"Head_Count"}.
#' (b) with values for the sub-level specified in the argument
#' \code{benchmark_level}: a data.frame composed of a variable of class
#' character containing the domain names at which the benchmarking is
#' performed and variable(s) with benchmark value(s) of class numeric.
#' Benchmarking is supplied for the Mean and the Head_Count ratio. Therefore,
#' the names of the data.frame must match for the first variable the
#' benchmark_level and for the other(s) to Mean and Head_Count.
#' (ii) Benchmarking with the survey data: a vector containing the names of the
#' chosen indicators. In this case, survey weights (\code{weights}) are needed.
#' Benchmarking is available for \code{"Mean"} and \code{"Head_Count"}.
#' @param benchmark_type a character indicating the type of benchmarking. Types
#' that can be chosen (i) Raking ("\code{raking}"), (ii) Ratio adjustment
#' ("\code{ratio}"), (iii) ratio adjustment of the complement
#' ("\code{ratio_complement}" and (iv) ratio adjustment when the maximum
#' benchmarked estimate in a benchmark level <=1 and ratio adjustment of the
#' complement when the maximum benchmarked estimate >1 ("\code{ratio_bound}.
#' Defaults to "\code{ratio}"
#' @param benchmark_level a character indicating the level at which the
#' benchmarking is performed. This name must be represented in the sample and
#' population data as a variable name.
#' @param benchmark_weights the name of variable containing benchmark weights.
#' This is only possible for internal benchmarking and enable users to benchmark
#' with weights differing from the survey weights (Default for weighting for
#' internal benchmarking).
#' @param variance_y the name of the variable in the sample data that contains the variance of the outcome variable.
#' This is used to account for heteroscedasticity when estimating the model. If NULL, no adjustment is made for heteroscedasticity.
#' It is a relative weight: the model weights are multiplied by \code{variance_y^-0.5} and renormalised, so only its
#' proportions matter, and it need not be a sampling variance (in the DRC application it is \code{1/n}, \code{n} the individuals
#' in the EA's age group). It is not used as the sampling variance of a sub-area mean; for the residual-pool deflation supply
#' \code{sub_sampling_var}.
#' Defaults to NULL.
#' @param rescale_weights If TRUE, rescales sample weights within each domain so that
#' they sum to the domain sample size. This prevents populous domains from dominating
#' the loss function, analogous to the treatment of weights in mixed models.
#' Defaults to TRUE.
#' @param ... additional parameters to be passed to \code{xgboost}.
#'
#' @return An object of class \code{xgb}, \code{emdi}, which includes point estimates,
#' uncertainty, and confidence intervals at the domain level, along with details regarding
#' the \code{xgb} model. \code{model} is the fitted booster, the first one when
#' \code{n_bag > 1}. Unless the fit is a single xgboost booster with fixed rounds
#' (\code{gbm_engine = "xgboost"}, \code{n_bag = 1}, \code{early_stopping_rounds = NULL}), the
#' result also contains \code{gbm_engine}, \code{gb} (the engine
#' settings), \code{bag_models} (all boosters of the point fit) and \code{bag_rounds} (their
#' numbers of rounds). Various generic functions such as \code{summary}, \code{estimators}
#' and \code{map_plot} are applicable to a model of the class \code{xgb}.
#' @references
#' Krennmair, P., & Schmid, T. (2022). Flexible Domain Prediction Using Mixed Effects
#' Random Forests. Journal of Royal Statistical Society: Series C (Applied Statistics),
#' Vol.71, No. 5, 1865–1894.\cr \cr
#' Merfeld, J. D., Dang, H., & Newhouse, D. (2025). Improving Estimates of Mean Welfare and Uncertainty
#' in Developing Countries (No. 10348). The World Bank.\cr \cr
#' Geurts, P., Ernst, D., & Wehenkel, L. (2006). Extremely randomized trees. Machine Learning,
#' 63, 3-42.
#' @param perturb_benchmark logical. If \code{TRUE} and \code{benchmark_level}
#'   is specified, the bootstrap benchmark target at each benchmark-level group
#'   (e.g. state) is perturbed in every bootstrap iteration by adding
#'   independent Gaussian noise whose standard deviation equals the
#'   Horvitz-Thompson estimate of the direct-estimate standard error at that
#'   group. This propagates the survey-sampling uncertainty of the benchmark
#'   target into the benchmarked confidence intervals, correcting potential
#'   undercoverage that arises when the bootstrap state mean is far more
#'   stable than the real direct estimate. Defaults to \code{FALSE}.
#' @param benchmark_target_se optional named numeric vector giving the standard
#'   error of each benchmark-level direct estimate, keyed by the
#'   \code{benchmark_level} group value. When supplied (and
#'   \code{perturb_benchmark = TRUE}), it is used as the SD of the
#'   benchmark-target perturbation instead of the internal Horvitz-Thompson
#'   estimate. Supply the same estimator used to build the published direct-
#'   estimate confidence intervals (typically the cluster-robust / Taylor SE) so
#'   the perturbation injects exactly the uncertainty the target is reported
#'   with. An error is raised if any benchmark group is missing from the vector,
#'   or (with \code{perturb_benchmark = TRUE}) if any supplied value is zero,
#'   negative or non-finite; see \code{allow_zero_benchmark_se}.
#'   Defaults to \code{NULL} (use the internal Horvitz-Thompson SE).
#' @param bench_boundary what \code{benchmark_type = "logit_raking"} does with a benchmark target of exactly 0 or 1 (within
#'   1e-7), which it cannot reach. \code{"agresti_coull"} (the default until 1.0.8.9044) rakes to \eqn{(n p + 2) / (n + 4)}, with p
#'   the target and n the effective number of sample rows of the group (Kish, divided by the pooled design effect when
#'   one is supplied). This pools the target with one half, which is far from the truth for a rare or nearly universal
#'   outcome and for a poverty gap. \code{"model"} pools it with the group's own model-based estimate m
#'   instead, \eqn{(n p + 4 m) / (n + 4)}, where m is the population-weighted mean of the estimates before
#'   benchmarking. The result lies between the target and the model, whatever the type of outcome in [0, 1]. Both
#'   act on the point estimate and on every bootstrap replicate whose target is on the boundary. Other targets are not
#'   affected. \code{"estimated"} (default since 23 Dec 2026) is the rule of \code{"model"} with an estimated weight k instead of 4,
#'   \eqn{(n p + k m) / (n + k)}. The weight is \eqn{k = \phi / \rho}. \eqn{\phi} is the variance of a sample row's
#'   outcome within the groups as a share of \eqn{p (1 - p)}, at most 1. \eqn{\rho} measures how far the model misses
#'   the groups' targets beyond their sampling error, as a share of \eqn{m (1 - m)}. It is pooled over all groups and
#'   pulled to 0.05 with the weight of 10 groups, because few groups say little about it. The better the model fits the
#'   groups' targets, the more weight it gets. \code{options(povmap.bench_boundary_ac = FALSE)}, which rakes to
#'   exactly 0 or 1, acts only with \code{"agresti_coull"}. The result with \code{"model"} or \code{"estimated"} also holds
#'   \code{bench_boundary} and, when some target is exactly 0 or 1, the table \code{bench_boundary_targets} with the
#'   target, n, m, the weight of the model and the target used per group. With \code{"estimated"} the table also has
#'   \eqn{\phi} and \eqn{\rho}, and \code{rho_raw}, the value of \eqn{\rho} before it is pulled to 0.05.
#' @param allow_zero_benchmark_se logical. A direct estimate at the boundary of
#'   its range (a proportion of exactly 0 or 1, an all-identical sample) has a
#'   design-based standard error of exactly zero. With
#'   \code{perturb_benchmark = TRUE} such a value would make the perturbation add
#'   no uncertainty for that group, and the intervals of its domains collapse
#'   towards the benchmark target. \code{xgb()} therefore stops when any supplied
#'   \code{benchmark_target_se} is zero, and likewise when the internal
#'   Horvitz-Thompson standard error used if \code{benchmark_target_se} is
#'   \code{NULL} is zero (every sampled unit of a benchmark group has the same
#'   outcome, or the group has fewer than two units). The right replacement depends on what the
#'   caller knows (for a proportion, a boundary-corrected standard error such as
#'   Agresti-Coull, which needs the effective sample size), so the package never
#'   substitutes one. Set \code{allow_zero_benchmark_se = TRUE} to proceed
#'   deliberately with a zero (a warning names the groups). Negative or
#'   non-finite values always stop. Not checked when
#'   \code{perturb_benchmark = FALSE}. Defaults to \code{FALSE}.
#' @param configs optional data.frame of hyperparameter configurations to
#'   average over (configuration averaging), one per row, typically the result
#'   of \code{\link{xgb_top_configs}}. Columns are \code{xgb()}'s hyperparameter
#'   names (\code{nrounds} or \code{nround}, \code{max_depth}, ...; one missing
#'   from it takes \code{xgb()}'s default) and an optional \code{weight} (equal
#'   weights if absent). The point estimate is the weighted average of the
#'   configurations' domain estimates (\code{Mean} and \code{Mean_agg}), each
#'   formed by the usual point path from the same \code{seed}, and benchmarking
#'   is applied once to that average. In the bootstrap each replicate uses one
#'   configuration, drawn with probability equal to its weight from a stream
#'   seeded by \code{config_seed}; the replicate's simulated population comes
#'   from that configuration's fit and its refit uses that configuration's
#'   hyperparameters, so the intervals include the uncertainty in the choice of
#'   configuration. The replicate random-number streams are the same as without
#'   \code{configs}. When \code{configs} is used, the scalar hyperparameter
#'   arguments must be left at their defaults. \code{NULL} (default) fits the
#'   single configuration given by the hyperparameter arguments, as before; a
#'   one-row \code{configs} gives exactly the same result as passing those
#'   values as arguments. The result then also contains \code{configs} (with
#'   normalised weights), \code{config_draws} (the configuration used by each
#'   bootstrap replicate), \code{ind_by_config} (each configuration's
#'   unbenchmarked domain estimate) and \code{models} (each configuration's
#'   fitted booster; \code{model} is the first one's).
#' @param config_seed integer seed for the bootstrap's configuration draws.
#'   Defaults to \code{seed}. The draws are made with the global random-number
#'   state saved and restored, so nothing else changes.
#' @param interval_scale scale on which the bootstrap intervals are built, for
#'   the residual and case bootstraps. \code{"natural"} (the default) takes
#'   quantiles of the replicates on the scale of the estimates, as before; the
#'   interval can then leave the range of the outcome (a proportion above 1, a
#'   negative inequality index) and is truncated afterwards (see below).
#'   \code{"transformed"} builds it on the model's transformation scale: for the
#'   benchmarked interval the benchmarked replicates and the simulated truths are
#'   transformed, the quantiles of their (centred) differences are added to the
#'   transformed benchmarked estimate, and the result is back-transformed; the
#'   unbenchmarked interval is the same construction on the replicates of the
#'   point estimate. Bounds then stay valid by construction (\eqn{[0, 1]} for
#'   \code{"arcsin"}, positive for \code{"log"}, non-negative for \code{"sqrt"}),
#'   with no clipping, and a ward whose interval would sit on a bound gets a
#'   proper interval instead. Available for \code{transformation} in
#'   \code{"no"}, \code{"arcsin"}, \code{"log"} and \code{"sqrt"}, and not with
#'   \code{boot_estimates = TRUE}. The point estimates and the variances are
#'   unaffected.
#' @param keep_replicates logical. If \code{TRUE}, the result contains
#'   \code{replicates}: for the residual bootstrap the per-replicate (rows) and
#'   per-domain (columns) point estimates (\code{estimate}), benchmarked estimates
#'   after the benchmark-target perturbation (\code{benchmarked}) and before it
#'   (\code{benchmarked_unperturbed}), simulated truths (\code{truth}), the
#'   perturbations (\code{benchmark_perturbation}) and the domain labels, so that
#'   intervals can be rebuilt on any scale without re-running the bootstrap.
#'   Defaults to \code{FALSE}, as the matrices have \code{B} x (number of
#'   domains) entries each.
#' @param interval_method how the benchmarked interval uses the quantiles of the
#'   bootstrap error. A replicate's error is its benchmarked estimate minus its
#'   simulated truth, centred. \code{"plus"} (the default in earlier versions) adds the
#'   quantiles to the estimate: [estimate + q(alpha/2), estimate + q(1 - alpha/2)].
#'   \code{"basic"} (the default) is the basic bootstrap interval, which subtracts the reversed
#'   quantiles: [estimate - q(1 - alpha/2), estimate - q(alpha/2)]. That is the
#'   interval for the truth when the error is estimate minus truth, so a long
#'   tail of errors on one side puts the interval's long tail on the other, as it
#'   should. The two agree when the error distribution is symmetric about zero and
#'   differ where it is skewed, typically near a bound. It applies on either
#'   \code{interval_scale} (on the transformation scale for \code{"transformed"}).
#'   The unbenchmarked interval is the spread of the simulated truth around the
#'   estimate, not an error interval, and is not affected.
#' @param area_pool,sub_pool where the residual pools that generate the bootstrap
#'   population come from. \code{"in_sample"} (the default of \code{sub_pool}, and of \code{area_pool} before convention v0.6) uses the residuals of the final fit, which are smaller than
#'   the errors the model makes on units it has not seen. \code{"out_of_fold"} uses
#'   residuals from models that did not train on the unit; it is the default of \code{area_pool} (convention v0.6). For the area pool only,
#'   \code{"by_status"} uses both: in the bootstrap every census domain draws one
#'   area residual from the pool (the sampled domains' own residuals are not
#'   attached to them), and under \code{"by_status"} a domain that is in the
#'   sample draws from the in-sample pool and a domain that is not (census only)
#'   from the out-of-fold pool; both pools have the same entries and draw
#'   probabilities, so the two draws for a domain are the same position of the two
#'   pools and the random-number stream is that of the other settings. Deflation
#'   (\code{area_deflate}) under \code{"by_status"} deflates EACH pool separately, with its
#'   own residuals, its own mean squared residual and the bootstrap's draw weights, so
#'   there are two factors and two imputation counts: \code{area_deflation} (the
#'   in-sample pool, sampled domains) and \code{area_deflation_alt} (the out-of-fold
#'   pool, census-only domains) in \code{$pools}.
#'   Without a benchmark, a domain's replicates are its own simulated truth, so the
#'   results of the sampled domains equal those of \code{"in_sample"} and those of
#'   the unsampled domains equal those of \code{"out_of_fold"}; with a benchmark the
#'   re-estimation inside the bootstrap uses the sampled domains' draws and the
#'   raking mixes the domains of a province, so only the sampled-domain draws
#'   themselves are guaranteed equal. The \strong{area} pool has
#'   one value per sampled domain (the survey-weighted mean residual of its units,
#'   drawn with the domain's summed weight); its folds are grouped by domain: the
#'   domains are dealt into \code{pool_folds} folds at random (seeded by
#'   \code{pool_seed}, balanced), and each fold model is trained on the other folds.
#'   The \strong{sub-area} pool is a unit's residual less its domain's mean; its
#'   folds are grouped by sub-area within domains: a domain's sub-areas are dealt to
#'   different folds, so the model that predicts a held-out sub-area was trained on
#'   its domain's other sub-areas (all of them when a domain has at most
#'   \code{pool_folds} sub-areas, otherwise those not in the same fold). The two
#'   pools may be chosen independently. \code{sub_pool = "out_of_fold_domain"} takes
#'   the sub-area pool from the same domain-grouped fold fits as the area pool (a
#'   unit's residual less its domain's mean, both from models that never saw the
#'   unit's whole domain): no extra fits, and the construction of the DRC holdout
#'   coverage check, but the sub-area residuals then carry the domain-level error
#'   too, so \code{"out_of_fold"} is the sub-area pool proper. Fold models are fitted as \code{xgb()} fits
#'   (weights rescaled within domain on the training rows, \code{variance_y}, the
#'   same hyperparameters) and predict at the census-cell covariates of the held-out
#'   unit's sub-area, which is how the in-sample residual is defined. The pools
#'   replace the in-sample ones only for the bootstrap population (the weights
#'   \code{wt_domains} and the unit weights are those the bootstrap draws with); the
#'   point estimate is computed first and does not depend on the pool, and the
#'   random-number streams are those of the default call. With \code{configs}, each
#'   configuration gets its own pools, fitted with its own hyperparameters, and a
#'   bootstrap replicate uses the pools of the configuration it draws. The fold
#'   assignments, the pools and the deflation factors are returned in \code{$pools}
#'   (only when an option is used).
#' @param area_deflate,sub_deflate logical, default \code{FALSE}. Remove the
#'   sampling error from the pool: the pool's model-error variance is its mean
#'   squared residual (weighted by the weights the bootstrap draws from the pool
#'   with, \code{wt_domains} for the area pool and the unit survey weights for the
#'   sub-area pool, equal weights when \code{weightedBS = FALSE}; uncentred, on the
#'   transformed scale) minus the mean sampling variance (same weights), floored at
#'   zero, and the pool's values are multiplied by
#'   \code{sqrt(model-error variance / mean squared residual)}. Entries without a
#'   sampling variance are imputed (\code{impute_single_ea}) or, if that is off,
#'   left out of both means with a warning. Works with either pool source.
#' @param area_sampling_var,sub_sampling_var the sampling variances for the
#'   deflation, \strong{on the response scale} (the scale of the outcome, as a
#'   variance, that is a squared standard error). They are moved to the transformed
#'   scale by the delta method, variance times the squared slope of the
#'   transformation (the package's \code{.perturb_slope}, evaluated at the estimate
#'   and its standard error). \code{area_sampling_var}: the variance of each
#'   domain's survey-weighted mean (its direct estimate), as a numeric vector
#'   \emph{named by the domain labels} exactly as they appear in
#'   \code{smp_data[[domains]]}, or the name of a column of \code{smp_data} that
#'   holds it (constant within domain). Domains of the pool missing from the vector
#'   count as having no variance; extra names are ignored. \code{NULL} (default)
#'   computes it from the sample: the cluster-robust (Taylor linearisation,
#'   with-replacement) variance of the domain's weighted mean treating the sample
#'   rows as the clusters, \eqn{n/(n-1) \sum (w_i (y_i - \bar y))^2 / (\sum w_i)^2},
#'   undefined (missing) for a domain with one row; if your rows are not the
#'   sampling clusters, supply the variances. \code{sub_sampling_var}: the variance
#'   of each unit's outcome, a numeric vector with one element per row of
#'   \code{smp_data} (in its order) or the name of a column of \code{smp_data}:
#'   the sampling variance of each sub-area MEAN (roughly the within-sub-area
#'   variance of the outcome divided by the number of sampled units, squared standard
#'   error), response scale. Required when \code{sub_deflate = TRUE}: with
#'   \code{NULL} the call stops. \code{variance_y} is \emph{not} used for this:
#'   it is a relative weight for heteroscedasticity (the model weights are
#'   multiplied by \code{variance_y^-0.5}); in DRC it is \code{1 / n}, with \code{n} the
#'   individuals in the EA's age group, which is not a sampling variance.
#' @param impute_single_ea logical, default \code{TRUE}, used when a deflation is on.
#'   Domains with no sampling variance (a single sampled EA, so no variance can be
#'   computed, or missing from \code{area_sampling_var}) get the pooled within-domain
#'   EA variance divided by the domain's number of sampled EAs (rows), instead of being
#'   dropped from the two means. The pooled variance is
#'   \eqn{\sum_d (n_d - 1) s_d^2 / \sum_d (n_d - 1)} over the domains with \eqn{n_d \ge 2}
#'   rows, \eqn{s_d^2 = n_d/(n_d-1) \sum w_i (y_i - ar y_d)^2 / \sum w_i}
#'   (response scale, survey-weighted, \eqn{ar y_d} the weighted domain mean). Units
#'   with a missing \code{sub_sampling_var} get the pooled variance itself (one EA). The
#'   numbers imputed are in \code{$pools$configs[[k]]$area_deflation$n_imputed} and
#'   \code{sub_deflation$n_imputed} and reported in a message. \code{FALSE} drops
#'   them with a warning.
#' @param deflate_from \code{"outcomes"} (default): the sampling variances of the
#'   deflation come from \code{area_sampling_var} or, if that is \code{NULL}, from
#'   the cluster-robust variance of the domain's weighted mean OUTCOME.
#'   \code{"residuals"} (area pool only; \code{area_sampling_var} must be
#'   \code{NULL}): the sampling variance of the pool entry itself, the cluster-robust
#'   variance of the domain's weighted mean of the UNIT RESIDUALS of the fit that
#'   produced the pool (out-of-fold residuals for an out-of-fold pool, in-sample
#'   residuals otherwise). The residuals are on the model (transformed) scale, so the
#'   variance needs no conversion. For domain \eqn{d} with clusters \eqn{c} (the
#'   sample rows grouped by \code{sub_domains}), \eqn{m_d} clusters and survey weights
#'   \eqn{w_i}: \eqn{\hat v_d = m_d/(m_d-1) \sum_c (\sum_{i \in c} w_i (r_i - \bar r_d))^2 /
#'   (\sum_i w_i)^2}, the Taylor linearisation with the clusters as primary units and
#'   a with-replacement small-sample factor; a domain with one cluster has no variance
#'   and takes the \code{impute_single_ea} path (the pooled within-domain variance of
#'   the unit residuals per cluster divided by the domain's cluster count). Then the
#'   usual deflation formula. The sub-area pool is always deflated with
#'   \code{sub_sampling_var}. The variance estimates the sampling noise of the pool
#'   entry (the domain-mean residual) around the domain's model error; it also contains
#'   any cluster-level model error, so it is an upper-side estimate.
#' @param pool_folds number of folds (default 10) for the out-of-fold pools, or,
#'   for the area pool, a data.frame whose first two columns are the domain label
#'   and its fold (for example the \code{fold_assignment} of an \code{xgb_tune}
#'   result), to use a given assignment.
#' @param pool_seed seed of the fold assignments (default 123).
#' @param pool_fit_seed seed passed to xgboost for the fold fits; \code{NULL}
#'   (default) leaves them to the \code{seed} protocol of \code{xgb()} (the
#'   random-number generator is seeded with \code{seed} before each fit).
#' @param pool_tune an \code{\link{xgb_tune}} result run with
#'   \code{keep_oof = TRUE}, to build the \strong{area} pool from its out-of-fold
#'   predictions with \strong{no new fits}: the tuning already fitted each candidate
#'   on domain-grouped folds, so the selected configuration's out-of-fold residuals
#'   are the pool (and the tune's fold assignment is used). Needs
#'   \code{area_pool = "out_of_fold"}. The call stops with the reason unless the
#'   tune is the same model on the same data: the same transformation,
#'   \code{rescale_weights}, \code{variance_y}, covariates (and order), domain
#'   variable, outcome, survey weights and domain labels, a candidate with this
#'   configuration's hyperparameters and number of rounds, and sample covariates
#'   equal to those of the census cells (the tuning predicts at the sample rows' own
#'   covariates). The compute saving is the \code{pool_folds} model fits per
#'   configuration that the area pool would otherwise need (the sub-area pool still
#'   needs its own fits).
#' @param gbm_engine the boosting library, \code{"xgboost"} (the default) or \code{"lightgbm"}.
#'   The default is read from \code{getOption("xgb.gbm_engine", "xgboost")}. With
#'   \code{"lightgbm"} the boosters are fitted as in \code{\link{megb}()}, whose default engine it
#'   is. The hyperparameters keep xgboost's names and their defaults are unchanged. Depth d allows up to 2^d leaves,
#'   \code{min_child_weight} is the minimum sum of weights in a leaf (LightGBM's own minimum of 20
#'   rows per leaf is turned off), a covariate bin needs one row, and \code{eta}, \code{lambda},
#'   \code{alpha}, \code{gamma}, \code{subsample}, \code{colsample_bytree} and
#'   \code{max_delta_step} map to their LightGBM counterparts. LightGBM samples columns per tree and
#'   per node only, so \code{colsample_bylevel} times \code{colsample_bynode} becomes its per-node
#'   fraction. A parameter in \code{...} that LightGBM has no counterpart for stops the call, and
#'   \code{lgb_<name>} sets LightGBM's \code{<name>} directly. When the lightgbm package is not
#'   installed and LightGBM comes from the option rather than the argument, \code{xgb()} uses xgboost with a message.
#'   Hyperparameters tuned with \code{\link{xgb_tune}()}, which fits xgboost, are not tuned for
#'   LightGBM, and \code{pool_tune} needs \code{gbm_engine = "xgboost"} and \code{n_bag = 1}.
#'   In tests against the truth (20 eusilcA samples, 30 synthetic samples) LightGBM with 5 boosters and
#'   \code{extra_trees = TRUE}, which helps \code{megb()}, made \code{xgb()} less accurate:
#'   the RMSE of domain means rose by 1.75 points on eusilcA and 0.48 points on synthetic data, mostly in
#'   sampled domains. Without a random effect the random thresholds underfit the domain-level signal.
#'   LightGBM with \code{extra_trees = FALSE} was about as accurate as xgboost.
#' @param n_bag number of boosters whose predictions are averaged (bagging). Defaults to
#'   \code{getOption("xgb.n_bag", 5L)}, as in \code{megb()}. It was 1 (a single booster) before
#'   povmap 1.0.8.9014, and \code{n_bag = 1} gives the results of earlier versions exactly. In the
#'   tests against the truth described under \code{gbm_engine}, 5 xgboost boosters lowered the
#'   RMSE of domain means by 0.34 points on eusilcA (SE 0.05) and 0.11 points on synthetic data
#'   (SE 0.03), in sampled and unsampled domains. Each booster
#'   continues R's random-number stream, so it gets its own seed and, with
#'   \code{early_stopping_rounds}, its own folds. This is the bagging of \code{megb()}, where it
#'   averages runs that differ in their random cross-validation folds. With xgboost and fixed
#'   rounds the boosters differ only through \code{subsample} and the column sampling, and with
#'   LightGBM also through the random thresholds of \code{extra_trees}. The random-number stream is
#'   put back after the first booster, so the draws that follow are those of \code{n_bag = 1}. As in
#'   \code{megb()}, the bootstrap refits, the fold fits of the out-of-fold pools and the leaf refreshes of
#'   \code{bootstrap_method = "simulation"} use one booster (the first), so bagging changes the point estimate only.
#'   The point fit takes about \code{n_bag} times as long.
#' @param early_stopping_rounds \code{NULL} (the default) trains every booster for \code{nrounds}
#'   rounds, as in earlier versions. A whole number chooses the number of rounds of each booster by
#'   cross-validation over \code{cv_nfold} folds that hold out whole domains, stopping
#'   \code{early_stopping_rounds} rounds after the best round, with \code{nrounds} as the maximum.
#'   The booster is then trained on all rows with that number of rounds. This is how
#'   \code{megb()} chooses the rounds (it uses 10 with \code{nrounds = 1000}). The bootstrap
#'   refits and the pool fold fits choose their rounds the same way. The rounds of each booster of
#'   the point fit are returned in \code{bag_rounds}.
#' @param cv_nfold number of domain folds for \code{early_stopping_rounds}. Defaults to 10, as in
#'   \code{megb()}. Ignored when \code{early_stopping_rounds} is \code{NULL}.
#' @param extra_trees logical. With \code{gbm_engine = "lightgbm"}, \code{TRUE} (the default, as in
#'   \code{megb()}) draws each split threshold at random (extremely randomized trees, Geurts et
#'   al. 2006). Ignored by xgboost, which has no such option.
#' @param bootstrap_method the interval method. \code{"simulation"} (described below) is the default when its EA term can be built, that is
#'   when \code{bootstrap = TRUE}, \code{ea_noise_var} is given, \code{sub_domains} is the EA (one sample row each) and the
#'   call fits its limits. Otherwise, when \code{bootstrap_method} is left unset, \code{xgb()} uses \code{"povmap"} with a
#'   message, so earlier calls give the results they gave before. \code{"povmap"} is the residual bootstrap described above.
#'   \code{"mdn"} is the residual bootstrap of Merfeld, Dang and Newhouse (2025), as in the replication
#'   script \code{xgbootstrap_weightedbs.R} of their REStat package. It is opt-in, for transformations
#'   \code{"no"} and \code{"arcsin"}, without benchmarking or \code{configs}. It differs in five ways.
#'   (1) The area residual of a sampled domain is its direct estimate (the survey-weighted mean of the
#'   transformed outcome) minus the population-weighted mean of the predictions over all of the domain's
#'   census cells. Under \code{"povmap"} it is the mean residual of the sampled cells, which the
#'   boosters fit closely, so the intervals are narrower. (2) The sub-area residual is the sub-area's
#'   direct estimate minus its prediction, not demeaned within the domain. (3) Both pools are drawn with
#'   probability proportional to the summed \code{draw_weights} of the sub-area and of the domain, and
#'   are centred on their mean under those probabilities. \code{weightedBS = FALSE} draws with equal
#'   probabilities instead. (4) Nothing is refitted. Each replicate adds a sub-area draw to every
#'   census cell's prediction and an area draw to every domain. (5) The interval is the percentile
#'   interval of the replicates. With \code{"arcsin"} the predictions are clamped to \eqn{[0, \pi/2]}, the
#'   replicates are back-transformed cell by cell and aggregated, and the interval is shifted by the point
#'   estimate minus the replicates' mean and cut to \eqn{[0, 1]}. The point estimate \code{Mean} is then the
#'   population-weighted mean of the back-transformed cell predictions, without smearing, as in the paper.
#'   \code{var} holds the variance of the replicates. \code{area_pool}, \code{sub_pool},
#'   \code{center_residuals}, \code{interval_method} and the deflation arguments do not apply. The
#'   pools are returned in \code{mdn_pools}. In a synthetic test (16 samples, arcsin rate) the
#'   95 percent intervals covered the truth in 99.4 percent of sampled and 96.9 percent of unsampled
#'   domains. \code{"povmap"} with \code{area_pool = "in_sample"} covered 63 and 48 percent.
#'   \code{"simulation"} differs from both. It draws the area means themselves. Each replication
#'   resamples the sample's PSUs (rows, without \code{psu}) within each domain and refreshes the leaf values of the
#'   boosters on the resample, keeping the trees' shapes. The variance components are estimated on a resample of whole
#'   domains, from the out-of-fold residuals of boosters that held each domain out (\code{sim_folds} domain folds). By
#'   default (\code{sim_condition = FALSE}) every domain is drawn like an unsampled one. Its model part comes from the
#'   point fit's boosters, and its effect is drawn from \eqn{N(0, \sigma_u^2)} without using its residuals. With
#'   \code{sim_condition = TRUE} a sampled domain's model part comes from the fold booster that held it out, and its
#'   effect is drawn given its residuals. Unsampled domains get the same draws under both settings. With
#'   \code{ea_noise_var} every census cell also gets an EA error with variance \eqn{\sigma_a^2}, as in the J3 bootstrap of
#'   \code{megb()}. Under \code{sim_condition = TRUE} a sampled cell's EA error is drawn given its own residual.
#'   \code{Mean} is \code{xgb()}'s point estimate, \code{var} is the mean squared deviation of the \code{B} draws from it,
#'   and the interval is the draws' percentile interval. Diagnostics are in \code{sim_diag}. It is for transformations
#'   \code{"no"} and \code{"arcsin"}, with \code{gbm_engine = "xgboost"} and no early stopping, benchmarking or
#'   \code{configs}. It takes about 15 leaf refreshes per replication.
#'   The unconditional default is conservative where the sample is informative. In the REStat check (Burkina Faso,
#'   Mozambique and two Tanzania outcomes, 15 samples each, 18 and 19 December 2026), conditional draws covered domains
#'   with two or more sampled EAs at 79 to 87 percent. Unconditional draws improved the interval score of these domains
#'   by 0.11 to 0.33 in three settings and tied in the fourth (Tanzania poverty), with intervals 0.17 to 0.23 wider. In
#'   Tanzania poverty the area variance is large relative to the EA variance, so the sample says much about each domain.
#'   There the unconditional intervals over-covered (98 percent, variance 2.3 times the MSE). Overall coverage was 91 to
#'   97 percent, against 85 to 90 percent for conditional draws. Neither setting can repair a total variance that is
#'   too small. Mozambique's domains with two or more EAs stayed at 87 percent coverage. Unsampled domains, which both settings
#'   draw alike, covered 85 percent in the Tanzania asset setting. The results that follow are for conditional draws, the default before
#'   1.0.8.9029. In a synthetic test (16 samples, 80 areas, EA-level rows with EA noise) the 95 percent intervals with
#'   \code{ea_noise_var} covered 93 percent of sampled and 94 percent of unsampled areas, against 99.8 and 96.6 percent for
#'   the out-of-fold default, and were half as wide in sampled areas.
#'   In the Malawi simulation (30 samples per design, EA layout) its sampled-TA coverage was 92 to 96 percent,
#'   but it under-covered unsampled TAs (86 and 88 percent), from a bias of the point fit in one region's unsampled
#'   TAs that no variance estimated from sampled TAs can show. The EA term needs
#'   \code{sub_domains} to be the EA, with one census row per EA.
#' @param draw_weights with \code{bootstrap_method = "mdn"}, the name of a column of \code{smp_data} whose
#'   values set the draw probabilities of the residual pools. The paper uses the design weight times the
#'   number of sampled households in the sample row. \code{NULL} (the default) uses \code{smp_weights}.
#' @param area_draw_weight how the area residuals are weighted when they are drawn with sampling weights
#'   (\code{weightedBS = TRUE}). It has no effect under \code{weightedBS = FALSE}. Write \eqn{w_j} for the
#'   per-household design weight of sampled EA \eqn{j} in area \eqn{a} and \eqn{h_j} for its sampled
#'   households, so that the row's draw weight is \eqn{w_j h_j}, the EA's estimated population.
#'   \code{"population"} (the default, and what earlier versions did) draws area \eqn{a} with probability
#'   proportional to \eqn{\sum_{j \in a} w_j h_j}, its estimated population. This is the recommended choice.
#'   \code{"mdn_legacy"} draws it with probability proportional to
#'   \eqn{(\sum_{j \in a} w_j)(\sum_{j \in a} h_j)}, which counts area size twice. It exists only to
#'   reproduce the intervals of Merfeld, Dang and Newhouse (2025) and is not recommended. It needs
#'   \code{bootstrap_method = "mdn"} and \code{draw_households}. Sub-area residuals are always drawn in
#'   proportion to \eqn{w_j h_j}.
#' @param draw_households with \code{area_draw_weight = "mdn_legacy"}, the name of a column of
#'   \code{smp_data} with the number of sampled households \eqn{h_j} in the row's EA. The design weight
#'   \eqn{w_j} is taken as the row's \code{draw_weights} divided by \eqn{h_j}.
#' @param ea_noise_var with \code{bootstrap_method = "simulation"}, the sampling-noise variance \eqn{s_j^2} of each sample row's transformed outcome, as the name of a column of \code{smp_data} or one number. It turns on the EA term, which needs one sample row per census cell (\code{sub_domains} are EAs). \code{NULL} (the default) draws no EA term.
#' @param psu with \code{bootstrap_method = "simulation"}, the name of a column of \code{smp_data} with PSU ids. Rows that share a PSU within a domain are resampled together. \code{NULL} (the default) resamples rows.
#' @param sim_folds with \code{bootstrap_method = "simulation"}, the number of domain folds for the boosters that give the out-of-fold residuals and, with \code{sim_condition = TRUE}, the sampled domains' model part. Defaults to 10.
#' @param sim_condition with \code{bootstrap_method = "simulation"}, whether sampled domains are drawn given their own residuals. \code{FALSE} (the default since 1.0.8.9029) draws every domain like an unsampled one, from the point fit with area and EA effects that do not use the domain's residuals. This is conservative where the sample is informative, that is where the area variance is large relative to the EA and sampling noise. \code{TRUE} gives the conditional draws of 1.0.8.9023 to 1.0.8.9028. Unsampled domains get the same draws under both settings. See \code{bootstrap_method}.
#' @param sim_detail with \code{bootstrap_method = "simulation"}, \code{TRUE} adds \code{sim_diag$detail} for checks against census truth. It holds each census cell's domain, population weight and the base of the draws on the model scale, and each sample row's transformed outcome, out-of-fold prediction and noise variance. Defaults to \code{FALSE}.
#' @param clip clipping of the area estimates to the valid range of the mean of the outcome.
#'   \code{"auto"} (the default) takes the range from the outcome of the estimation sample:
#'   \eqn{[0, 1]} when every value lies in \eqn{[0, 1]} (a share, a headcount or FGT rate, a
#'   Gini), \eqn{[0, \infty)} when every value is at least 0 (an income, a Theil index), and no
#'   clipping otherwise. A non-negative outcome that happens to lie in \eqn{[0, 1]} (for example an
#'   income scaled to that range) is then clipped at 1 too, and \code{clip = c(0, Inf)} or
#'   \code{clip = FALSE} overrides that. \code{TRUE} clips to \eqn{[0, 1]}, \code{FALSE} does not clip, and a
#'   vector \code{c(lower, upper)} clips to those bounds (\code{-Inf} and \code{Inf} allowed).
#'   The population mean of values in a range lies in that range, so moving an estimate outside it
#'   to the nearest bound never moves it away from the true area mean. Clipping is applied on the
#'   original scale, after the back-transformation and after benchmarking (the benchmark acts on
#'   the unclipped estimates), to \code{Mean}, \code{Mean_agg}, \code{Mean_bench} and the bounds of
#'   the intervals. With \code{bootstrap_method = "povmap"} each bootstrap replicate is clipped the
#'   same way, after its own benchmark and any benchmark-target perturbation, and with
#'   \code{"simulation"} each draw, so the variance and interval describe the clipped estimator.
#'   The bootstrap truth is not clipped, and neither are the replicates behind
#'   \code{Var_bench_unperturbed} or those of \code{bootstrap_method = "mdn"}, whose point
#'   estimate and bounds are clipped. The number of areas clipped per estimate and bound is
#'   returned in \code{clip$areas}, the number of clipped replicate values in
#'   \code{clip$replicates}, and a message reports any clipping. Clipping after benchmarking can
#'   move the benchmarked estimates of a benchmark group slightly off its target. That gap, the
#'   population-weighted mean of the group's benchmarked estimates after clipping minus the one
#'   before, is returned in \code{clip$bench_gap}. With \code{clip = FALSE} the output is that of
#'   povmap 1.0.8.9034.
#' @section Out-of-fold residual pools, usage:
#' \preformatted{
#' tune <- xgb_tune(fixed, smp_data, smp_weights = "wt", domains = "dom",
#'                  transformation = "arcsin", search = "random", n_iter = 150,
#'                  seed = 1, overfit_ratio = TRUE, keep_oof = TRUE)
#' cfg  <- xgb_top_configs(tune, rule = "least_overfit", ratio_pool = "domain")
#' est  <- xgb(fixed, smp_data, "wt", pop_data, "npop", domains = "dom",
#'             sub_domains = "sub", transformation = "arcsin",
#'             configs = cfg,
#'             area_pool = "out_of_fold", pool_tune = tune,      # no new fits
#'             sub_pool = "out_of_fold",                          # fits on sub-area folds
#'             area_deflate = TRUE, sub_deflate = TRUE,
#'             area_sampling_var = c("01" = 4e-4, "02" = 9e-4),   # named by domain, response-scale variance
#'             sub_sampling_var = "vy")                           # smp_data column, response-scale variance
#' est$pools$configs[[1]]$area_deflation$factor
#' }
#' @importFrom purrr as_vector
#' @importFrom collapse fmean
#' @importFrom foreach foreach %dopar% %do%
#' @importFrom doParallel registerDoParallel
#' @importFrom doSNOW registerDoSNOW txtProgressBar
#' @export
#' @examples
#' \donttest{
#' # Loading data - population and sample data
#' data("eusilcA_pop")
#' data("eusilcA_smp")
#'
#' # Create subdomains: Equal to individuals in each area
#' eusilcA_smp$subDomain <- ave(eusilcA_smp$district,
#'                              eusilcA_smp$district,
#'                              FUN = seq_along)
#' eusilcA_pop$subDomain <- ave(eusilcA_pop$district,
#'                              eusilcA_pop$district,
#'                              FUN = seq_along)
#'
#' # Estimate extreme gradient boosting model
#' xgb_model <- xgb(fixed = eqIncome ~ eqsize + cash + self_empl +
#'                  unempl_ben + age_ben + surv_ben + sick_ben+
#'                  dis_ben +rent + fam_allow + house_allow +
#'                  cap_inv + tax_adj + district + subDomain,
#'                  smp_data = eusilcA_smp,
#'                  pop_data = eusilcA_pop,
#'                  domains = "district",
#'                  sub_domains = "subDomain",
#'                  # the example sample rows do not map one to one onto census cells
#'                  area_pool = "in_sample")
#'
#' # Extract Mean, MSE and CV
#' estimators(object = xgb_model, indicator = "Mean",
#'            MSE = TRUE, CV =TRUE)
#'
#' # Plot the results on a map
#' load_shapeaustria()
#' map_plot(object = xgb_model, MSE = FALSE, CV = TRUE,
#'          map_obj = shape_austria_dis, indicator = c("Mean"),
#'          map_dom_id = "PB")
#'}

xgb <- function(fixed,
                smp_data,
                smp_weights = NULL,
                pop_data,
                pop_weights = NULL,
                domains,
                sub_domains,
                transformation = "no",
                bootstrap = T,
                bootstrap_type = "residual",
                B = 200,
                L=100,
                cpus=1,
                conf_level = 0.95,
                # use MORE CONSERVATIVE XGBoost defaults (https://xgboost.readthedocs.io/en/stable/parameter.html)
                nrounds = 100,
                max_depth = 4,
                colsample_bytree = 0.6,
                colsample_bylevel = 0.6,
                colsample_bynode = 0.6,
                subsample = 0.6,
                min_child_weight = 1,
                eta = 0.3,
                gamma = 0,
                max_delta_step = 0,
                lambda = 1,
                alpha = 0,
                na.rm = FALSE,
                seed = 123,
                benchmark = NULL,
                benchmark_type = "ratio",
                benchmark_level = NULL,
                benchmark_weights = NULL,
                ydump = NULL,
                weightedBS = FALSE,
                boot_estimates = F,
                center_residuals = F,
                variance_y = NULL,
                smearing = c("naive", "corrected"),
                rescale_weights = TRUE,
                perturb_benchmark = FALSE,
                benchmark_target_se = NULL,
                allow_zero_benchmark_se = FALSE,
                bench_boundary = c("estimated", "model", "agresti_coull"),
                verbose = FALSE,
                configs = NULL,
                config_seed = NULL,
                interval_scale = c("natural", "transformed"),
                keep_replicates = FALSE,
                interval_method = c("basic", "plus"),
                area_pool = c("out_of_fold", "in_sample", "by_status"),
                sub_pool = c("in_sample", "out_of_fold", "out_of_fold_domain"),
                area_deflate = FALSE,
                sub_deflate = FALSE,
                area_sampling_var = NULL,
                sub_sampling_var = NULL,
                pool_folds = 10,
                pool_seed = 123,
                pool_fit_seed = NULL,
                pool_tune = NULL,
                impute_single_ea = TRUE,
                deflate_from = c("outcomes", "residuals"),
                gbm_engine = getOption("xgb.gbm_engine", "xgboost"),
                n_bag = getOption("xgb.n_bag", 5L),
                early_stopping_rounds = NULL,
                cv_nfold = 10L,
                extra_trees = TRUE,
                bootstrap_method = c("simulation", "povmap", "mdn"),
                draw_weights = NULL,
                area_draw_weight = c("population", "mdn_legacy"),
                draw_households = NULL,
                ea_noise_var = NULL,
                psu = NULL,
                sim_folds = 10L,
                sim_condition = FALSE,
                sim_detail = FALSE,
                clip = "auto",
                ...){

  #1. Initialize
  ## which pool and draw arguments were given (before any of them is reassigned), for bootstrap_method = "mdn"
  mdn_explicit <- c(area_pool = !missing(area_pool), sub_pool = !missing(sub_pool))
  mdn_weighted_draws <- missing(weightedBS) || isTRUE(weightedBS)
  .assert_xgb_version()
  gbm_engine <- .xgb_resolve_engine(gbm_engine, explicit = !missing(gbm_engine))
  gb <- .xgb_check_gb(gbm_engine, n_bag, early_stopping_rounds, cv_nfold, extra_trees)
  if (!is.null(pool_tune) && !.xgb_gb_plain(gb))
    stop("pool_tune reuses xgboost fits with a fixed number of rounds, so it needs gbm_engine = \"xgboost\", ",
         "n_bag = 1 and early_stopping_rounds = NULL.", call. = FALSE)
  smearing <- match.arg(smearing)
  bench_boundary <- match.arg(bench_boundary)
  interval_scale <- match.arg(interval_scale)
  interval_method <- match.arg(interval_method)
  area_pool <- match.arg(area_pool)
  sub_pool <- match.arg(sub_pool)
  deflate_from <- match.arg(deflate_from)
  bootstrap_method_default <- missing(bootstrap_method)
  bootstrap_method <- match.arg(bootstrap_method)
  for (a in c("sim_condition", "sim_detail")) {
    v <- get(a)
    if (!is.logical(v) || length(v) != 1L || is.na(v)) stop(a, " must be TRUE or FALSE.", call. = FALSE)
  }
  if (bootstrap_method_default) {
    ## The simulation is the default where its EA term can be built. Otherwise the out-of-fold residual
    ## bootstrap of earlier versions runs, with a message, so that existing calls keep working.
    if (!isTRUE(bootstrap)) {
      bootstrap_method <- "povmap"
    } else {
      why <- NULL
      if (is.null(ea_noise_var)) {
        why <- "no ea_noise_var was given"
      } else if (missing(sub_domains) || is.null(sub_domains) || anyDuplicated(as.character(smp_data[[sub_domains]]))) {
        why <- "sub_domains is not the EA (one sample row per sub-domain)"
      } else {
        chk <- tryCatch(.xgb_check_sim(bootstrap_type, benchmark, configs, transformation, interval_scale, boot_estimates,
                                       area_pool, sub_pool, area_deflate, sub_deflate, pool_tune, mdn_explicit, gb),
                        error = function(e) conditionMessage(e))
        if (is.character(chk)) why <- sub("^bootstrap_method = \"simulation\" ", "the call does not fit it: it ", chk)
      }
      if (!is.null(why)) {
        message("xgb(): the default simulation intervals need the EA term, but ", why,
                ". Using the out-of-fold residual bootstrap instead", if (!is.null(ea_noise_var) || !is.null(psu)) ", without ea_noise_var and psu",
                ". Set bootstrap_method to choose explicitly.")
        bootstrap_method <- "povmap"; ea_noise_var <- NULL; psu <- NULL
      }
    }
  }
  if (bootstrap_method == "mdn") {
    .xgb_check_mdn(bootstrap_type, benchmark, configs, transformation, interval_scale, boot_estimates,
                   area_pool, sub_pool, area_deflate, sub_deflate, pool_tune, mdn_explicit)
    ## the paper builds its own pools after the fit: no out-of-fold pool fits
    area_pool <- "in_sample"; sub_pool <- "in_sample"
    if (!is.null(draw_weights) && (!is.character(draw_weights) || length(draw_weights) != 1L || !draw_weights %in% names(smp_data)))
      stop("draw_weights must be the name of a column of smp_data.", call. = FALSE)
    if (!is.null(draw_households) && (!is.character(draw_households) || length(draw_households) != 1L ||
                                      !draw_households %in% names(smp_data)))
      stop("draw_households must be the name of a column of smp_data.", call. = FALSE)
  } else if (!is.null(draw_weights)) {
    stop("draw_weights is used only with bootstrap_method = \"mdn\".", call. = FALSE)
  }
  if (bootstrap_method == "simulation") {
    .xgb_check_sim(bootstrap_type, benchmark, configs, transformation, interval_scale, boot_estimates,
                   area_pool, sub_pool, area_deflate, sub_deflate, pool_tune, mdn_explicit, gb)
    area_pool <- "in_sample"; sub_pool <- "in_sample"
    for (a in c("psu", "ea_noise_var")) {
      v <- get(a)
      if (!is.null(v) && is.character(v) && (length(v) != 1L || !v %in% names(smp_data)))
        stop(a, " must be the name of a column of smp_data.", call. = FALSE)
    }
    if (!is.null(psu) && !is.character(psu)) stop("psu must be the name of a column of smp_data.", call. = FALSE)
    if (!is.null(ea_noise_var) && !is.character(ea_noise_var) &&
        !(is.numeric(ea_noise_var) && length(ea_noise_var) == 1L && is.finite(ea_noise_var) && ea_noise_var >= 0))
      stop("ea_noise_var must be the name of a column of smp_data or one non-negative number.", call. = FALSE)
  } else if (!is.null(psu) || !is.null(ea_noise_var)) {
    stop("psu and ea_noise_var are used only with bootstrap_method = \"simulation\".", call. = FALSE)
  }
  area_draw_weight <- match.arg(area_draw_weight)
  if (area_draw_weight == "mdn_legacy") {
    if (bootstrap_method != "mdn")
      stop("area_draw_weight = \"mdn_legacy\" is used only with bootstrap_method = \"mdn\".", call. = FALSE)
    if (is.null(draw_households))
      stop("area_draw_weight = \"mdn_legacy\" needs draw_households, the column of sampled households.", call. = FALSE)
  } else if (!is.null(draw_households)) {
    stop("draw_households is used only with area_draw_weight = \"mdn_legacy\".", call. = FALSE)
  }
  if (deflate_from == "residuals" && !is.null(area_sampling_var))
    stop("deflate_from = \"residuals\" computes the sampling variance from the residuals; leave area_sampling_var NULL.", call. = FALSE)
  if (!is.logical(area_deflate) || !is.logical(sub_deflate) || length(area_deflate) != 1L || length(sub_deflate) != 1L)
    stop("area_deflate and sub_deflate must be TRUE or FALSE.", call. = FALSE)
  if (!is.null(pool_tune) && !area_pool %in% c("out_of_fold", "by_status"))
    stop("pool_tune is used only with area_pool = \"out_of_fold\" or \"by_status\".", call. = FALSE)
  if (interval_scale == "transformed") {
    if (isTRUE(boot_estimates)) stop("interval_scale = \"transformed\" is not available with boot_estimates = TRUE.")
    interval_fns <- .interval_scale_fns(transformation)   # stops for transformations without a bounded, invertible form
  }
  out_call <- match.call()
  # Without smp_weights every sample row weighs the same. A column of ones stands in for the weights,
  # so the code below that reads the weights by column name works unchanged.
  weights_given <- !is.null(smp_weights)
  if (!weights_given) {
    smp_weights <- ".povmap_unit_weight"
    smp_data[[smp_weights]] <- 1
  }
  # default to using sample weights for benchmarking if internal benchmarking
  if (is.null(benchmark_weights) & !is.null(smp_weights)) {
    benchmark_weights <- smp_weights
  }
  collapse::set_collapse(sort = FALSE)
  config_draws <- NULL

  # 1. Framework for xgb
  #_____________________________________________________________________________
  fwk <- framework_xgb(fixed = fixed,
                       smp_data = smp_data,
                       pop_data = pop_data,
                       smp_weights = smp_weights,
                       pop_weights = pop_weights,
                       domains = domains,
                       transformation = transformation,
                       conf_level = conf_level,
                       sub_domains = sub_domains,
                       na.rm = na.rm,
                       benchmark = benchmark,
                       benchmark_level = benchmark_level,
                       benchmark_weights = benchmark_weights,
                       benchmark_type = benchmark_type,
                       variance_y = variance_y)

  ## clip (default "auto"): the range the area estimates are clipped to, from the support of the outcome
  ## (see .resolve_clip_range). NULL clips nothing, and then the output is that of povmap 1.0.8.9034.
  area_clip <- .resolve_clip_range(clip, as.numeric(unlist(fwk$Y_smp, use.names = FALSE)), "clip")
  clip_raw <- NULL   # the unclipped point estimates, filled by clip_domains_pred()
  clip_domains_pred <- function(dp) {
    ## clips the point estimates of domains_pred once, after the benchmark and after the bootstrap, keeping
    ## the unclipped values in clip_raw (in the enclosing frame)
    if (is.null(area_clip) || !is.null(clip_raw)) return(dp)
    raw <- list(Domain = as.character(dp$domains), Mean = dp$hat_pc, Mean_agg = dp$hat)
    if (!is.null(dp$hat_bench)) raw$Mean_bench <- dp$hat_bench
    clip_raw <<- raw
    for (cl in intersect(c("hat", "hat_pc", "hat_bench"), names(dp))) dp[[cl]] <- .clip_values(dp[[cl]], area_clip)
    dp
  }
  clip_rep <- list()   # counts of clipped replicate values

  # 2. Obtain direct estimates
  #_____________________________________________________________________________
  #Transform outcome if called for
  if (transformation=="arcsin"){
    transform_outcome <- arcsin_transform
    back_transform_outcome <- arcsin_transform_back
  }
  else if (transformation=="sqrt"){
    if (min(fwk$Y_smp) < 0) stop("Outcome must be non-negative when using the sqrt transformation")
    transform_outcome <- sqrt_transform
    back_transform_outcome <- sqrt_transform_back
  }
  else if (transformation=="log"){
    transform_outcome <- log_transform
    back_transform_outcome <- log_transform_back
  }
  else if (transformation=="log.shift") {
    # Compute shift from sample data: ensures min(y) + ls_lambda > 0
    ls_lambda <- if (min(fwk$Y_smp) <= 0) abs(min(fwk$Y_smp)) + 1 else 0
    transform_outcome      <- function(y) list(y = log(y + ls_lambda), shift = NULL)
    back_transform_outcome <- function(y) exp(y) - ls_lambda
  }
  else if (transformation=="logistic") {
    transform_outcome <- logit_transform_epsilon
    back_transform_outcome <- logit_transform_back
  }

  else if (transformation=="poisson") {
    if (min(fwk$Y_smp) < 0) stop("Outcome must be non-negative when using the poisson transformation")
    transform_outcome <- poisson_transform
    back_transform_outcome <- poisson_transform_back
  }
  else if (transformation=="no") {
    transform_outcome <- no_transform
    back_transform_outcome <- no_transform_back
    # Have to distinguish between no_transform and from no_transform_back because of shift parameter
  }
  else {
    stop("transformation must be 'no', 'log', 'log.shift', 'logistic', 'arcsin', or 'poisson'")
  }

  # Create a dataframe with sub_domains data
  sub_domains_direct <- data.frame(fwk$Y_smp,
                                   fwk$X_smp[sub_domains],
                                   fwk$X_smp[domains],
                                   fwk$smp_weights_vec)
  colnames(sub_domains_direct) <- c("outcome", sub_domains, "domains","smp_weights")


  # 3. Set up data to estimate XGBoost and generate point estimates

  X_smp_xgb <- fwk$X_smp[c(fwk$covariates)]
  #X_smp_xgb[,c(paste0(domains),paste0(sub_domains))] <- list(NULL)

  #We only want the predictors
  X_pop_xgb <- fwk$X_pop[,fwk$covariates]

  set.seed(seed)
  params <- list(max_depth          = max_depth,
                 colsample_bytree   = colsample_bytree,
                 colsample_bylevel  = colsample_bylevel,
                 colsample_bynode   = colsample_bynode,
                 subsample          = subsample,
                 min_child_weight   = min_child_weight,
                 eta                = eta,
                 gamma              = gamma,
                 max_delta_step     = max_delta_step,
                 lambda             = lambda,
                 alpha              = alpha,
                 nthread            = 1,
                 ...)

  # Rescale weights within each domain so they sum to the domain sample size
  # This prevents populous domains from dominating the loss function
  if (rescale_weights) {
    domain_sum_wts <- ave(fwk$smp_weights_vec, sub_domains_direct$domains, FUN = sum)
    domain_n <- ave(fwk$smp_weights_vec, sub_domains_direct$domains, FUN = length)
    smp_weights_rescaled <- fwk$smp_weights_vec * domain_n / domain_sum_wts
  } else {
    smp_weights_rescaled <- fwk$smp_weights_vec
  }

  # Estimate model
  if (is.null(configs)) {
  xgb_model <- point_estim_xgb(smearing=smearing,params=params,smp_X=X_smp_xgb,
                               smp_Y=sub_domains_direct$outcome,
                               smp_weight= smp_weights_rescaled/mean(smp_weights_rescaled),
                               pop_X=X_pop_xgb,
                               sub_domains=sub_domains,
                               nrounds=nrounds,
                               transform_outcome=transform_outcome,
                               back_transform_outcome = back_transform_outcome,
                               L=L,
                               fwk=fwk,
                               variance_y = variance_y,
                               transformation = transformation,
                               gb = gb, smp_dom = sub_domains_direct$domains)
  } else {
    ## Configuration averaging: the usual point path for each configuration, each from set.seed(seed),
    ## so configuration 1 is fitted exactly as a scalar call with its values would be. The RNG state
    ## after configuration 1 is restored afterwards, so the draws that follow (benchmark
    ## perturbations) do not depend on how many configurations there are.
    hp_xgb <- names(.xgb_xgb_defaults())
    given <- intersect(names(out_call)[-1], hp_xgb)
    if (length(given))
      stop("with configs, leave the hyperparameter arguments at their defaults (given: ",
           paste(given, collapse = ", "), ").", call. = FALSE)
    configs <- .xgb_check_configs(configs, defaults = .xgb_xgb_defaults())
    cfg_params <- vector("list", nrow(configs))
    cfg_fits <- vector("list", nrow(configs))
    for (k in seq_len(nrow(configs))) {
      set.seed(seed)
      cfg_params[[k]] <- params
      for (h in setdiff(hp_xgb, "nrounds")) cfg_params[[k]][[h]] <- configs[[h]][k]
      cfg_fits[[k]] <- point_estim_xgb(smearing=smearing,params=cfg_params[[k]],smp_X=X_smp_xgb,
                                       smp_Y=sub_domains_direct$outcome,
                                       smp_weight= smp_weights_rescaled/mean(smp_weights_rescaled),
                                       pop_X=X_pop_xgb,
                                       sub_domains=sub_domains,
                                       nrounds=configs$nrounds[k],
                                       transform_outcome=transform_outcome,
                                       back_transform_outcome = back_transform_outcome,
                                       L=L,
                                       fwk=fwk,
                                       variance_y = variance_y,
                                       transformation = transformation,
                                       gb = gb, smp_dom = sub_domains_direct$domains)
      if (k == 1) rng_after_first <- get(".Random.seed", envir = globalenv())
    }
    assign(".Random.seed", rng_after_first, envir = globalenv())
    xgb_model <- cfg_fits[[1]]
    ## the bootstrap below runs on configuration 1's parameters unless a replicate draws another
    params <- cfg_params[[1]]
    nrounds <- configs$nrounds[1]
  }

  ## Residual pools other than the fit's own (area_pool, sub_pool, deflation). Runs after the point estimate, so
  ## the estimate does not depend on it, and leaves the random-number state alone.
  pools_record <- NULL
  if (area_pool != "in_sample" || sub_pool != "in_sample" || area_deflate || sub_deflate) {
    pr <- .xgb_apply_pools(fits = if (is.null(configs)) list(xgb_model) else cfg_fits,
                           cfg_params = if (is.null(configs)) list(params) else cfg_params,
                           cfg_nrounds = if (is.null(configs)) nrounds else configs$nrounds,
                           fwk = fwk, X_smp_xgb = X_smp_xgb, X_pop_xgb = X_pop_xgb, transform_outcome = transform_outcome,
                           transformation = transformation, rescale_weights = rescale_weights, variance_y = variance_y,
                           domains = domains, sub_domains = sub_domains, area_pool = area_pool, sub_pool = sub_pool,
                           area_deflate = area_deflate, sub_deflate = sub_deflate, area_sampling_var = area_sampling_var,
                           sub_sampling_var = sub_sampling_var, pool_folds = pool_folds, pool_seed = pool_seed,
                           pool_fit_seed = pool_fit_seed, pool_tune = pool_tune, seed = seed,
                           weighted_draw = (weightedBS == TRUE & weights_given), impute_single_ea = impute_single_ea,
                           deflate_from = deflate_from, gb = .xgb_gb_single(gb))
    if (is.null(configs)) xgb_model <- pr$fits[[1]] else { cfg_fits <- pr$fits; xgb_model <- cfg_fits[[1]] }
    pools_record <- pr$record
  }

  ## the boosters of the point fit: `model` is the first one (the only one by default)
  gb_fit <- xgb_model$model
  xgb_fit <- .xgb_gb_first(gb_fit)
  domains_pred <- xgb_model$predictions
  if (!is.null(configs)) {
    ## weighted average of the configurations' domain estimates (both orders), aligned by domain
    cfg_dom <- domains_pred$domains
    cfg_hat_pc <- matrix(vapply(cfg_fits, function(f) f$predictions$hat_pc[match(cfg_dom, f$predictions$domains)],
                                numeric(length(cfg_dom))), nrow = length(cfg_dom))
    cfg_hat <- matrix(vapply(cfg_fits, function(f) f$predictions$hat[match(cfg_dom, f$predictions$domains)],
                             numeric(length(cfg_dom))), nrow = length(cfg_dom))
    domains_pred$hat_pc <- as.numeric(cfg_hat_pc %*% configs$weight)
    domains_pred$hat <- as.numeric(cfg_hat %*% configs$weight)
  }

  ### write predictions to file if needed
  if (!is.null(ydump)) {
    saveRDS(xgb_model$sub_predictions, ydump)
  }

  resid_sub_domains <- xgb_model$resid_sub_domains
  resid_domains <- xgb_model$resid_domains
  ## area_pool = "by_status": the out-of-fold pool the census-only (unsampled) domains draw from; NULL otherwise
  resid_domains_alt <- xgb_model$resid_domains_alt
  sampled_domain_names <- if (is.null(resid_domains_alt)) NULL else as.character(xgb_model$domains)



  #browser()
  #4. benchmark area-level estimates and transform these if option is selected, so bootstrap can draw from the residuals of the benchmarked estimates
  if (!is.null(benchmark)) {
    # Benchmark the PER-CELL-order point (hat_pc) so the benchmarked point sits on
    # the same per-cell back-transform order as sim_truth. The non-benchmarked
    # point (domains_pred$hat, aggregate order) is left untouched.
    .bd_env <- if (bench_boundary != "agresti_coull" && identical(benchmark_type, "logit_raking")) list2env(list(record_boundary = TRUE), parent = emptyenv())   # collects the groups with a target of exactly 0 or 1
    domains_pred$hat_bench <- add_benchmark(x=domains_pred$hat_pc,benchmark_level=benchmark_level,
                                            fwk=fwk,fixed=fixed,benchmark=benchmark,benchmark_type=benchmark_type,
                                            domains=domains_pred$domains, .cache = .bd_env, boundary = bench_boundary)
    domains_pred$hat_bench_t <- transform_outcome(domains_pred$hat_bench)$y
    # construct residuals from transformed benchmark estimate
    domains_direct_t <- transform_outcome(collapse::fmean(sub_domains_direct$outcome,g=sub_domains_direct$domains,w=sub_domains_direct$smp_weights))$y
    domains_direct_t <- data.frame(domains_direct_t = domains_direct_t,domains=names(domains_direct_t))
    domains_direct_t <- dplyr::inner_join(domains_direct_t,domains_pred,by="domains")
    domains_direct_t_union <- domains_direct_t[domains_direct_t$domains %in% xgb_model$domains,] # limit to domains contains in sample and population
    resid_domains_bench <-  domains_direct_t_union$domains_direct_t - domains_direct_t_union$hat_bench_t
  }

  # Bootstrap
  #_____________________________________________________________________________
  # initialize matrices to store results

  B_results <- matrix(data = NA, nrow = B, ncol = nrow(domains_pred))
  B_results_bench <- matrix(data = NA, nrow = B, ncol = nrow(domains_pred))
  colnames(B_results) <- domains_pred$domains

  # Sample with probability proportional to sample weight if weightsBS = TRUE
  if (weightedBS==T & weights_given) {
    #pop_subarea_d <- sub_domains_direct$smp_weights/sum(sub_domains_direct$smp_weights)
    pop_subarea_d <- xgb_model$wt_sub_domains/sum(xgb_model$wt_sub_domains)
    #domain_wts <- aggregate(sub_domains_direct$smp_weights,by=list(sub_domains_direct$domains),FUN=sum)$x
    #domain_wts <- collapse::fsum(sub_domains_direct$smp_weights,g=sub_domains_direct$domains,use.g.names=T)
    domain_wts <- xgb_model$wt_domains
    pop_area_d <- domain_wts/sum(domain_wts)
  } else {
    # Otherwise sample each subarea and area with fixed proobability
    pop_subarea_d <- rep(1/length(resid_sub_domains),length(resid_sub_domains))
    pop_area_d <- rep(1/length(resid_domains),length(resid_domains))
  }

  B_sub <- xgb_model$sub_predictions

  # Standard error of the benchmark-level (e.g. province) direct target, used as
  # the SD of the benchmark-target perturbation, then pre-generate all B
  # perturbations as a named matrix so parallel foreach workers receive a simple
  # object (no rnorm inside workers).
  #
  # Preferred: the caller supplies `benchmark_target_se`, a named vector giving
  # the design-based SE of each benchmark-level direct estimate (keyed by the
  # benchmark_level group value). This should be the SAME estimator that produces
  # the published direct-estimate confidence intervals -- typically the
  # cluster-robust (Taylor) SE -- so the perturbation injects exactly the
  # uncertainty the target is reported with, by construction.
  #
  # Fallback (benchmark_target_se = NULL): the internal Horvitz-Thompson centered
  # variance of the weighted mean (ht_var_weighted_mean), computed from the
  # supplied sample. This is design-based but is computed on the (enumeration-area
  # aggregated) sample handed to xgb(), so it can differ slightly from a
  # cluster-robust SE built on the full microdata; prefer benchmark_target_se when
  # the matching direct SEs are available.
  if (perturb_benchmark && !is.null(benchmark_level)) {
    groups_bm <- unique(as.character(fwk$smp_data[[benchmark_level]]))
    if (!is.null(benchmark_target_se)) {
      nm <- names(benchmark_target_se)
      if (is.null(nm)) stop("perturb_benchmark: benchmark_target_se must be a named vector keyed by benchmark_level group.")
      bm_ht_se <- setNames(rep(NA_real_, length(groups_bm)), groups_bm)
      hit <- intersect(groups_bm, nm)
      bm_ht_se[hit] <- as.numeric(benchmark_target_se[hit])
      .check_benchmark_se(bm_ht_se[hit], "benchmark_target_se", allow_zero_benchmark_se)
      if (any(is.na(bm_ht_se))) stop(sprintf(
        "perturb_benchmark: benchmark_target_se is missing %d of %d benchmark groups: %s",
        sum(is.na(bm_ht_se)), length(bm_ht_se),
        paste(names(bm_ht_se)[is.na(bm_ht_se)], collapse = ", ")))
      if (verbose) message(sprintf(
        "perturb_benchmark: supplied direct SE at benchmark level - median %.4f, range [%.4f, %.4f]",
        median(bm_ht_se), min(bm_ht_se), max(bm_ht_se)))
    } else {
      bm_ht_var <- ht_var_weighted_mean(
        y = fwk$smp_data[[fwk$outcome]],
        w = fwk$smp_data[[benchmark_weights]],
        g = fwk$smp_data[[benchmark_level]]
      )
      bm_ht_se <- sqrt(bm_ht_var)
      if (any(is.na(bm_ht_se))) {
        warning("perturb_benchmark: some benchmark groups have n < 2; HT SE set to 0 for those groups.")
        bm_ht_se[is.na(bm_ht_se)] <- 0
      }
      # The internal estimate is zero too when every sampled unit of a group has the same outcome (a direct
      # estimate on the boundary of its range) or the group has fewer than 2 units: same guard as for a supplied SE.
      .check_benchmark_se(bm_ht_se, "the internal Horvitz-Thompson standard error of the benchmark target", allow_zero_benchmark_se, tol = 1e-10)
      if (verbose) message(sprintf(
        "perturb_benchmark: internal HT SE at benchmark level - median %.4f, range [%.4f, %.4f]",
        median(bm_ht_se), min(bm_ht_se), max(bm_ht_se)
      ))
    }
    # B x n_groups matrix: row j gives the noise to add in bootstrap iteration j.
    # Pre-generating avoids rnorm() inside parallel workers (unpredictable RNG state)
    # and makes the draws reproducible given the outer seed.
    bm_perturbations <- matrix(
      rnorm(B * length(bm_ht_se), mean = 0, sd = rep(bm_ht_se, each = B)),
      nrow = B, ncol = length(bm_ht_se),
      dimnames = list(NULL, names(bm_ht_se))
    )
  } else {
    bm_perturbations <- NULL
  }

  if (bootstrap==T && bootstrap_method == "povmap") {

    if (center_residuals==T) {
      resid_sub_domains <- resid_sub_domains-weighted.mean(resid_sub_domains,w=pop_subarea_d)
      resid_domains <- resid_domains-weighted.mean(resid_domains,w=pop_area_d)
      if (!is.null(resid_domains_alt)) resid_domains_alt <- resid_domains_alt-weighted.mean(resid_domains_alt,w=pop_area_d)
      #resid_sub_domains_rescaled <- resid_sub_domains_rescaled-weighted.mean(resid_sub_domains_rescaled,w=pop_subarea_d)
      #resid_domains_rescaled <- resid_domains_rescaled-weighted.mean(resid_domains_rescaled,w=pop_area_d)
      if (!is.null(benchmark)) {
        resid_domains_bench <- resid_domains_bench - weighted.mean(resid_domains_bench,w=pop_area_d)
      }
    }

    if (!is.null(fwk$variance_y)) {
      het_correction <- fwk$smp_data[,fwk$variance_y]^-0.5
    }
    else {
      het_correction <- rep(1,length(fwk$smp_weights_vec))
    }


    ## Configuration averaging: each replicate uses one configuration, drawn with probability equal to
    ## its weight. The draws come from their own stream (config_seed) with the global RNG state saved
    ## and restored, so the replicate streams below (doRNG, keyed by seed) are unchanged. With one
    ## configuration nothing is drawn and the loop runs exactly as without configs.
    cfg_boot <- NULL
    if (!is.null(configs) && nrow(configs) > 1) {
      cfg_boot <- lapply(seq_along(cfg_fits), function(k) {
        f <- cfg_fits[[k]]
        rs <- f$resid_sub_domains; rd <- f$resid_domains
        if (center_residuals==T) {
          rs <- rs - weighted.mean(rs, w = pop_subarea_d)
          rd <- rd - weighted.mean(rd, w = pop_area_d)
        }
        rda <- f$resid_domains_alt
        if (!is.null(rda) && center_residuals==T) rda <- rda - weighted.mean(rda, w = pop_area_d)
        list(B_sub = f$sub_predictions, resid_sub_domains = rs, resid_domains = rd, resid_domains_alt = rda,
             params = cfg_params[[k]], nrounds = configs$nrounds[k])
      })
      had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
      if (had_seed) saved_seed <- get(".Random.seed", envir = globalenv())
      set.seed(if (is.null(config_seed)) seed else config_seed)
      config_draws <- sample.int(nrow(configs), B, replace = TRUE, prob = configs$weight)
      if (had_seed) assign(".Random.seed", saved_seed, envir = globalenv()) else rm(".Random.seed", envir = globalenv())
    }

    clusters <- unique(smp_data[,fwk$domains])
    if (cpus>1) {
      cl <- parallel::makeCluster(cpus)
      doSNOW::registerDoSNOW(cl)
    }
    else {
      foreach::registerDoSEQ()
    }

    # Reproducible parallel RNG. Without this, the foreach %dopar% below draws
    # unseeded random numbers in each worker, so Var_bench and the benchmarked
    # CIs drift run-to-run at the same seed. registerDoRNG assigns each iteration
    # j its own L'Ecuyer-CMRG stream derived from `seed`, independent of how
    # iterations are scheduled across workers, making the bootstrap byte-for-byte
    # reproducible. Applies to both the doSNOW (parallel) and doSEQ (sequential)
    # backends and does not affect the point-estimate RNG (set.seed elsewhere).
    doRNG::registerDoRNG(seed)

    cat("Beginning bootstrap \n")
    #for (j in 1:B){

    pb <- txtProgressBar(max = B, style = 3)
    progress <- function(n) setTxtProgressBar(pb, n)

    #browser()
    B_results_list <- foreach(j = 1:B,
                              .combine = rbind,
                              .errorhandling = "stop",
                              .packages = c("xgboost", if (gb$engine == "lightgbm") "lightgbm"),
                              .options.snow = list(progress = progress)) %dopar% {

                                # A PSOCK worker starts with collapse's default sort = TRUE;
                                # xgb() runs the master with sort = FALSE. Match the master
                                # so every grouped result comes out in the same domain order
                                # whatever the number of workers.
                                collapse::set_collapse(sort = FALSE)


                                #displayevery = max(round(B/10,0),1)

                                #if (j %% displayevery==0) {
                                #cat(paste0("replication ",j," of ",B,"\n"))
                                #}

                                ## configuration averaging: this replicate's configuration (its fit's
                                ## predictions and residual pools generate the population; its
                                ## hyperparameters refit). Local to the replicate.
                                if (!is.null(cfg_boot)) {
                                  cfg_j <- cfg_boot[[config_draws[j]]]
                                  B_sub <- cfg_j$B_sub
                                  resid_sub_domains <- cfg_j$resid_sub_domains
                                  resid_domains <- cfg_j$resid_domains
                                  resid_domains_alt <- cfg_j$resid_domains_alt
                                  params <- cfg_j$params
                                  nrounds <- cfg_j$nrounds
                                }

                                if (bootstrap_type=="residual") {
                                  # First implement a standard residual bootstrap
                                  # randomly sample residuals USING THE WEIGHTS CALCULATED ABOVE if weighted_BS==TRUE
                                  sub_domains_draw <- resid_sub_domains[sample(1:length(resid_sub_domains),nrow(B_sub), prob=pop_subarea_d,
                                                                               replace = TRUE)]
                                  # This undoes rescaling of subarea residuals if variance_y is specified
                                  #if (!is.null(variance_y)) {
                                  #sub_domains_draw <- sub_domains_draw*(B_sub[,fwk$pop_weights]^-0.5)
                                  #}

                                  B_sub$sim_t <- as.numeric(B_sub$hat_t) + sub_domains_draw
                                  # aggregate to area
                                  B_domains <- .boot_domain_wmean(x=B_sub$sim_t,g=B_sub[,fwk$domains],w=B_sub[,fwk$pop_weights],what="sim_t")

                                  B_domains <- data.frame("domains" = names(B_domains),"sim_t" = B_domains)
                                  if (!is.null(benchmark_level)) {
                                    B_domains[,benchmark_level]<-collapse::ffirst(x=B_sub[,benchmark_level],g=B_sub[,fwk$domains])
                                  }
                                  B_domains$hat_t <- .boot_domain_wmean(x=B_sub$hat_t,g=B_sub[,fwk$domains],w=B_sub[,fwk$pop_weights],what="hat_t")

                                  #B_domains <- data.frame("domains" = unique(B_sub$domains),"sim" = B_domains)
                                  area_idx <- sample(1:length(resid_domains), nrow(B_domains), prob=pop_area_d, replace = TRUE)
                                  area_val <- resid_domains[area_idx]
                                  ## area_pool = "by_status": census-only domains draw from the out-of-fold pool (same positions, same draws)
                                  if (!is.null(resid_domains_alt)) { un <- !(as.character(B_domains$domains) %in% sampled_domain_names); area_val[un] <- resid_domains_alt[area_idx][un] }
                                  area_draw <- data.frame(domains=B_domains$domains,area_draw=area_val)
                                  B_domains <- left_join(B_domains,area_draw,by="domains")

                                  # Add bootstrapped area residual and back transform
                                  B_domains$sim_t_plus_area <- B_domains$sim_t +B_domains$area_draw
                                  B_domains$sim_plus_area <- back_transform_outcome(B_domains$sim_t_plus_area)

                                  # [ORDER] Per-cell replicate, so the interval quantiles follow the
                                  # same back-transform-then-aggregate order as the point estimate
                                  # (hat_pc). Mirrors point_estim_xgb lines ~1144-1149 and the
                                  # benchmark branch below. The area draw is REUSED, not redrawn, so
                                  # this consumes no additional RNG and the bootstrap stream is
                                  # unchanged; with transformation = "no" back_transform_outcome is
                                  # the identity and sim_plus_area_pc == sim_plus_area exactly.
                                  sub_area_draw_pc <- area_draw$area_draw[match(B_sub[,fwk$domains],
                                                                                area_draw$domains)]
                                  B_domains$sim_plus_area_pc <- .boot_domain_wmean(
                                    x = back_transform_outcome(B_sub$sim_t + sub_area_draw_pc),
                                    g = B_sub[,fwk$domains], w = B_sub[,fwk$pop_weights],
                                    what = "sim_plus_area_pc")



                                  if (!is.null(benchmark)) {
                                    # Benchmarking requires a different bootstrapping procedure because the residuals are no longer independent.
                                    # We implement the same type of approach used in parametric bootstraps
                                    # 1. Redraw areas from benchmarked area distribution and calculate simulated "truth" mean for each domain

                                    # Draw from resid_domains (model-based area residuals) rather than resid_domains_bench.
                                    # resid_domains_bench is (direct estimate - benchmarked model prediction) and is dominated
                                    # by sampling error in the direct estimate, not by the area random effect. The bootstrap
                                    # population should reflect the model's data-generating process, which uses resid_domains.
                                    area_idx_b <- sample(1:length(resid_domains), nrow(B_domains), prob=pop_area_d, replace = TRUE)
                                    area_val_b <- resid_domains[area_idx_b]
                                    if (!is.null(resid_domains_alt)) { un_b <- !(as.character(B_domains$domains) %in% sampled_domain_names); area_val_b[un_b] <- resid_domains_alt[area_idx_b][un_b] }
                                    area_draws_bench <- data.frame(domains=B_domains$domains,area_draw=area_val_b)

                                    colnames(area_draws_bench)[1]=fwk$domains
                                    B_sub <- dplyr::left_join(B_sub,area_draws_bench,by=fwk$domains)
                                    B_sub$sim_t_plus_area <- B_sub$sim_t+B_sub$area_draw
                                    B_sub$sim_plus_area <- back_transform_outcome(B_sub$sim_t_plus_area)
                                    B_sub$area_draw <- NULL

                                    # Truth for each domain: the population-weighted mean of its simulated
                                    # cells, each of which carries its own domain's area draw.
                                    B_domains$sim_truth <- .boot_domain_wmean(x=B_sub$sim_plus_area,g=B_sub[,fwk$domains],w=B_sub[,fwk$pop_weights],what="sim_truth")

                                    # 2. Extract sample observations from new population
                                    covariates_no_popwt <- setdiff(fwk$covariates, fwk$pop_weights)
                                    B_sample <- dplyr::inner_join(smp_data[, c(fwk$sub_domains, covariates_no_popwt, fwk$smp_weights, fwk$variance_y)]
                                                                   , B_sub, by=fwk$sub_domains)
                                    #B_sample$sim_plus_area <- back_transform_outcome(B_sample$sim_t_plus_area)

                                    #2.5 Truncate new dependent variable if necessary
                                    if ((!is.null(list(...)$objective) && list(...)$objective=="reg:logistic") & transformation=="no") {
                                      B_sample$sim_t_plus_area <- pmax(0, pmin(1, B_sample$sim_t_plus_area))
                                    }
                                    else if (!is.null(list(...)$objective) && list(...)$objective=="reg:gamma" && bootstrap_type=="residual") {
                                      B_sample$sim_t_plus_area <- pmax(1e-5, B_sample$sim_t_plus_area)
                                    }
                                    else if (transformation=="arcsin") {
                                      # Clamp to [0, 1] to prevent NaN from arcsin transform of out-of-range values
                                      B_sample$sim_plus_area <- pmax(0, pmin(1, B_sample$sim_plus_area))
                                    }
                                    else if (transformation=="log") {
                                      # Ensure positive values for log transform
                                      B_sample$sim_plus_area <- pmax(1e-10, B_sample$sim_plus_area)
                                    }
                                    else if (transformation=="log.shift") {
                                      # Ensure y + ls_lambda > 0 for log(y + ls_lambda)
                                      B_sample$sim_plus_area <- pmax(-ls_lambda + 1e-10, B_sample$sim_plus_area)
                                    }

                                    # Guard: error if any NaN/Inf in the bootstrap dependent variable before re-estimation
                                    boot_y <- if (transformation == "arcsin") B_sample$sim_plus_area else B_sample$sim_t_plus_area
                                    bad_vals <- is.nan(boot_y) | is.infinite(boot_y)
                                    if (any(bad_vals)) {
                                      stop(sprintf("Bootstrap iteration produced %d NaN/Inf values in simulated outcome. This may indicate that benchmarking is producing out-of-range estimates.", sum(bad_vals)))
                                    }

                                    X_smp_boot <- B_sample[,fwk$covariates]
                                    if (!is.null(fwk$variance_y)) {
                                      boot_het <- B_sample[,fwk$variance_y]^-0.5
                                    } else {
                                      boot_het <- 1
                                    }
                                    boot_weights <- B_sample[,fwk$smp_weights] * boot_het
                                    # Rescale weights within each domain so they sum to the domain sample size
                                    if (rescale_weights) {
                                      boot_domain_sum_wts <- ave(boot_weights, B_sample[,fwk$domains], FUN = sum)
                                      boot_domain_n <- ave(boot_weights, B_sample[,fwk$domains], FUN = length)
                                      boot_weights <- boot_weights * boot_domain_n / boot_domain_sum_wts
                                    }
                                    boot_weights <- boot_weights / mean(boot_weights)

                                    # 3. Generate predictions using new sample values in arcsin space
                                    predictions  <- point_estim_xgb(smearing=smearing,params=params,smp_X=X_smp_boot,
                                                                    smp_Y=B_sample$sim_plus_area,
                                                                    smp_weight= boot_weights,
                                                                    pop_X=X_pop_xgb,
                                                                    sub_domains=sub_domains,
                                                                    nrounds=nrounds,
                                                                    fwk=fwk,
                                                                    transform_outcome=transform_outcome,
                                                                    back_transform_outcome=back_transform_outcome,
                                                                    L=L,variance_y=NULL,transformation=transformation,
                                                                    gb = .xgb_gb_single(gb), smp_dom = B_sample[,fwk$domains])$predictions



                                    # benchmark predictions to the collapsed simulated sample in probability space
                                    # First calculate weighted mean of sample to benchmark, for each benchmark_level
                                    B_sample_bm <- data.frame(sample_bm = collapse::fmean(x=B_sample$sim_plus_area,g=B_sample[,benchmark_level],w=B_sample[,benchmark_weights]))
                                    B_sample_bm[,benchmark_level] <- rownames(B_sample_bm)

                                    # (benchmark-target perturbation is applied post-loop in the main process)

                                    #B_domains <- dplyr::left_join(B_domains,domains_pred[,c("domains","hat_bench","weight")],by="domains")
                                    #B_domains$mean_sim_plus_area <- collapse::fmean(B_domains$sim_plus_area,g=B_domains[,benchmark_level],w=B_domains$weight,TRA=1)
                                    #B_domains <- dplyr::left_join(B_domains,B_sample_bm,by=benchmark_level)

                                    bm_vec <- setNames(B_sample_bm$sample_bm, B_sample_bm[,benchmark_level])
                                    # Benchmark the PER-CELL-order replicate point (hat_pc) so each
                                    # benchmarked replicate matches sim_truth's order; Var_bench then
                                    # differences like-order quantities. sim_truth (per-cell) is unchanged.
                                    sim_bench <- add_benchmark(predictions$hat_pc,benchmark_level=benchmark_level,benchmark=bm_vec,fwk=fwk,
                                                               fixed=fixed,benchmark_type=benchmark_type,domains=predictions$domains,
                                                               boundary=bench_boundary)
                                    B_domains$sim_bench <- sim_bench[match(B_domains$domains, predictions$domains)]
                                  } # close additional benchmarking bootstrap code
                                } # close residual bootstrap code to produce B_domains_sim

                                # case resampling bootstrap
                                else if (bootstrap_type=="case") {
                                  # Resample of clusters with replacement
                                  #browser()
                                  boot_clusters <- sample(clusters, replace = TRUE)
                                  # Get all observations from sampled clusters
                                  boot_data <- do.call(rbind, lapply(boot_clusters, function(clust) {
                                    smp_data[smp_data[,fwk$domains] == clust, ]}))
                                  X_smp_boot <- boot_data[fwk$covariates]
                                  # Rescale weights within each domain so they sum to the domain sample size
                                  case_wts <- boot_data[,smp_weights]
                                  if (rescale_weights) {
                                    case_domain_sum_wts <- ave(case_wts, boot_data[,fwk$domains], FUN = sum)
                                    case_domain_n <- ave(case_wts, boot_data[,fwk$domains], FUN = length)
                                    case_wts <- case_wts * case_domain_n / case_domain_sum_wts
                                  }
                                  #Estimate model
                                  xgb_fit <- .xgb_gb_train(X = as.matrix(X_smp_boot),
                                                           y = transform_outcome(boot_data[,fwk$outcome])$y,
                                                           w = (case_wts/mean(case_wts)),
                                                           params = params, nrounds = nrounds,
                                                           gb = .xgb_gb_single(gb), dom = boot_data[,fwk$domains])
                                  # Obtain predictions
                                  B_sub$sim <-
                                    back_transform_outcome(.xgb_gb_predict(xgb_fit, X_pop_xgb)
                                    )
                                  B_domains <- .boot_domain_wmean(x=B_sub$sim,g=B_sub[,fwk$domains],w=B_sub[,fwk$pop_weights],what="sim (case bootstrap)")
                                  B_domains <- data.frame("domains" = names(B_domains),"sim" = B_domains)
                                  B_domains$sim_plus_area <- B_domains$sim
                                  # [ORDER] this branch already back-transforms per cell before
                                  # aggregating, so the two orderings coincide here
                                  B_domains$sim_plus_area_pc <- B_domains$sim
                                  B_domains$sim_bench <- NULL
                                  B_domains$sim_truth <- NULL
                                }


                                # Return a single-row data frame with list-columns
                                data.frame(
                                  B_results = I(list(B_domains$sim_plus_area)),      # I() prevents unlisting
                                  B_results_pc = I(list(B_domains$sim_plus_area_pc)),  # [ORDER]
                                  B_results_bench = I(list(B_domains$sim_bench)),
                                  B_results_truth = I(list(B_domains$sim_truth)),
                                  B_domains = I(list(B_domains$domains)),
                                  stringsAsFactors = FALSE)

                              } # close bootstrap loop

    close(pb)

    if (cpus>1) {
      parallel::stopCluster(cl)
    }

    # Extract and combine from list

    B_results <- do.call(rbind, B_results_list$B_results)
    B_results_pc <- do.call(rbind, B_results_list$B_results_pc)   # [ORDER]
    B_results_bench <- do.call(rbind, B_results_list$B_results_bench)
    B_results_truth <- do.call(rbind, B_results_list$B_results_truth)
    B_results_domains <-  B_results_list$B_domains[[1]]


    #browser()
    # This procedure resorts the data when using multiple cores, so we will undo the resorting
    original_domain_order <- unique(fwk$pop_domains_vec)
    row_reorder <- match(original_domain_order, B_results_domains)
    B_results <- B_results[,row_reorder]
    B_results_pc <- B_results_pc[,row_reorder]   # [ORDER]
    if (!is.null(benchmark)) {
      B_results_bench <- B_results_bench[,row_reorder]
      B_results_truth <- B_results_truth[,row_reorder]
    }
    B_results_domains <- B_results_domains[row_reorder]
    #tail(domains_pred)
    #tail(B_results_domains)

    # Post-loop benchmark-target perturbation (runs in main process — no parallel
    # scoping issues). For each state s and each bootstrap iteration j, adds the
    # pre-generated noise δ[j,s] to the benchmarked replicate of every ward in s.
    # This propagates survey-sampling uncertainty of the state direct estimate into
    # the benchmarked CIs. Equivalent to within-loop perturbation of B_sample_bm
    # under the linear approximation that the benchmark adjusts wards additively.
    B_results_bench_unperturbed <- NULL
    if (keep_replicates && !is.null(benchmark) && !is.null(B_results_bench)) B_results_bench_unperturbed <- B_results_bench
    if (!is.null(bm_perturbations) && !is.null(benchmark)) {
      # Save unperturbed per-ward Var_bench BEFORE adding noise / clipping, so it
      # is not censored by the [0,1] clip applied to perturbed replicates below.
      # Useful for ward-vs-ward comparisons where the state-level shift cancels.
      var_bench_unperturbed <- apply(B_results_bench - B_results_truth, 2, var)

      # Build ward → benchmark-group (state) lookup from B_sub (has both columns)
      grp_raw   <- collapse::ffirst(x = B_sub[[benchmark_level]], g = B_sub[[fwk$domains]])
      dom_to_grp <- setNames(as.character(grp_raw), names(grp_raw))
      grp_per_col <- dom_to_grp[as.character(B_results_domains)]  # one entry per column

      if (verbose) {
        var_before <- mean(apply(B_results_bench, 2, var), na.rm = TRUE)
        n_matched  <- sum(!is.na(grp_per_col) & grp_per_col %in% colnames(bm_perturbations))
        message(sprintf(
          "perturb_benchmark DIAG: %d/%d columns matched to a benchmark group; mean col-var BEFORE = %.6f",
          n_matched, ncol(B_results_bench), var_before
        ))
      }

      for (grp in unique(grp_per_col[!is.na(grp_per_col)])) {
        if (!grp %in% colnames(bm_perturbations)) next
        cols <- which(grp_per_col == grp)
        # Perturb the benchmark target on the model's transformed (unbounded) scale
        # and back-transform, so perturbed draws stay in range WITHOUT a clamp. The
        # rate-scale target SE (bm_perturbations) is mapped to a transformed-scale
        # increment via the transform's local derivative at the group mean (delta
        # method), preserving the intended benchmark-uncertainty magnitude. The
        # previous behaviour added the perturbation on the rate scale and hard-clamped
        # arcsin draws to [0, 1]; near the 0/1 boundary that clamp could CONTRACT
        # interval widths (occasionally below the unperturbed width), an artefact that
        # perturbing on the transformed scale removes. bm_perturbations[, grp] is
        # length-B and is broadcast across all cols.
        if (transformation == "no") {
          B_results_bench[, cols] <- B_results_bench[, cols] + bm_perturbations[, grp]
        } else {
          lo   <- 1e-9
          hi   <- if (transformation == "arcsin") 1 - 1e-9 else Inf
          # slope at the group's mean benchmarked rate, kept at least one target SE away from 0 and 1 (arcsin)
          dzdp <- .perturb_slope(mean(B_results_bench[, cols], na.rm = TRUE), as.numeric(bm_ht_se[grp]), transformation, transform_outcome)
          tb   <- transform_outcome(pmin(pmax(B_results_bench[, cols], lo), hi))$y
          tb   <- tb + bm_perturbations[, grp] * as.numeric(dzdp)
          B_results_bench[, cols] <- back_transform_outcome(tb)
        }
      }

      if (verbose) {
        var_after <- mean(apply(B_results_bench, 2, var), na.rm = TRUE)
        message(sprintf(
          "perturb_benchmark DIAG: mean col-var AFTER  = %.6f  (delta = %+.6f, expected approx %.6f)",
          var_after, var_after - var_before, mean(bm_ht_se^2)
        ))
      }
    } else {
      var_bench_unperturbed <- NULL
      if (verbose) message(sprintf(
        "perturb_benchmark DIAG: SKIPPED - bm_perturbations is %s, benchmark is %s",
        ifelse(is.null(bm_perturbations), "NULL", "set"),
        ifelse(is.null(benchmark), "NULL", "set")
      ))
    }

    ## clip: the replicates are clipped as the point estimate is, after their benchmark and any target
    ## perturbation, so the variance and interval describe the clipped estimator. The truth is not clipped.
    if (!is.null(area_clip)) {
      rep_n <- function(m) { n <- .clip_count(m, area_clip); c(values = sum(!is.na(m)), n) }
      clip_rep$estimate <- rep_n(B_results_pc)
      B_results_pc <- .clip_values(B_results_pc, area_clip)
      B_results <- .clip_values(B_results, area_clip)
      if (!is.null(benchmark)) {
        clip_rep$benchmarked <- rep_n(B_results_bench)
        B_results_bench <- .clip_values(B_results_bench, area_clip)
        B_results_bench_unperturbed <- .clip_values(B_results_bench_unperturbed, area_clip)
        if (!is.null(B_results_truth)) clip_rep[["truth (not clipped)"]] <- rep_n(B_results_truth)
      }
      domains_pred <- clip_domains_pred(domains_pred)
    }

    # Prepare results
    #_____________________________________________________________________________
    #results <- NULL
    results <- data.frame(domains = B_results_domains)
    results$Mean_boot <- NA
    results$Mean_boot_agg <- NA   # [ORDER]
    results$Lower_boot <- NA
    results$Upper_boot <- NA
    results$Var_boot <- NA
    results$Mean_boot_bench <- NA
    results$Lower_bench <- NA
    results$Upper_bench <- NA
    results$Lower_tr <- NA   # interval_scale = "transformed": unbenchmarked bounds
    results$Upper_tr <- NA

    if (!is.null(benchmark)) {
      results <- left_join (results, domains_pred[, c("hat","hat_pc","hat_bench","domains")],by="domains")
    } else {
      results <- left_join (results, domains_pred[, c("hat","hat_pc","domains")],by="domains")
    }

    colnames(results)[1] <- "Domain"
    #browser()

    for (l in 1:ncol(B_results)){

      # [ORDER] quantiles are taken from the per-cell replicate so the interval and the
      # reported point estimate (hat_pc) are on the same back-transform-then-aggregate
      # order. B_results (aggregate-then-back-transform) is retained for Mean_boot_agg.
      temp <- B_results_pc[,l]
      temp_agg <- B_results[,l]

      # if (transformation=="arcsin"){
      #   temp <- ifelse(temp>asin(1), asin(1), temp)
      #   temp <- ifelse(temp<asin(0), asin(0), temp)
      #   temp <- sin(temp)^2
      # }
      # if (transformation=="log"){
      #   temp <- exp(temp)
      # }
      results$Mean_boot[l] <- mean(temp)
      results$Mean_boot_agg[l] <- mean(temp_agg)   # [ORDER] old ordering, for reconciliation
      results$Lower_boot[l] <- quantile(temp, probs = (1-conf_level)/2)
      results$Upper_boot[l] <- quantile(temp, probs = 1-(1-conf_level)/2)
      results$Var_boot[l] <- var(temp)
      if (interval_scale == "transformed") {
        ci_tr <- .interval_transformed(est = results$hat_pc[l], rep_est = temp, fns = interval_fns, conf_level = conf_level)
        results$Lower_tr[l] <- ci_tr[["lower"]]
        results$Upper_tr[l] <- ci_tr[["upper"]]
      }
      if (!is.null(benchmark)) {
        resid <- B_results_bench[,l]-B_results_truth[,l]
        resid <- resid - mean(resid)
        # Report var(resid) after centering rather than mean(resid^2). The squared bias term
        # in mean(resid^2) is dominated by a structural offset between the simulated truth and
        # the benchmarked estimator (the truth aggregates raw model predictions plus residuals,
        # while the estimator applies a multiplicative benchmark adjustment), not by real
        # estimator bias. var(resid) gives a variance summary consistent with the CI quantiles below.
        results$Var_bench[l] <- var(resid)
        temp_bench <- B_results_bench[,l]
        results$Mean_boot_bench[l] <- mean(temp_bench)
        results$Lower_bench[l] <- results$hat_bench[l] + quantile(resid, probs = (1-conf_level)/2)
        results$Upper_bench[l] <- results$hat_bench[l] + quantile(resid, probs = 1-(1-conf_level)/2)
        if (interval_method == "basic" && interval_scale == "natural") {
          # basic bootstrap: the error is estimate - truth, so the truth lies in [estimate - q(1 - a/2), estimate - q(a/2)]
          results$Lower_bench[l] <- results$hat_bench[l] - quantile(resid, probs = 1-(1-conf_level)/2)
          results$Upper_bench[l] <- results$hat_bench[l] - quantile(resid, probs = (1-conf_level)/2)
        }
        if (interval_scale == "transformed") {
          # same construction (estimate +/- quantiles of the centred error), but on the transformation scale
          ci_tr <- .interval_transformed(est = results$hat_bench[l], rep_est = temp_bench, rep_truth = B_results_truth[,l],
                                         fns = interval_fns, conf_level = conf_level, method = interval_method)
          results$Lower_bench[l] <- ci_tr[["lower"]]
          results$Upper_bench[l] <- ci_tr[["upper"]]
        }
      } # Close benchmark
    } # close loop over areas

  } # close if bootstrap branch
  domains_pred <- clip_domains_pred(domains_pred)

  #browser()
  sub_domains_direct$outcome_t <- transform_outcome(sub_domains_direct$outcome)$y
  sub_domains_direct$hat <- NA
  in_pop <- sub_domains_direct[,sub_domains] %in% fwk$X_pop[,sub_domains]
  if (is.null(configs) || nrow(configs) == 1) {
  sub_domains_direct$hat[in_pop] <- back_transform_outcome(sub_domains_direct$outcome_t[in_pop] - xgb_model$resid_total)
  } else {
    ## configuration averaging: weighted average of the configurations' fitted sub-area values
    cfg_yhat <- matrix(vapply(cfg_fits, function(f) back_transform_outcome(sub_domains_direct$outcome_t[in_pop] - f$resid_total),
                              numeric(sum(in_pop))), nrow = sum(in_pop))
    sub_domains_direct$hat[in_pop] <- as.numeric(cfg_yhat %*% configs$weight)
  }

  #sub_domains_direct$hat <- back_transform_outcome(sub_domains_direct$outcome_t-xgb_model$resid_total)

  if (bootstrap==T && bootstrap_method == "simulation") {
    ## simulation-based uncertainty, see R/xgb_sim.R
    sp <- xgb_model$sub_predictions
    het <- if (is.null(variance_y)) rep(1, nrow(fwk$smp_data)) else fwk$smp_data[, variance_y]^-0.5
    w0 <- smp_weights_rescaled / mean(smp_weights_rescaled)
    w_train <- w0 * het / mean(w0 * het)
    dom_s <- as.character(sub_domains_direct$domains)
    w_dom <- fwk$smp_weights_vec * ave(rep(1, length(dom_s)), dom_s, FUN = length) / ave(fwk$smp_weights_vec, dom_s, FUN = sum)
    s2 <- if (is.null(ea_noise_var)) NULL else if (is.character(ea_noise_var)) as.numeric(fwk$smp_data[[ea_noise_var]]) else
      rep(as.numeric(ea_noise_var), nrow(fwk$smp_data))
    if (!is.null(s2) && (anyNA(s2) || any(s2 < 0))) stop("ea_noise_var must be non-negative, without NA.", call. = FALSE)
    ## the draws refresh the first booster only: bagging (n_bag > 1) applies to the point estimate, as in megb()
    bsts <- if (inherits(gb_fit, "povmap_gb")) gb_fit$models[1] else list(gb_fit)
    S <- .megb_with_seed(if (is.null(seed)) sample.int(.Machine$integer.max, 1L) else as.integer(seed) + 104729L,
      .xgb_sim_setup(bsts, params, nrounds, X_smp_xgb, transform_outcome(sub_domains_direct$outcome)$y, w_train, w_dom,
                     dom_s, sub_domains_direct[[sub_domains]], X_pop_xgb, sp[[fwk$domains]], sp[[fwk$sub_domains]],
                     as.numeric(sp[[fwk$pop_weights]]), as.numeric(sp$hat_t), transformation, sim_folds, s2,
                     if (is.null(psu)) NULL else fwk$smp_data[[psu]], domains_pred$domains, condition = sim_condition))
    sim <- .xgb_sim_draws(S, B, seed, cores = cpus)
    if (!is.null(area_clip)) {
      clip_rep$simulation <- c(values = sum(!is.na(sim$theta)), .clip_count(sim$theta, area_clip))
      sim$theta <- .clip_values(sim$theta, area_clip)
    }
    pt <- domains_pred[, "hat_pc"]
    al <- (1 - conf_level) / 2
    result <- list(
      ind = data.frame(Domain = domains_pred$domains, Mean = pt, Mean_agg = domains_pred[, "hat"]),
      var = data.frame(Domain = domains_pred$domains, Mean = rowMeans((sim$theta - pt)^2)),
      CI  = data.frame(Domain = domains_pred$domains,
                       Lower = apply(sim$theta, 1, stats::quantile, probs = al, names = FALSE),
                       Upper = apply(sim$theta, 1, stats::quantile, probs = 1 - al, names = FALSE)),
      yhat=data.frame(sub_domains_direct[,c(sub_domains,"hat")]),
      model = xgb_fit,
      smp_data =  smp_data,
      out_call = out_call,
      transformation = transformation,
      framework = fwk,
      bootstrap_method = "simulation",
      sim_diag = list(shift = data.frame(Domain = domains_pred$domains, Shift = rowMeans(sim$theta) - pt),
                      sigma_u2 = sim$sigma_u2, sigma_e2 = sim$sigma_e2, sigma_a2 = sim$sigma_a2, mu = sim$mu,
                      ea_term = !is.null(s2), folds = S$K, condition = S$condition)
    )
    if (sim_detail) result$sim_diag$detail <- .xgb_sim_detail(S)
    if (keep_replicates) result$replicates <- list(domains = as.character(domains_pred$domains), B = B,
                                                   transformation = transformation, estimate = sim$theta)
  } else if (bootstrap==T && bootstrap_method == "mdn") {
    ## the paper's residual bootstrap (Merfeld, Dang and Newhouse 2025), see .xgb_mdn_bootstrap()
    sp <- xgb_model$sub_predictions
    dw <- if (is.null(draw_weights)) fwk$smp_weights_vec else as.numeric(fwk$smp_data[[draw_weights]])
    if (anyNA(dw) || any(dw < 0) || sum(dw) <= 0)
      stop("draw_weights must be non-negative, without NA, with a positive sum.", call. = FALSE)
    adw <- NULL
    if (area_draw_weight == "mdn_legacy") {
      ## the paper's area weight: (sum of the area's EA design weights) x (the area's sampled households)
      hh <- as.numeric(fwk$smp_data[[draw_households]])
      if (anyNA(hh) || any(hh <= 0))
        stop("draw_households must be positive, without NA.", call. = FALSE)
      g <- as.character(sub_domains_direct$domains)
      adw <- as.numeric(ave(dw / hh, g, FUN = sum) * ave(hh, g, FUN = sum))
    }
    mdn <- .xgb_mdn_bootstrap(
      pop = data.frame(sub = sp[[fwk$sub_domains]], domain = sp[[fwk$domains]], w = as.numeric(sp[[fwk$pop_weights]]),
                       hat_t = as.numeric(sp$hat_t)),
      smp = local({ d <- data.frame(sub = sub_domains_direct[[sub_domains]], domain = sub_domains_direct$domains,
                                    y_t = transform_outcome(sub_domains_direct$outcome)$y, w = fwk$smp_weights_vec, dw = dw)
                    if (!is.null(adw)) d$adw <- adw
                    d }),
      transformation = transformation, B = B, conf_level = conf_level, weighted_draws = mdn_weighted_draws,
      domains_out = domains_pred$domains)
    tb <- mdn$table
    result <- list(
      ind = data.frame(Domain = domains_pred$domains, Mean = tb$Mean, Mean_agg = tb$Mean_agg),
      var = data.frame(Domain = domains_pred$domains, Mean = tb$Var),
      CI  = data.frame(Domain = domains_pred$domains, Lower = tb$Lower, Upper = tb$Upper),
      yhat=data.frame(sub_domains_direct[,c(sub_domains,"hat")]),
      model = xgb_fit,
      smp_data =  smp_data,
      out_call = out_call,
      transformation = transformation,
      framework = fwk,
      bootstrap_method = "mdn",
      mdn_pools = mdn$pools
    )
    if (keep_replicates) result$replicates <- list(domains = as.character(domains_pred$domains), B = B,
                                                   transformation = transformation, estimate = mdn$replicates)
  } else if (bootstrap==T) {
    # [ORDER] Mean is hat_pc (back-transform per cell, then aggregate), which is the
    # coherent order and matches what the benchmarked path has always used. hat
    # (aggregate on the transformed scale, then back-transform) is retained as
    # Mean_agg so results from earlier versions can be reconciled. With
    # transformation = "no" the two are identical.
    # The CI recentring uses hat_pc and Mean_boot, both per-cell, so point estimate
    # and interval are on the same order.
    result <- list(
      ind = data.frame(Domain = results$Domain, Mean = results$hat_pc,
                       Mean_agg = results$hat),
      var = data.frame(Domain = results$Domain, Mean = results$Var_boot),
      CI  = data.frame(Domain = results$Domain,
                       Lower = results$Lower_boot+results$hat_pc-results$Mean_boot,
                       Upper = results$Upper_boot+results$hat_pc-results$Mean_boot),
      yhat=data.frame(sub_domains_direct[,c(sub_domains,"hat")]),
      model = xgb_fit,
      smp_data =  smp_data,
      out_call = out_call,
      transformation = transformation,
      framework = fwk
    )


    if (boot_estimates==T)  {
      result$ind[,2] <- results["Mean_boot"]
      result$CI$Lower <- result$CI$Lower+results["Mean_boot"]-results["hat"]
      result$CI$Upper <- result$CI$Upper+results["Mean_boot"]-results["hat"]
    } # close use boot estimates
    colnames(result$var)[2]="Mean"
    colnames(result$ind)[2]="Mean"
    if (interval_scale == "transformed") {
      # unbenchmarked bounds built on the transformation scale (Lower_bench / Upper_bench were set in the loop)
      result$CI$Lower <- results$Lower_tr
      result$CI$Upper <- results$Upper_tr
    }
    if (keep_replicates) {
      with_domains <- function(m) { if (!is.null(m)) colnames(m) <- as.character(B_results_domains); m }
      has_bench <- !is.null(benchmark) && bootstrap_type == "residual"
      result$replicates <- list(
        domains = as.character(B_results_domains), B = B, transformation = transformation,
        estimate = with_domains(B_results_pc),
        benchmarked = if (has_bench) with_domains(B_results_bench) else NULL,
        benchmarked_unperturbed = if (has_bench) with_domains(B_results_bench_unperturbed) else NULL,
        truth = if (has_bench) with_domains(B_results_truth) else NULL,
        benchmark_perturbation = bm_perturbations)
    }
  } # close bootstrap==T
  else {
    # Bootstrap not selected
    result <- list(
      # [ORDER] see the bootstrap branch above: Mean is the per-cell order, Mean_agg
      # preserves the previous aggregate-then-back-transform value.
      ind = data.frame(Domain = domains_pred[,"domains"], Mean = domains_pred[,"hat_pc"],
                       Mean_agg = domains_pred[,"hat"]),
      yhat=data.frame(sub_domains_direct[,c(sub_domains,"hat")]),
      model = xgb_fit,
      smp_data =  smp_data,
      out_call = out_call,
      transformation = transformation,
      framework = fwk
    )
  } # close bootstrap not selected

  if (!is.null(benchmark)) {
    if (bootstrap==T) {
      result$ind$Mean_bench <- results$hat_bench
      result$CI$Lower_bench <- results$Lower_bench
      result$CI$Upper_bench <- results$Upper_bench
      if (boot_estimates==T) {
        result$ind$Mean_bench <- results$Mean_boot_bench
        result$CI$Lower_bench <- results$Lower_bench-results["hat_bench"]-results["Mean_boot_bench"]
        result$CI$Upper_bench <- results$Upper_bench-results["hat_bench"]-results["Mean_boot_bench"]
      }
      result$var$Var_bench <- results$Var_bench
      if (!is.null(result$var)) {
        colnames(result$var)[ncol(result$var)] <- "Var_bench"
      }
    } else {
      # Add benchmarked estimates even without bootstrap
      result$ind$Mean_bench <- domains_pred$hat_bench
    }
    # Per-ward Var_bench computed BEFORE benchmark-target perturbation/clipping.
    # Use this for ward-vs-ward comparisons (the additive state-level perturbation
    # cancels in within-state contrasts). Stored in its own slot rather than in
    # result$var so it does not break downstream CV/MSE machinery that expects
    # result$var and result$ind to have matching column counts.
    # NULL when perturb_benchmark=FALSE.
    if (bootstrap == TRUE && !is.null(var_bench_unperturbed)) {
      result$Var_bench_unperturbed <- data.frame(
        Domain = result$var$Domain,
        Var_bench_unperturbed = var_bench_unperturbed[
          match(result$var$Domain, B_results_domains)
        ]
      )
    } else {
      result$Var_bench_unperturbed <- NULL
    }
  } # close benchmark

  # Truncation — applied whenever bootstrap CIs exist
  if (bootstrap==T) {
    if (transformation=="arcsin" | (!is.null(list(...)$objective) && list(...)$objective=="reg:logistic")) {
      result$CI$Lower <- pmax(result$CI$Lower, 0)
      result$CI$Upper <- pmin(result$CI$Upper, 1)
      if (!is.null(benchmark)) {
        result$CI$Lower_bench <- pmax(result$CI$Lower_bench, 0)
        result$CI$Upper_bench <- pmin(result$CI$Upper_bench, 1)
      }
    }
    else if (transformation=="poisson" || transformation=="log" || (!is.null(list(...)$objective) && list(...)$objective=="reg:gamma" && bootstrap_type=="residual")) {
      result$CI$Lower <- pmax(result$CI$Lower, 0)
      if (!is.null(benchmark)) {
        result$CI$Lower_bench <- pmax(result$CI$Lower_bench, 0)
      }
    }
  }


  if (!is.null(configs)) {
    result$configs <- configs
    result$config_draws <- if (bootstrap == TRUE) {
      if (is.null(config_draws)) rep(1L, B) else config_draws
    } else NULL
    by_cfg <- data.frame(Domain = result$ind$Domain)
    for (k in seq_len(nrow(configs)))
      by_cfg[[paste0("Mean_config", k)]] <- cfg_hat_pc[match(as.character(result$ind$Domain), as.character(cfg_dom)), k]
    result$ind_by_config <- by_cfg
    result$models <- lapply(cfg_fits, function(f) .xgb_gb_first(f$model))
  }

  if (!is.null(pools_record)) result$pools <- pools_record

  ## engine settings (gbm_engine, n_bag, early_stopping_rounds), recorded only when they differ from
  ## the default single xgboost booster, so default results have the fields of earlier versions
  if (!.xgb_gb_plain(gb)) {
    result$gbm_engine <- gb$engine
    result$gb <- gb
    result$bag_models <- gb_fit$models
    result$bag_rounds <- gb_fit$rounds
  }

  ## clip: every reported point estimate and interval bound. The table counts the areas whose unclipped estimate
  ## was outside the range. bench_gap: how far clipping moved each benchmark group off its target.
  if (!is.null(area_clip)) {
    dom <- as.character(result$ind$Domain)
    raw_of <- function(cl) {
      if (!is.null(clip_raw[[cl]])) return(clip_raw[[cl]][match(dom, clip_raw$Domain)])
      result$ind[[cl]]
    }
    raw <- list()
    for (cl in intersect(c("Mean", "Mean_bench", "Mean_agg"), names(result$ind))) {
      raw[[cl]] <- raw_of(cl)
      result$ind[[cl]] <- .clip_values(result$ind[[cl]], area_clip)
    }
    for (cl in intersect(c("Lower", "Upper", "Lower_bench", "Upper_bench"), names(result$CI)))
      result$CI[[cl]] <- .clip_values(result$CI[[cl]], area_clip)
    ## configuration averaging: each configuration's estimate is clipped as the average is
    if (!is.null(result$ind_by_config))
      for (cl in grep("^Mean_config", names(result$ind_by_config), value = TRUE))
        result$ind_by_config[[cl]] <- .clip_values(result$ind_by_config[[cl]], area_clip)
    info <- list(setting = clip, bounds = area_clip, areas = .clip_table(raw[intersect(c("Mean", "Mean_bench"), names(raw))], area_clip))
    if (!is.null(raw$Mean_bench))
      info$bench_gap <- .clip_bench_gap(dom, raw$Mean_bench, result$ind$Mean_bench, fwk, benchmark_level)
    if (length(clip_rep)) {
      info$replicates <- data.frame(matrix = names(clip_rep), values = vapply(clip_rep, `[[`, 0, "values"),
                                    below = vapply(clip_rep, `[[`, 0, "below"), above = vapply(clip_rep, `[[`, 0, "above"),
                                    stringsAsFactors = FALSE)
      rownames(info$replicates) <- NULL
    }
    result$clip <- info
    .clip_message("xgb", info$areas, area_clip)
  }

  if (!is.null(benchmark) && !is.null(.bd_env)) {
    result$bench_boundary <- bench_boundary
    result$bench_boundary_targets <- .bd_env$boundary   # NULL when no target is exactly 0 or 1
  }

  class(result) <- c("xgb","povmap")
  return(result)

} # close xgb function



#' Scaling factor that removes the sampling component from the smearing variance
#'
#' The smearing estimator targets \code{E[g(z + eps)]}, which is the conditional
#' mean of the outcome, so it is not biased in itself. The bias arises because the
#' residual pool mixes true between-cell variation with SAMPLING error in the
#' sub-area direct estimates, and a convex inverse over-predicts when handed the
#' inflated variance. Subtracting the whole residual variance would remove the
#' legitimate part too and land back at \code{g(z)}, the back-transform of the
#' mean, which is the Jensen-wrong quantity smearing exists to avoid.
#'
#' Scaling the drawn residuals by
#' \code{lambda = sqrt(max(0, 1 - var_sampling / var_resid))} leaves only the true
#' component. This is transform-agnostic, so one code path serves arcsin, sqrt,
#' log and any future transformation; for \code{sqrt} it reduces exactly to
#' subtracting the sampling variance, since \code{E[(z + lambda e)^2] = z^2 +
#' lambda^2 var(e)}. It degrades safely: when sampling variance dominates,
#' lambda is 0 and the estimator falls back to \code{g(z)}.
#'
#' Returns 1 when \code{smearing = "naive"}, so the caller multiplies by a
#' no-op and the RNG stream is unchanged.
#' @keywords internal
.xgb_smearing_lambda <- function(resid, wt, var_y, y, transform_outcome,
                                 smearing = "naive") {
  if (!identical(smearing, "corrected")) return(1)
  if (is.null(var_y))
    stop("smearing = \"corrected\" requires variance_y. The correction removes the ",
         "sampling component of the residual variance, and that component cannot ",
         "be identified from the residuals alone.", call. = FALSE)
  # map the rate-scale sampling variance onto the transformed scale by the delta
  # method, with the finite difference kept inside the domain (arcsin is
  # undefined above 1, sqrt below 0)
  eps  <- 1e-6
  yhi  <- pmin(y + eps, 1)
  ylo  <- pmax(y - eps, 0)
  dzdy <- (transform_outcome(yhi)$y - transform_outcome(ylo)$y) / (yhi - ylo)
  var_samp_t  <- stats::weighted.mean(var_y * dzdy^2, w = wt, na.rm = TRUE)
  var_resid_t <- stats::weighted.mean(resid^2,        w = wt, na.rm = TRUE)
  if (!is.finite(var_resid_t) || var_resid_t <= 0) return(1)
  sqrt(max(0, 1 - var_samp_t / var_resid_t))
}

point_estim_xgb <- function(params, smp_X, smp_Y, smp_weight, pop_X, sub_domains,nrounds,fwk,transform_outcome,back_transform_outcome,L,variance_y,smearing="naive",transformation=NULL,
                            gb = .xgb_gb_spec(), smp_dom = NULL) {

  smp_Y_t <- transform_outcome(smp_Y)$y

  if (!is.null(variance_y)) {
    het_correction <- fwk$smp_data[,variance_y]^-0.5
  }
  else {
    het_correction <- rep(1,length(smp_weight))
  }

  # One xgboost booster with the defaults, as in earlier versions. gb (gbm_engine, n_bag,
  # early_stopping_rounds) can ask for LightGBM, bagging or cross-validated rounds, see .xgb_gb_train().
  xgb_fit <- .xgb_gb_train(X = as.matrix(smp_X), y = smp_Y_t,
                           w = smp_weight*het_correction/mean(smp_weight*het_correction),
                           params = params, nrounds = nrounds, gb = gb, dom = smp_dom)
  pop_hat_t <- .xgb_gb_predict(xgb_fit, pop_X)



  #Generate predictions at sub-area level in transformed space
  sub_pred_t <- data.frame(
    fwk$X_pop[,sub_domains],
    fwk$X_pop[,fwk$pop_weights],
    fwk$X_pop[,fwk$domains],
    pop_hat_t
  )
  if (!is.null(fwk$benchmark_level)) {
    sub_pred_t <- data.frame(
      fwk$X_pop[,sub_domains],
      fwk$X_pop[,fwk$pop_weights],
      fwk$X_pop[,fwk$domains],
      fwk$X_pop[,fwk$benchmark_level],
      pop_hat_t
    )
    colnames(sub_pred_t) <- c(fwk$sub_domains, fwk$pop_weights, fwk$domains, fwk$benchmark_level, "hat_t")
  } else {
    colnames(sub_pred_t) <- c(fwk$sub_domains, fwk$pop_weights, fwk$domains, "hat_t")
  }

  # calculate sub-area residuals
  sample <- inner_join(fwk$smp_data[,c(fwk$sub_domains,fwk$outcome,fwk$smp_weights,variance_y)],sub_pred_t,by=fwk$sub_domains)
  outcome_t <- paste0(fwk$outcome,"_t")
  sample[,outcome_t] <- transform_outcome(sample[,fwk$outcome])$y
  resid_total <- sample[,outcome_t]-sample$hat_t

  # rescale residuals if variance_y is provided
  #  if (!is.null(fwk$variance_y)) {
  #resid_total_rescaled <- resid_total/(sample[,fwk$variance_y]^0.5)
  #} else {
  #  resid_total_rescaled <- resid_total
  #  }

  wt_sub_domains <- sample[,fwk$smp_weights]
  sample_domains <- data.frame(direct=collapse::fmean(sample[,outcome_t],g=sample[,fwk$domains],w=wt_sub_domains),
                               hat=collapse::fmean(sample$hat_t,g=sample[,fwk$domains],w=wt_sub_domains),
                               wts= collapse::fsum(wt_sub_domains,g=sample[,fwk$domains]),
                               resid_domains=collapse::fmean(resid_total,g=sample[,fwk$domains],w=wt_sub_domains))

  sample_domains <- data.frame(sample_domains,rownames(sample_domains))
  colnames(sample_domains)[ncol(sample_domains)] <- fwk$domains
  sample <- left_join(sample,sample_domains,by=fwk$domains)

  resid_domains <- sample_domains$resid_domains
  resid_sub_domains <- resid_total -sample$resid_domains

  ## ---- centring the pools the point estimate draws from ------------------------
  ## The sub-area pool is centred within domain by the survey weight it is drawn
  ## with, so sum(resid_sub_domains * w) == 0 by construction. The area pool is
  ## not: its expectation under its draw probability (the summed domain weight) is
  ## the overall weighted mean residual, which an xgboost fit does not force to
  ## zero. Drawn uncentred, it shifts every domain by that mean and the shift does
  ## not fall with L. Centre it here, on its own draw probability, for the point
  ## path. The uncentred pool is still returned as resid_domains, so the bootstrap
  ## is unchanged and remains governed by center_residuals.
  resid_domains_point <- resid_domains -
    stats::weighted.mean(resid_domains, w = sample_domains$wts)

  ## ---- smearing variance correction ------------------------------------------
  ## The smearing estimator targets E[g(z + eps)], which IS the conditional mean of
  ## the outcome, so it is not biased in itself. The problem is that the residual
  ## pool is contaminated with SAMPLING error -- a sub-area direct estimate rests on
  ## a handful of households -- so the variance being smeared over is inflated, and
  ## a convex inverse (z^2 for sqrt, sin(z)^2 near zero for arcsin) over-predicts.
  ##
  ## Subtracting the whole residual variance would remove the legitimate part too
  ## and land back at g(z), the Jensen-wrong back-transform-of-the-mean. Instead
  ## SCALE the drawn residuals by lambda so the smeared variance carries only the
  ## true between-cell component:
  ##     lambda = sqrt(max(0, 1 - var_sampling / var_resid))
  ## This is transform-agnostic -- one path for arcsin, sqrt, log, Freeman-Tukey --
  ## and for sqrt it reduces exactly to subtracting the sampling variance, since
  ## E[(z + lambda e)^2] = z^2 + lambda^2 var(e). It degrades safely: when sampling
  ## variance dominates, lambda -> 0 and the estimator falls back to g(z).
  ##
  ## lambda multiplies the drawn residual WITHOUT changing the sample() call, so
  ## the RNG stream is untouched and smearing = "naive" stays bit-identical to
  ## previous behaviour.
  lam_sub <- .xgb_smearing_lambda(resid = resid_sub_domains,
                                  wt = wt_sub_domains,
                                  var_y = if (is.null(variance_y)) NULL else sample[, variance_y],
                                  y = sample[, fwk$outcome],
                                  transform_outcome = transform_outcome,
                                  smearing = smearing)

  #resid_domains_rescaled <- sample_domains$resid_domains_rescaled
  #resid_sub_domains_rescaled <- resid_total_rescaled - sample$resid_domains_rescaled

  mean_sim    <- 0   # aggregate-then-back-transform (non-benchmarked point order)
  mean_sim_pc <- 0   # per-cell-then-aggregate (benchmarked point order; matches sim_truth)

  ## ---- untransformed outcome: no draw -------------------------------------------
  ## With transformation = "no" the back-transform is the identity, so the draw
  ## loop averages hat + e_sub + e_area over L draws. With both pools centred that
  ## converges to the deterministic aggregate of hat itself, and at any finite L
  ## it only adds Monte Carlo noise. Return the deterministic aggregate directly.
  ## The draw is kept, centred, only where the back-transform is nonlinear and
  ## E[g(z + e)] differs from g(z).
  if (identical(transformation, "no")) {
    det <- collapse::fmean(x=as.numeric(sub_pred_t$hat_t),g=sub_pred_t[,fwk$domains],w=sub_pred_t[,fwk$pop_weights])
    MC_results <- data.frame(domains = names(det), hat = as.numeric(det), hat_pc = as.numeric(det))
    return(list(predictions=MC_results,sub_predictions = sub_pred_t, model=xgb_fit,resid_sub_domains=resid_sub_domains,
                resid_domains=resid_domains, resid_domains_point=resid_domains_point,
                resid_total=resid_total,wt_sub_domains=wt_sub_domains,
                wt_domains=sample_domains$wts,domains=rownames(sample_domains)))
  }

  for (l in 1:L) {
    sub_pred_t$sim_t <- as.numeric(sub_pred_t$hat_t) + lam_sub * resid_sub_domains[sample(1:length(resid_sub_domains),
                                                                                nrow(sub_pred_t), prob=sample[,fwk$smp_weights],
                                                                                replace = TRUE)]
    B_domains <- collapse::fmean(x=sub_pred_t$sim_t,g=sub_pred_t[,fwk$domains],w=sub_pred_t[,fwk$pop_weights])
    B_domains <- data.frame("domains" = names(B_domains),"sim_t" = B_domains)
    B_domains <-data.frame(B_domains,wts=collapse::fsum(x=sub_pred_t[,fwk$pop_weights],g=sub_pred_t[,fwk$domains]))
    area_draws <- data.frame(domains=B_domains$domains,area_draw=resid_domains_point[sample(1:length(resid_domains_point),
                                                                                      nrow(B_domains), prob=sample_domains$wts,
                                                                                      replace = TRUE)])

    B_domains <- left_join(B_domains,area_draws,by="domains")

    # Aggregate-then-back-transform: the NON-benchmarked point order (unchanged).
    B_domains$sim_t_plus_area <- B_domains$sim_t +B_domains$area_draw
    B_domains$sim_plus_area <- back_transform_outcome(B_domains$sim_t_plus_area)
    mean_sim <- (mean_sim*(l-1)+B_domains$sim_plus_area)/l

    # Per-cell-then-aggregate: the BENCHMARKED point order, constructed exactly as
    # sim_truth in the bootstrap -- broadcast each area's draw to its cells, add on
    # the transformed scale, back-transform EACH CELL, then population-weight
    # aggregate. No extra RNG is drawn here, so the aggregate path (mean_sim) and
    # the whole RNG stream stay byte-for-byte unchanged.
    sub_area_draw <- area_draws$area_draw[match(sub_pred_t[,fwk$domains], area_draws$domains)]
    sim_pa_cell   <- back_transform_outcome(sub_pred_t$sim_t + sub_area_draw)
    pc <- collapse::fmean(x=sim_pa_cell,g=sub_pred_t[,fwk$domains],w=sub_pred_t[,fwk$pop_weights])
    mean_sim_pc <- (mean_sim_pc*(l-1) + as.numeric(pc[as.character(B_domains$domains)]))/l
  } # end back-transformation loop to calculate mean of simulations through back-transformation

  # generate point estimates
  MC_results <-  data.frame(B_domains["domains"],
                            hat=mean_sim,
                            hat_pc=mean_sim_pc)
  sub_pred_t$sim_t <- NULL


  return(list(predictions=MC_results,sub_predictions = sub_pred_t, model=xgb_fit,resid_sub_domains=resid_sub_domains,
              resid_domains=resid_domains, resid_domains_point=resid_domains_point,
              resid_total=resid_total,wt_sub_domains=wt_sub_domains,
              wt_domains=sample_domains$wts,domains=rownames(sample_domains)))
}




# `domains` labels x. benchmark_xgb_level() matches estimates to domains by these
# labels; without them it assumes x is in unique(pop_data[[domains]]) order, which
# does not hold on a bootstrap worker whose collapse `sort` option differs.
add_benchmark <- function(x, benchmark_level,fwk,fixed,benchmark,benchmark_type,domains=NULL,
                          .cache = NULL, boundary = "agresti_coull") {
  point_estim <- NULL
  point_estim$ind <- if (is.null(domains)) data.frame(Mean = x) else
                       data.frame(Domain = as.character(domains), Mean = x)

  if (is.null(benchmark_level)) {
    point_estim$ind <- benchmark_ebp_national(
      point_estim = point_estim,
      framework = fwk,
      fixed = fixed,
      benchmark = benchmark,
      benchmark_type = benchmark_type)
  } else {
    point_estim$ind <- benchmark_xgb_level(
      point_estim = point_estim,
      framework = fwk,
      fixed = fixed,
      benchmark = benchmark,
      benchmark_type = benchmark_type,
      benchmark_level = benchmark_level,
      .cache = .cache,
      boundary = boundary)
  }
  bench <- point_estim$ind$Mean_bench
  return(bench)
}