#' Mixed Effects Gradient Boosting for domain-level averages
#'
#' The function \code{megb} combines gradient boosting with linear mixed models
#' (via an EM algorithm) to estimate domain-level averages for small area
#' estimation. It wraps the \code{megb} function from the \pkg{MEGB} package,
#' returning a \code{povmap} object compatible with \code{write.excel},
#' \code{estimators}, and \code{map_plot}.
#'
#' Unlike \code{\link{xgb}}, MEGB operates directly at the unit level and
#' models area-level random effects explicitly through a linear mixed model.
#' No sub-domain identifier is required: the EM algorithm handles the
#' sample-to-population matching internally.
#'
#' Settings of the country work. The Ethiopia, Malawi, Nigeria and DRC runs use
#' \code{boot_area_var = "centred"} and \code{bench_target = "truth"} with
#' \code{benchmark_target_se}, the defaults since 9 Dec 2026. \code{"truth"}
#' counts the sampling error of the target once, through \code{benchmark_target_se}, and
#' gives no group error when the target is known exactly (a standard error of zero, with
#' \code{allow_zero_benchmark_se = TRUE}). A benchmarked call with \code{mse = TRUE} must
#' therefore supply \code{benchmark_target_se}, or set \code{bench_target = "fixed"}.
#'
#' @param fixed a two-sided linear formula describing the model. The dependent
#'   variable is on the left of \code{~} and the predictors on the right,
#'   separated by \code{+}. The domain identifier named in \code{domains} may
#'   appear in the formula (it is automatically excluded from the GB predictor
#'   matrix and used only as the LMM grouping variable).
#' @param smp_data a data frame containing all variables in \code{fixed} plus
#'   the domain identifier.
#' @param smp_weights character string naming the survey-weight variable in
#'   \code{smp_data}. Rescaled within each domain to average 1, the weights
#'   weight the booster's training rows, the linear mixed model fits, and the
#'   bootstrap's leaf refresh and residual draws. Defaults to \code{NULL}.
#' @param pop_data a data frame containing the domain identifier and all
#'   predictor variables from \code{fixed}.
#' @param pop_weights character string naming a population-count or expansion-
#'   weight variable in \code{pop_data}. When supplied, domain means are
#'   computed as weighted averages of unit-level predictions. Defaults to
#'   \code{NULL} (simple mean).
#' @param domains character string naming the domain variable in both
#'   \code{smp_data} and \code{pop_data}.
#' @param transformation transformation applied to the dependent variable before
#'   fitting. One of \code{"no"} (default), \code{"log"}, \code{"log.shift"},
#'   \code{"arcsin"}, \code{"logistic"}, or \code{"poisson"}. Unit-level
#'   population predictions are back-transformed before domain aggregation.
#' @param mse logical. If \code{TRUE} (default), runs the parametric bootstrap
#'   to quantify uncertainty. The form of the resulting summary is controlled
#'   by \code{mse_type} and \code{ci_type}.
#'   The EM loop runs until the stopping rule set by \code{em_stop} and
#'   \code{em_tol} is met, or for at most \code{em_maxit} iterations. If
#'   \eqn{\sigma_u} collapses toward zero, that typically reflects
#'   identifiability between area-level covariates (which are constant
#'   within an area, and so collinear with the area indicator) and the
#'   area random effect, rather than a failure of EM. Diagnose by
#'   comparing specifications with and without the area-level covariates
#'   and by leave-areas-out cross-validation, rather than by truncating
#'   the EM loop.
#' @param bench_target one of \code{"truth"} (default) or \code{"fixed"}.
#'   Controls how the benchmark target is treated *inside the bootstrap*. It matters only with a
#'   \code{benchmark} and \code{mse = TRUE}. Until 9 Dec 2026 the default was \code{"fixed"}, and a third
#'   option, \code{"random"}, recomputed the target from each replicate's resampled survey, which made the
#'   benchmarked intervals too narrow. It was removed.
#'   \describe{
#'     \item{\code{"fixed"}}{rakes every replicate to the observed (province/level)
#'       target, so the benchmarked MSE/CI is the spread of the estimate around the
#'       realised truth at the observed target. The benchmark group error of a replicate is the
#'       observed target minus the simulated group truth, whose spread is that of the simulated truth,
#'       not the sampling error of the target. \code{perturb_benchmark = TRUE} uses this setting
#'       when \code{bench_target} is not given.}
#'     \item{\code{"truth"}}{rakes replicate b to \eqn{T^*_{g,b} = \tau_{g,b} + \epsilon_{g,b}},
#'       where \eqn{\tau_{g,b}} is the simulated truth of benchmark group g in that
#'       replicate, aggregated from the domain truths with the population totals the
#'       benchmark aggregates the estimate with, and \eqn{\epsilon_{g,b} \sim N(0, SE_g^2)}
#'       is the error of the observed target, with \eqn{SE_g} from \code{benchmark_target_se}.
#'       The provincial error of the benchmarked estimate is then \eqn{\epsilon_{g,b}}
#'       alone: the sampling error of the target is counted once, and the spread
#'       of the simulated provincial truth is not added to it. The \eqn{B \times G}{B x G}
#'       draws come once from \code{seed} on a stream of their own (the same stream and
#'       draws as \code{perturb_benchmark}), the target is clamped like the perturbed
#'       replicates (lower bound 1e-9 for arcsin, log and poisson, upper bound 1 - 1e-9
#'       for arcsin), and the point estimate is unchanged, raked to the observed
#'       \code{benchmark}. With \eqn{SE_g = 0} the provincial error is zero. Needs
#'       \code{benchmark}, \code{benchmark_level}, \code{pop_weights}, \code{mse = TRUE}
#'       and \code{benchmark_target_se}, and excludes \code{perturb_benchmark}.
#'       Works with every \code{bootstrap_refit}. The result then holds
#'       \code{bench_target = "truth"} and \code{benchmark_target_draws}.}
#'   }
#' @param bench_target_dist the distribution of the target error under \code{bench_target = "truth"},
#'   \code{"beta"} (default since 23 Dec 2026) or \code{"normal"}. With \code{"normal"} a replicate's target can fall at or
#'   below 0, or at or above 1. Under \code{benchmark_type = "logit_raking"} such a target is replaced by
#'   \eqn{(n p + 2) / (n + 4)}, where p is the target moved to 0 or 1 and n the effective number of sample
#'   rows of the benchmark group. That can be far from the target, for example when the outcome is a poverty
#'   gap with a small mean. \code{"beta"} draws the target from a beta distribution whose mean is the simulated
#'   truth of the group and whose standard deviation is \eqn{SE_g}, so every target lies strictly
#'   between 0 and 1 and the replacement never applies in the bootstrap. It assumes only that the outcome lies in
#'   [0, 1], not that it is binary. Where it does not apply, because the outcome or a benchmark target has values
#'   outside [0, 1] or the bootstrap draws no targets, the default falls back to \code{"normal"}, and an explicit
#'   \code{"beta"} stops. It uses the same random numbers as
#'   \code{"normal"}, and away from the bounds the two give nearly the same targets. Where \eqn{SE_g} exceeds
#'   about the distance from the truth to the nearer bound, the standard deviation is reduced to about that
#'   distance. A simulated truth outside (0, 1) is first moved to 1e-6 or 1 - 1e-6. The point estimate does
#'   not depend on this argument. With \code{"beta"} the result also holds \code{bench_target_dist},
#'   \code{benchmark_target_draws} holds the errors used (target minus truth), and \code{bench_target_check} is a
#'   table with, per benchmark group, the mean truth and target, the root mean square of the error, the share of
#'   replicates whose normal target is at or outside a bound, the share with a reduced standard deviation
#'   (\code{se_reduced}) and the share with a truth outside (0, 1) (\code{truth_outside}).
#' @param em_maxit the maximum number of EM iterations of the point fit (and of each
#'   replicate fit of \code{bootstrap_refit = "full"}). Default 100 (25 until 11 Dec 2026). In a
#'   census-based simulation for Mexico with enumeration areas as units, a cap of 25 ended 11 to 21 of
#'   100 fits per round, and with 100 every fit stopped by its own rule within 36 iterations. The EM stops earlier
#'   when the log-likelihood change falls below \code{em_tol}. A resampled
#'   cross-validation inside each iteration makes the log-likelihood jitter, so with
#'   boosting the rule is often not met and the fit runs to \code{em_maxit}; check the
#'   \eqn{\sigma_b^2} trajectory (\code{megb_model$iterations_used}) before relying on it.
#' @param em_tol the EM stopping tolerance on the change of the log-likelihood.
#'   \code{NULL} (the default) uses the default of the installed fastmegb package
#'   (\code{fastmegb::megb_control()$em_tol}) with the lightgbm and xgboost engines, and
#'   \code{1e-04} on the relative change elsewhere (the catboost
#'   engine and the EM of the leaves_only bootstrap). Newer fastmegb versions
#'   compare the change per observation, \eqn{|\ell_k - \ell_{k-1}| / n}, with a
#'   default of \code{1e-05}. From fastmegb's 9 Dec 2026 version, the change compares the
#'   mean log-likelihood of two windows of \code{patience} (5) iterations, because the
#'   log-likelihood moves around a level rather than settling. Earlier versions compare the relative change
#'   \eqn{|(\ell_k - \ell_{k-1}) / \ell_{k-1}|}. A number is passed on as it is,
#'   so its meaning depends on the installed fastmegb version.
#' @param em_stop when the EM stops, besides \code{em_maxit}. \code{"plateau"} (the
#'   default) stops once the log-likelihood has set no new maximum for 5 iterations, or
#'   when \code{em_tol} is met. \code{"tolerance"} stops only on \code{em_tol}. The EM
#'   often cycles without converging, and then only \code{"plateau"} stops it early.
#'   The model is fitted by the fastmegb package (see \code{fastmegb::megb_control}).
#' @param em_combine which EM iterates give the predictions. \code{"average"} (the
#'   default) averages the last 5 iterates, \code{"last"} uses the final iterate and
#'   \code{"best"} the iterate with the highest log-likelihood. The leaves_only
#'   bootstrap builds on the fold models of the last iterate kept.
#' @param tune logical. If \code{TRUE}, the xgboost parameters are first chosen
#'   by \code{fastmegb::megb_tune()}. It holds out folds of whole domains, refits the
#'   whole model without them, predicts them as unsampled domains and scores the
#'   predicted domain means against their direct means, over a grid of tree depth and
#'   \code{min_child_weight}. The parameters in \code{gradient_params} (or fastmegb's
#'   defaults) are the reference, and the default rule keeps them unless another
#'   setting is better by more than one standard error. The point fit, and every
#'   replicate of the bootstrap, then use the chosen parameters. Tuning is not
#'   repeated in the bootstrap, so the MSE does not include the uncertainty of the
#'   choice. When two configurations score within about one standard error, a small
#'   change in the EM settings, such as \code{em_tol}, can change the choice. It costs
#'   about 107 extra fits with the default grid and search (225 before fastmegb's 16 Dec 2026
#'   version), run in parallel on
#'   \code{tune_cores} cores. The lightgbm and xgboost engines only, and it needs a fastmegb version
#'   with \code{megb_tune()}. Otherwise it is skipped with a message. If tuning fails,
#'   for example when memory runs out, \code{megb()} stops with an error, so that a fit
#'   is never left untuned without notice. \code{options(megb.tune_failure = "warn")}
#'   warns instead and keeps the reference parameters, and \code{megb_model$tune} is then
#'   \code{list(failed = TRUE, error = )}. The choice is returned in \code{megb_model$tune}. When not supplied, the default is taken from
#'   \code{getOption("megb.tune", TRUE)}.
#' @param tune_grid the grid for \code{fastmegb::megb_tune()}. \code{NULL} (default)
#'   uses \code{fastmegb::megb_tune_grid()}. From fastmegb's 11 Dec 2026 version it tries tree
#'   depths 1, 2, 3, 4 and 6 and minimum leaf weights 1, 10, 30, 50 and 100 (25 configurations),
#'   and from its 12 Dec 2026 version depths 1, 2, 3, 4, 6 and 8 and weights 1, 10, 30, 50, 100 and 300
#'   (36 configurations). Until 16 Dec 2026 these were searched by successive halving: every
#'   configuration scored on the first split of domains, and the reference and the 8 best on the
#'   second. From fastmegb's 16 Dec 2026 version the default search halves over the outer folds:
#'   every configuration on one fold, then the reference and the best 18 on a second fold, the best 8
#'   on the rest of the first split and the best 4 on the second split. In simulations it chose
#'   settings as accurate as halving at about half the cost.
#'   \code{options(fastmegb.tune_search = "halving")} restores the earlier search.
#'   Earlier versions tried depths 2, 3, 4 and 6 and weights 1, 10 and 30. The tuning table in
#'   \code{megb_model$tune} then also reports, in \code{rounds_capped}, the share of fits in which
#'   the boosting used all \code{nrounds} rounds without stopping early.
#' @param tune_cores number of cores for tuning. \code{NULL} (default) uses
#'   \code{getOption("fastmegb.tune_cores")} and otherwise up to 8 cores, one fewer
#'   than the machine has. The result does not depend on it.
#' @param n_bag number of runs of the EM whose predictions are averaged (bagging over the
#'   random cross-validation folds, fastmegb \code{megb_control(n_bag = )}). Defaults to
#'   \code{getOption("megb.n_bag", 5L)}. Each run draws its own folds, so the point estimates
#'   depend much less on the seed. A single fit's area estimates moved by about 0.4 to 0.7
#'   points between seeds in census simulations for Mexico and Brazil, and averaging 3 runs cut
#'   that by about 40 percent. Tuning uses one run, and the chosen settings serve every run.
#'   The point fit takes about \code{n_bag} times as long, which with tuning on is a few percent
#'   of the total. The bootstrap is built on the first run only, to keep its time unchanged.
#'   The \code{"leaves_only"} bootstrap refreshes the first run's trees, and the full refit fits
#'   one run per replicate. Its MSE is therefore that of a single run, which approximates the MSE
#'   of the averaged estimate and likely overstates it slightly, since averaging lowers the
#'   variance. \code{n_bag = 1} gives the results of earlier versions exactly. Needs fastmegb
#'   from 15 Dec 2026 when above 1. xgboost only.
#' @param tune_bags which tuned settings the \code{n_bag} runs of the EM use. \code{"chosen"} (default,
#'   \code{getOption("megb.tune_bags", "chosen")}) fits every run with the setting the tuner chose,
#'   as before. \code{"finalists"} (opt-in, from 20 Dec 2026) gives the runs the tuner's finalists,
#'   the settings scored on every outer fold of every split (with the default search the reference
#'   and the 4 best on the first split), ordered with the chosen setting first and the others by
#'   their cross-validation score. Run 1 gets the first, run 2 the second, and so on, starting
#'   again from the chosen setting when there are fewer finalists than runs. The estimate then
#'   averages over the finalists with equal weight, so it depends less on which setting the tuning
#'   folds happen to favour. The bootstrap uses the runs' settings as set by \code{bag_bootstrap}
#'   (by default \code{"all"}).
#'   Each run's setting is
#'   recorded in \code{megb_model$tune$bags}. Needs \code{tune = TRUE} (otherwise every run uses
#'   \code{gradient_params}, with a message), a fastmegb with \code{megb_tune_bags()}, and
#'   \code{uncertainty = "bootstrap"}.
#' @param bag_bootstrap how the bootstrap replicates use the \code{n_bag} runs of the EM. Each run
#'   draws its own cross-validation folds (and with \code{tune_bags = "finalists"} has its own
#'   setting), and the point estimate averages the runs. \code{"first"} refreshes the first run's
#'   trees only in every replicate, as before. \code{"rotate"} gives replicate \code{b} the run
#'   \code{((b - 1) mod n_bag) + 1}: the \code{"leaves_only"} bootstrap refreshes that run's trees
#'   only, and the full refit fits that run's setting only. Each replicate costs what it costs with \code{"first"}, but the one-time setup covers every run, and
#'   the replicates spread evenly over the runs, so the MSE averages over their folds (and
#'   settings) instead of resting on one run's folds. Each replicate is still a single-run
#'   estimate, so the MSE is that of one run and likely overstates the MSE of the average slightly.
#'   \code{"all"} refreshes (or refits) every run in every replicate and averages them as the point
#'   estimate does, so the MSE is that of the estimator. On a census of 1 million rows (B = 20, fastmegb with megb_leaf_aggregate()) a whole run took 434 s with
#'   \code{"first"}, 451 s with \code{"rotate"} and 459 s with \code{"all"}. \code{NULL} (default, \code{getOption("megb.bag_bootstrap")}) means \code{"all"} (from
#'   21 Dec 2026, David; \code{"first"} gives the earlier results). With
#'   \code{tune_bags = "chosen"} the full refit draws new folds in every replicate already, so there
#'   only \code{"all"} changes it (\code{n_bag} runs per replicate).
#' @param uncertainty one of \code{"bootstrap"} (default) or \code{"simulation"} (opt-in, from
#'   17 Dec 2026). \code{"bootstrap"} is the parametric bootstrap set by \code{bootstrap_refit}
#'   and \code{boot_truth}. \code{"simulation"} draws the area means themselves, given the
#'   sample, with the parameters drawn too. Each of \code{B} replications (200 when \code{B} is
#'   not given) draws the fixed part by resampling the sample's PSUs with replacement within
#'   each area and refitting the leaves of every tree on that resample, with the trees fixed.
#'   It then estimates the variance components on a resample of whole sampled areas, draws
#'   each sampled area's effect given the sample and each unsampled area's from
#'   \eqn{N(0, \sigma_u^2)}, and, with \code{boot_truth = "ea"}, draws an error for every census
#'   EA as the J3 bootstrap does (a sampled EA given its own residual). With \code{mse_type = "mse"}
#'   (default) \code{var} is the MSE, the mean squared deviation of the draws from the point
#'   estimate. With \code{"var"} it is the variance of the draws, which leaves out the shift of their
#'   mean from the point estimate. The interval is the draws' percentile interval
#'   (\code{ci_type = "percentile"}, default) or the normal interval (\code{"normal"}). Point
#'   estimates are unchanged. The draws, the drawn variance
#'   components and the shift of the draws' mean from the point estimate are in
#'   \code{boot_diag$simulation}. Needs \code{transformation = "no"} and the lightgbm or
#'   xgboost engine. The benchmarked draws use the point
#'   estimate's target, and \code{perturb_benchmark} is not available.
#' @param psu optional name of a column of \code{smp_data} with PSU ids, for
#'   \code{uncertainty = "simulation"}. Rows of one area with the same id are resampled
#'   together. Without it, every sample row is its own PSU, as for an EA-level model.
#' @param clip clipping of the area estimates to the valid range of the mean of the outcome.
#'   \code{"auto"} (the default) takes the range from the outcome \eqn{y} of the estimation
#'   sample: \eqn{[0, 1]} when every \eqn{y} lies in \eqn{[0, 1]} (a 0/1 indicator, a share, a
#'   headcount or FGT rate, a Gini), \eqn{[0, \infty)} when every \eqn{y} is at least 0 (an
#'   income, a Theil index), and no clipping otherwise. \code{TRUE} clips to \eqn{[0, 1]},
#'   \code{FALSE} does not clip, and a vector \code{c(lower, upper)} clips to those bounds
#'   (\code{-Inf} and \code{Inf} allowed). The population mean of values in a range lies in that
#'   range, so moving an estimate outside it to the nearest bound never moves it away from the
#'   true area mean. The bounds are those of the outcome's support, not its sample minimum and
#'   maximum, which the population can pass. A non-negative outcome that happens to lie in
#'   \eqn{[0, 1]} (for example an income scaled to that range) is then clipped at 1 too, and
#'   \code{clip = c(0, Inf)} or \code{clip = FALSE} overrides that. Clipping is applied on the original scale, after the
#'   back-transformation and after benchmarking (the benchmark acts on the unclipped estimates),
#'   to \code{Mean}, \code{Mean_bench} and the bounds of the intervals. Each bootstrap replicate
#'   (and each draw of \code{uncertainty = "simulation"}) is clipped the same way, after its own
#'   benchmark and any benchmark-target perturbation, so the reported MSE, variance and interval
#'   describe the clipped estimator. The bootstrap truth is not clipped. The number of areas
#'   clipped per estimate and bound is returned in \code{clip$areas}, the number of clipped
#'   replicate values in \code{clip$replicates}, and a message reports any clipping. Clipping
#'   after benchmarking can move the benchmarked estimates of a benchmark group slightly off
#'   its target. That gap, the population-weighted mean of the group's benchmarked estimates
#'   after clipping minus the one before, is returned in \code{clip$bench_gap}. With
#'   \code{clip = FALSE} the output is that of povmap 1.0.8.9034. Until 1.0.8.9034 this
#'   argument clipped the unit predictions, which is now \code{clip_units}. For one release,
#'   passing \code{clip = TRUE} or bounds gives a warning that says so.
#' @param clip_units bounds for the back-transformed unit predictions, applied before they are
#'   aggregated to domain means. \code{FALSE} (the default) does not clip. \code{TRUE} clips to
#'   [0, 1], for a rate or a poverty indicator modelled with \code{transformation = "no"}, and a
#'   vector \code{c(lower, upper)} clips to those bounds. Without clipping, the booster and the area
#'   effect can predict a unit rate below 0 or above 1. The same bounds apply to the unit
#'   predictions of every bootstrap replicate and to the replicate's simulated unit truth, so the
#'   estimate and its truth are on the same footing. Clipping the units turns off the leaf-level
#'   aggregation of the \code{"leaves_only"} bootstrap
#'   (\code{povmap.leaves_only.leaf_aggregate}), which needs a linear back-transformation, so
#'   that bootstrap predicts every population row in each replicate. The arcsin and logistic
#'   transformations keep their predictions in [0, 1] by themselves. The number of clipped unit predictions of the
#'   point estimate is returned in \code{n_clipped}, and the bounds in \code{clip_units}. Named
#'   \code{clip} until povmap 1.0.8.9034.
#' @param perturb_benchmark logical, default \code{FALSE}. If \code{TRUE}, the benchmarked
#'   bootstrap replicates are perturbed by the sampling error of the benchmark target,
#'   exactly as in \code{\link{xgb}}: after the bootstrap, a draw from
#'   \eqn{N(0, SE_g^2)} is added to the benchmarked replicate of every domain in benchmark
#'   group \eqn{g}, on the model's transformed scale (the increment is the draw times the
#'   local slope of the transformation, \code{.perturb_slope}) and back-transformed; for
#'   \code{transformation = "no"} it is added directly. The truth side is not perturbed. The
#'   \eqn{B \times G}{B x G} draws are made once from \code{seed} (a stream of their own, so the
#'   bootstrap is unchanged). Needs \code{benchmark}, \code{benchmark_level},
#'   \code{mse = TRUE} and \code{benchmark_target_se}. With \code{FALSE} the result is
#'   identical to povmap 1.0.3. The result then also holds \code{Var_bench_unperturbed} and
#'   \code{benchmark_perturbation}. Exclusive with \code{bench_target = "truth"}, which draws
#'   the target error itself.
#' @param benchmark_target_se a named numeric vector of the standard errors of the
#'   benchmark targets, keyed by \code{benchmark_level} group; the SD of the perturbation
#'   (\code{perturb_benchmark = TRUE}) or of the target error (\code{bench_target = "truth"}).
#'   Required by either; a missing group with a target, or a non-finite,
#'   negative or (unless \code{allow_zero_benchmark_se}) zero value is an error. Unlike
#'   \code{xgb}, there is no internal Horvitz-Thompson fallback. A group without a target
#'   (no sampled unit under internal benchmarking, or missing or NA in a supplied target)
#'   is not benchmarked in the point estimate or in the bootstrap, and needs no standard error.
#' @param allow_zero_benchmark_se logical, default \code{FALSE}. Allows a zero standard
#'   error for some benchmark group (a warning is given; the perturbation or the target
#'   error adds nothing there).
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
#' @param arcsin_backtransform one of \code{"exact"} (default) or \code{"plain"}; used only with
#'   \code{transformation = "arcsin"}. \code{"exact"} back-transforms each census cell with the exact
#'   mean of \eqn{\sin^2} under normal error, \eqn{1/2 - 1/2 \cos(2\mu) e^{-2v}}, where \eqn{v} is
#'   \eqn{\sigma_e^2} plus the conditional variance of the area random effect. \code{"plain"} uses
#'   \eqn{\sin^2(\mu)} with no variance term, everywhere the back-transformation is used: the point
#'   estimate, the bootstrap area estimates and truths, the benchmark target of the replicates, and the
#'   random-effect variance term (which is then not computed). REStat's preregistered census-truth test
#'   found that the exact form overshoots near zero and biases low-prevalence areas upward; the plain
#'   form raised sampled-area coverage by 0.06 to 0.16 and cut that bias by about three quarters at no
#'   RMSE cost. The default is unchanged for now. The result then holds \code{arcsin_backtransform =
#'   "plain"}.
#' @param errors one of \code{"empirical"} (default) or \code{"normal"}. How the point estimate's
#'   back-transformation treats the unit errors, for \code{transformation = "log"}, \code{"log.shift"},
#'   \code{"poisson"} and \code{"arcsin"}. \code{"empirical"} smears the out-of-fold residuals of the
#'   fastmegb fit, rescaled to the fitted error variance (Duan 1983), as \code{fastmegb::megb_sae()} does
#'   by default. The area random effect stays normal. \code{"normal"} assumes normal unit errors, as before.
#'   \code{"empirical"} needs the lightgbm or xgboost engine and a fastmegb version whose fit stores the smearing
#'   moments (\code{fit$smear}). Otherwise megb() uses \code{"normal"} with a message. The bootstrap
#'   draws normal errors, so its replicates keep the normal back-transformation, under which the two
#'   settings agree in expectation. The setting has no effect for \code{"no"} and \code{"logistic"}, and
#'   \code{arcsin_backtransform = "plain"} takes precedence.
#' @param ci_scale how the interval is formed with \code{transformation = "no"}, one of
#'   \code{"original"} (default), \code{"truncated"} or \code{"logit"}. With
#'   \code{"no"} the interval is not bounded, and lower bounds of rates near zero can fall
#'   below zero. \code{"truncated"} cuts the interval at 0 for a non-negative outcome and
#'   at 1 for an outcome in [0, 1]. A truth cannot lie beyond those bounds, so coverage is
#'   unchanged and only the reported interval is shorter. \code{"logit"} (outcome in
#'   [0, 1], \code{ci_type = "basic"} or \code{"percentile"}) forms the basic bootstrap interval from the
#'   errors on the logit scale, \eqn{logit(\hat\theta^*) - logit(\theta^*)}, with
#'   values clamped to [1e-4, 1 - 1e-4], and maps it back. It stays inside (0, 1) and is
#'   asymmetric near the bounds. Its coverage can differ from the original interval and
#'   has not yet been checked against a known truth. The estimates and \code{var} do not
#'   change. The bounded transformations already clamp their intervals, and the option
#'   has no effect for them.
#' @param boot_var_model how the bootstrap's variances vary across areas and EAs, one of \code{"predicted"}
#'   (default) or \code{"constant"}. It changes the uncertainty only, never the point estimates.
#'   \code{"constant"} gives every area effect one variance and every EA error one variance.
#'   \code{"predicted"} lets both follow the predicted level. The spread of a rate is smaller near 0
#'   and 1, and the spread of an income grows with its level, so one common variance makes the MSE too
#'   large where the prediction is low and too small where it is high. The variances are
#'   \eqn{\sigma_u^2 H_d^b} for area effects and \eqn{\sigma_a^2 h_j^b} for EA errors. Here \eqn{h} is
#'   \eqn{m(1 - m)} when every sample value lies in [0, 1], and \eqn{m} itself when every value is at
#'   least 0, divided by its sample mean, and \eqn{H_d} is its population mean in the area. The calibrated
#'   prediction \eqn{m} is the mean outcome of sample rows with a similar booster prediction, from a smooth
#'   quasi-binomial or quasi-Poisson fit. Boosters can predict a rate below 0, and \eqn{m} cannot be.
#'   For a rate, this is the generalized variance function of Hawala and Lahiri (2010, Model III), in which
#'   the log of the variance is linear in the log of \eqn{m(1 - m)}. They smooth sampling variances and fit
#'   by least squares. Here the function also serves the area effects and the EA errors, \eqn{m} is
#'   calibrated, and the fit is by maximum likelihood.
#'   The bootstrap refits the booster in every replicate, so the replicate estimates already carry the
#'   error of its trees. The estimated area effects hold that error too, and drawing them at their full
#'   variance would count it twice. With \code{bootstrap_refit = "leaves_only"}, a first bootstrap pass of up to
#'   50 replicates estimates the variance that refitting adds to each area, and that much is taken out of
#'   the area effect's variance. At least a tenth of the variance always stays. Mendez and Lohr (2011) correct
#'   the residual variance of a random forest by such a bootstrap step, and Krennmair and Schmid (2022) use it
#'   for the unit-level variance in small area estimation. Applying it to the area effects is new here. The
#'   first pass adds up to half the time of a bootstrap of 100 replicates.
#'   \code{boot_diag$boot_area_var$refit_var} reports the share of the area variance taken out
#'   (\code{removed_share}) and the number of areas at the lower limit (\code{n_floor}). The step is not
#'   applied with \code{"lmm_only"}, which keeps the booster fixed, nor with \code{"full"}, where it has
#'   not been tested.
#'   The sampling noise \code{ea_noise_var} follows the same form, with its
#'   overall level kept. One exponent \eqn{b} between 0 and 2 is estimated with \eqn{\sigma_a^2} by
#'   maximum likelihood and reported in \code{boot_diag$boot_area_var$ea_term$var_exponent}. Give
#'   \code{ea_noise_var} as a pooled variance divided by the EA's number of sampled households, not as
#'   each EA's own variance, which is zero in every EA without cases and biases \eqn{\sigma_a^2}. Needs
#'   \code{boot_truth = "ea"}, \code{ea_noise_var}, \code{transformation = "no"},
#'   \code{uncertainty = "bootstrap"} and an outcome without negative values. Where a call that leaves
#'   \code{boot_var_model} at its default lacks one of these, megb uses \code{"constant"} and says so in a
#'   message. A call that sets \code{"predicted"} itself stops instead. The default is also \code{"constant"}, with
#'   a message, where \code{ea_noise_var} is 0 in every row (household-level data). \code{"predicted"} has not been
#'   tested there, but can be set. Give rates on a 0 to 1 scale, because a
#'   rate in percent is treated as a level. The version used is returned as \code{boot_var_model}.
#' @param boot_synthetic logical, default \code{FALSE}. \code{TRUE} (needs \code{mse = TRUE} and \code{bootstrap_refit = "leaves_only"}) adds
#'   \code{boot_diag$synthetic}: the point fit's cross-fitted synthetic area prediction (booster part only, no area effect, the normal back-transformation of an
#'   unsampled area, unbenchmarked, on the reporting scale; with \code{errors = "empirical"} the estimate of an unsampled area uses the smearing
#'   back-transformation instead, so the two differ wherever smearing applies), the same prediction of every bootstrap replicate, the replicates' unbenchmarked truth and the
#'   bootstrap MSE of the synthetic prediction per area. Estimates, MSE and intervals are unchanged (bit for bit). Input of \code{megb_level_calibration()}.
#' @param boot_area_var how the bootstrap world's area-level variance is built; one of
#'   \code{"centred"} (default) or \code{"centred_mm"}. Point estimates are the
#'   same under every option; only the bootstrap (hence the MSE and the intervals) changes.
#'   Until 9 Dec 2026 the default was \code{"legacy"}, in which each sampled area redrew its own
#'   uncentred residuals, so the area's mean residual entered every replicate on top of the drawn
#'   area effect. It was removed. The bootstrap area effects are drawn from the rescaled EBLUPs.
#'   \code{"centred"}: the residual pool of each area is centred within the area
#'   (mean over the area's sampled units, the weighted mean when \code{weightedBS = TRUE}) and scaled by
#'   \eqn{\sqrt{n_i / (n_i - 1)}}; an area with a single sampled unit, and the unsampled areas, draw
#'   from the pooled centred, scaled residuals of the areas with at least two units (single-unit areas
#'   excluded). An area with two or more sampled units therefore draws only from its own residuals, so its
#'   sampling error keeps its own size, and an area whose sampled units all have the same residual gets none.
#'   \code{"centred_mm"}: \code{"centred"} plus bootstrap area effects drawn, with
#'   replacement, from the area deviations \eqn{d_i} (the weighted mean of the response minus its
#'   cross-fitted prediction in each sampled area, centred with the area weights) rescaled to the
#'   standard deviation \eqn{\hat\sigma_b(MM)}, where \eqn{\hat\sigma_b^2(MM) = \max(0, var_w(d_i) -
#'   mean_w(\hat\sigma_e^2 / n_i))} with area weights the sums of the unit weights and, when weights are used, the effective area size (sum w)^2 / sum w^2 in the noise term; zero gives no area
#'   effect. See the preregistration MEGB_BOOT_FIX_PREREG_v4.md.
#' @param boot_truth one of \code{"ea"} (default) or \code{"area"}. How the bootstrap world
#'   builds each area's truth. Point estimates are the same under both. \code{"area"} is the
#'   bootstrap used until 14 Dec 2026. The truth is the mean booster prediction plus a drawn area
#'   effect. \code{"ea"} also adds an EA-level error. Each replicate draws an error with variance
#'   \eqn{\sigma_a^2} for every census EA, and the area truth adds the population-weighted mean
#'   of its EAs' errors. The added variance is \eqn{\sigma_a^2} times the sum of the squared EA
#'   population shares. It matters in areas with one or a few EAs and fades in areas with many.
#'   A sampled EA (see \code{ea_id}) shares its error with the replicate's sample draw, so it
#'   is counted once. \code{"ea"} needs \code{ea_noise_var} or \code{ea_var}. Without them
#'   megb uses \code{"area"} and says so in a message. The fit's EA variance is reported in
#'   \code{boot_diag$boot_area_var$ea_term}.
#' @param ea_noise_var the sampling variance of each sample row's direct value, on the model
#'   (transformed) scale, for \code{boot_truth = "ea"}. Either the name of a numeric column of
#'   \code{smp_data} or a single number for all rows. For an EA-level model it is usually a
#'   pooled household variance divided by the EA's number of sampled households. For a model of
#'   household-level data, give 0. \eqn{\sigma_a^2} is then estimated after the fit, by maximum
#'   likelihood, from the booster residuals (out-of-fold where the fit kept them) under a
#'   random-intercept model with error variance \eqn{\sigma_a^2 + s_j^2}, where
#'   \eqn{s_j^2} is the row's noise variance. Survey weights are not used in this step.
#' @param ea_id optional name of a column in both \code{smp_data} and \code{pop_data} that
#'   identifies census EAs. Population rows with the same id form one EA. A sample row whose id
#'   is in the population is that EA's sample, and its EA error is shared between the replicate's
#'   sample and its truth. Each id may appear in at most one sample row. Without \code{ea_id},
#'   every population row is its own EA and sampled EAs are drawn independently of the sample.
#' @param ea_var optional \eqn{\sigma_a^2} on the model scale, used in place of the estimate.
#' @param ea_size optional size of a census EA, for population data whose rows are units larger
#'   than EAs (for example Kebeles or wards), with \code{ea_id} naming those units in both data
#'   sets. Either a single positive number or the name of a column of \code{pop_data} that is
#'   constant within each unit (for example a different size for urban and rural units). It is
#'   in the units of \code{pop_weights} (persons when \code{pop_weights} counts persons, rows
#'   without \code{pop_weights}). Each unit \eqn{k} with population \eqn{N_k} then counts as
#'   \eqn{m_k = \max(1, \mathrm{round}(N_k / \mathrm{ea\_size}))} equal EAs, raised to the
#'   number of sample rows linked to it. Each sample row whose \code{ea_id} is a population unit
#'   is one of that unit's EAs, so several sample rows may share a unit id. The unit's EA error is
#'   the mean of its \eqn{m_k} EA errors, so a unit with area share \eqn{s_k} adds
#'   \eqn{\sigma_a^2 s_k^2 / m_k} to the truth's variance. This equals splitting each unit into
#'   \eqn{m_k} equal EA rows, without the extra rows. Point estimates do not change. Sample rows
#'   with no matching unit are drawn independently of the truth, and megb reports their number.
#'   Without \code{ea_size}, each \code{ea_id} is one EA and may appear in at most one sample row.
#'   \code{boot_diag$boot_area_var$ea_term} reports the number of units and of EAs.
#'   Give \code{ea_count} instead when the frame gives the number of EAs in each unit.
#' @param ea_count optional name of a column of \code{pop_data} with the number of census EAs
#'   in each \code{ea_id} unit, from the sampling frame. Whole numbers of at least 1, constant
#'   within a unit. It is used as \eqn{m_k} directly (raised to the number of sample rows linked
#'   to the unit), and everything else works as with \code{ea_size}. Give \code{ea_size} or
#'   \code{ea_count}, not both.
#' @param bootstrap_refit one of \code{"leaves_only"} (default),
#'   \code{"full"}, or \code{"lmm_only"}.
#'   \code{"leaves_only"} (xgboost only) freezes the tree structure of the
#'   original GB across all bootstrap iterations and only refreshes leaf-node
#'   values via xgboost's \code{refresh} updater. This captures within-model
#'   leaf-prediction sampling uncertainty plus the LMM random-effect
#'   uncertainty, without exposing the SE to GB tree-selection variance —
#'   which empirically overstates uncertainty for sparse or boundary-near
#'   indicators (e.g. ownership rates, livestock counts, access indicators
#'   with many near-zero territories) where bootstrap-perturbed residuals
#'   drive fresh GB fits to substantially different trees. For dense
#'   indicators (continuous welfare, well-spread proportions) \code{"leaves_only"}
#'   gives results within ~20\% of \code{"full"}; for sparse indicators the
#'   two can differ by an order of magnitude. Recommended default and aligned
#'   with how most SAE methods report SEs (conditional on chosen model
#'   structure). Each replicate refreshes the leaves once on the replicate
#'   outcome and fits the random effect once, an approximation to the point
#'   fit's EM; \code{options(povmap.leaves_only.em = TRUE)} runs that EM with
#'   the trees fixed (about three times the cost; see NEWS).
#'   Neither \code{"leaves_only"} nor \code{"lmm_only"} reruns the EM loop of the point fit,
#'   and no mode reruns the tuning. \code{"full"} reruns the EM in every replicate, with the
#'   parameters that tuning chose for the point fit. The bootstrap MSE is therefore conditional
#'   on the tuned parameters, and with \code{"leaves_only"} also on the trees and the number of
#'   rounds of the point fit. It leaves out the variability that comes from choosing them.
#'   \code{"full"}: refit both the gradient booster and the linear mixed model
#'   in every bootstrap iteration. This additionally captures GB
#'   tree-selection variance and is appropriate when that is the inferential
#'   target (e.g. inference about a model \emph{class} rather than a fitted
#'   model). For sparse indicators this can substantially overstate true
#'   predictive uncertainty because the residual bootstrap drives fresh GBs
#'   into pathological refits.
#'   \code{"lmm_only"}: refit only the linear mixed model on bootstrap residuals
#'   each iteration, treating the gradient-booster fit as fixed. This is the
#'   classical EBLUP parametric bootstrap (Prasad–Rao / Hall–Maiti) and yields
#'   the textbook leading-order MSE \eqn{g_1 = \gamma_d \sigma_e^2 / n_d}.
#'   It runs faster than the other modes but assumes the FE estimator is
#'   parametric and contributes negligible variance — an assumption that
#'   holds for low-dimensional linear FE models but \emph{not} for boosted
#'   trees, where it typically understates SE by an order of magnitude. Use
#'   only if you explicitly want the classical-EBLUP variance decomposition.
#' @param mse_type one of \code{"mse"} (default) or \code{"var"}. Both start from the
#'   bootstrap errors, each replicate's area estimate minus its bootstrap truth, on the reporting
#'   scale. With \code{boot_truth = "ea"} the truth includes the J3 EA term. \code{"mse"} reports
#'   the bootstrap MSE, the mean over the replicates of the squared error, which includes the
#'   bootstrap bias. \code{"var"} reports the variance of the errors. It excludes the bootstrap
#'   bias, which \code{boot_bias} reports separately. Benchmarked values use the benchmarked
#'   replicates against the same truth. The default was \code{"var"} until 17 Dec 2026. Until
#'   then \code{"mse"} was computed on the model scale and mapped back by the delta method for
#'   transformed outcomes. It is now computed on the reporting scale for every transformation.
#'   \code{\link{megb_recompute_uncertainty}} turns a saved fit from one measure into the other
#'   without refitting.
#' @param ci_type the interval. With the bootstrap, \code{"basic"} or \code{"normal"}.
#'   \code{"basic"} is the basic bootstrap interval, the estimate minus the upper and lower
#'   quantiles of the centred errors, so it excludes the bootstrap bias. \code{"normal"} is the
#'   estimate plus or minus \eqn{z} times the root of the value set by \code{mse_type}.
#'   \code{NULL} (default) pairs the interval with the measure, \code{"normal"} with
#'   \code{mse_type = "mse"} (the default from 17 Dec 2026) and \code{"basic"} with \code{"var"}
#'   (the default before). With
#'   \code{uncertainty = "simulation"}, \code{"percentile"} (default) or \code{"normal"}.
#' @param B number of parametric bootstrap iterations for MSE estimation.
#'   Defaults to \code{100}.
#' @param bootstrap_cores number of cores for parallel bootstrap. \code{0} or
#'   \code{1} runs sequentially. Defaults to \code{0}. For the same \code{seed}, the
#'   results do not depend on it, with every \code{bootstrap_refit}. Nor do they depend
#'   on the number of xgboost threads (\code{gradient_params$nthread}) in the tests of
#'   fastmegb.
#' @param conf_level confidence level for the confidence interval. Defaults to
#'   \code{0.95}.
#' @param gradient_params named list of gradient boosting hyperparameters passed
#'   to the chosen \code{gbm_engine}. When \code{NULL}, engine defaults are
#'   used. For LightGBM and XGBoost these are the defaults of the installed fastmegb package,
#'   \code{fastmegb::megb_params()}, so they follow that package. A list that sets only
#'   some settings is completed with these defaults. The relevant
#'   names are \code{eta}, \code{nrounds}, \code{max_depth}, \code{subsample},
#'   \code{nthread}, etc.
#' @param gbm_engine gradient boosting engine: \code{"lightgbm"} (the default,
#'   set by the option \code{megb.gbm_engine}), \code{"xgboost"} or
#'   \code{"catboost"}. With \code{"lightgbm"} and \code{"xgboost"} the fastmegb
#'   package fits the model. Its LightGBM default draws each split threshold at
#'   random (\code{extra_trees = TRUE} in \code{fastmegb::megb_params()}), which
#'   lowered the error for unsampled domains by 5 to 15 percent against xgboost in
#'   tests. \code{"xgboost"} reproduces the results of povmap versions before
#'   1.0.8.9006 exactly. With an older fastmegb that has no LightGBM engine, the
#'   default falls back to \code{"xgboost"} with a message. The leaves_only
#'   bootstrap refits the leaves of LightGBM trees with
#'   \code{fastmegb::megb_refresh()}, as it does for xgboost with its refresh updater.
#' @param na.rm if \code{TRUE}, rows with \code{NA} values are removed from
#'   both \code{smp_data} and \code{pop_data} before fitting. Defaults to
#'   \code{FALSE}.
#' @param seed integer seed for reproducibility. Defaults to \code{123}.
#' @param cv_folds how the internal cross-validation (lightgbm and xgboost
#'   engines only) splits the sample in every EM iteration. Its
#'   out-of-fold predictions give the residuals from which the linear mixed
#'   model estimates the error variance \eqn{\sigma_e^2}, the random-effect
#'   variance \eqn{\sigma_u^2} and the random effects, and the fold models set
#'   the number of boosting rounds when \code{early_stopping = TRUE}.
#'   \code{"domain"} (default) holds out \code{cv_nfold} folds of whole domains, so no domain
#'   has rows on both sides of a fold. \code{"rows"} holds out \code{cv_nfold} folds of random
#'   rows, the behaviour before povmap 6bd056f.
#'
#'   Domain folds matter most when covariates are constant within domains (for
#'   example, municipal or area-level covariates attached to every household in
#'   the municipality). With row folds, each held-out row's domain is
#'   represented in the training folds by its other rows with identical
#'   covariate values, so the booster can learn the domain's mean outcome and the
#'   out-of-fold residuals carry little between-domain variation. The random-
#'   effect variance is then estimated at or near zero, the random effects
#'   vanish, and the bootstrap intervals, whose out-of-sample width is driven by
#'   \eqn{\sigma_u}, become far too narrow. Holding out whole domains makes
#'   the out-of-fold residuals honest about between-domain variation that the
#'   covariates do not explain, which is the variation the random effect is
#'   meant to capture. In the Colombia migration evaluation, row folds gave
#'   \eqn{\hat\sigma_u = 0} in about half the fits on a covariate set in which
#'   half the covariates are municipality means, with out-of-sample coverage of
#'   95\% intervals of 0.44 to 0.53; domain folds gave about 0.88 at the same
#'   point accuracy.
#'
#'   Domain labels come from \code{domains}. If \code{"domain"} is requested
#'   but no labels reach the booster, it falls back to row folds with a
#'   message. When not supplied, the default is taken from
#'   \code{getOption("megb.cv_folds", "domain")}.
#' @param early_stopping logical. If \code{TRUE} (default), the internal
#'   cross-validation stops when the held-out error has not improved for 10
#'   rounds, and the full-data booster is trained to that round. If
#'   \code{FALSE}, the fold models and the booster train to the full
#'   \code{nrounds} in \code{gradient_params}, as \code{\link{xgb}} does.
#'   When not supplied, the default is taken from
#'   \code{getOption("megb.early_stopping", TRUE)}.
#' @param predict_sampled how the booster part of a sampled domain's prediction
#'   is formed. \code{"crossfit"} uses the fold model of the final EM iteration
#'   that held the domain out; \code{"full"} uses the booster trained on the
#'   whole sample. The random effects are estimated from the fold models'
#'   out-of-fold residuals, so under \code{"crossfit"} the booster part and the
#'   random effect are measured against the same baseline. Under \code{"full"}
#'   the booster has seen the domain's own rows, which, with covariates constant
#'   within domains (area-level covariates), can count part of the domain's
#'   deviation twice. The default, \code{NULL}, is \code{"crossfit"} wherever it
#'   applies (xgboost, \code{cv_folds = "domain"}, and with \code{mse = TRUE} a
#'   \code{"leaves_only"} or \code{"full"} bootstrap) and \code{"full"}, with a
#'   message, otherwise; asking for \code{"crossfit"} where it does not apply is
#'   an error. Until povmap 1.0.1 the default was \code{"full"}. In a Colombian
#'   evaluation with 19 and 24 municipal covariates, cross-fitting with ten folds
#'   and \code{predict_unsampled = "foldmean"} lowered RMSE by 4.3 and 3.5
#'   percent against \code{"full"} with five folds (8.4 and 6.4 percent in
#'   sample); with sub-area covariates it was neutral. The fit itself, including
#'   the random effects and variance components, does not depend on this
#'   argument. The result's \code{$crossfit$ind} gives the estimates of the same
#'   fit under the other settings: \code{Mean_full} (full booster everywhere),
#'   \code{Mean_crossfit} (cross-fitted sampled, full unsampled) and
#'   \code{Mean_foldmean} (cross-fitted sampled, fold-model average unsampled).
#'   With \code{mse = TRUE} the bootstrap predicts its replicates the same way:
#'   the \code{"leaves_only"} bootstrap from each refreshed fold model, the
#'   \code{"full"} bootstrap from each replicate fit's own fold models.
#' @param predict_unsampled how the booster part of an unsampled domain's
#'   prediction is formed. \code{"foldmean"} averages the predictions of the fold
#'   models of the final EM iteration; \code{"full"} uses the booster trained on
#'   the whole sample. Unsampled domains have no random effect either way. The
#'   default, \code{NULL}, is \code{"foldmean"} wherever fold-model prediction
#'   applies (as for \code{predict_sampled}) and \code{"full"}, with a message,
#'   otherwise. Until povmap 1.0.1 unsampled domains always used the full
#'   booster. In the Colombian evaluation the fold-model average lowered
#'   out-of-sample RMSE by 0.3 to 0.8 percent. With \code{mse = TRUE} the
#'   \code{"leaves_only"} bootstrap averages the refreshed fold models, and the
#'   \code{"full"} bootstrap each replicate fit's fold models.
#' @param cv_nfold the number of folds of the internal cross-validation
#'   (xgboost only), of whole domains or of rows according to \code{cv_folds}.
#'   Default 10 (5 until povmap 1.0.1). More folds train each fold model on a
#'   larger share of the sample: with fold-model prediction, ten folds beat five
#'   by 0.3 to 0.5 percent in sample in the Colombian evaluation. Each EM
#'   iteration costs proportionally more: a point fit took 1.6 to 1.9 times as
#'   long with ten folds as with five, and a fit with the default bootstrap
#'   (B = 100) about 2.1 times as long as the five-fold, full-prediction
#'   configuration. Under fold-model prediction there is one fold model per fold.
#'   When not supplied, the default is taken from
#'   \code{getOption("megb.cv_nfold", 10L)}. For the settings before povmap
#'   1.0.1 use \code{cv_nfold = 5, predict_sampled = "full",
#'   predict_unsampled = "full"}.
#' @param benchmark the input depends on the type of benchmarking, as in \code{\link{xgb}}.
#' Either a named vector of fixed benchmark values for \code{"Mean"} and
#' \code{"Head_Count"}, a data.frame of values at \code{benchmark_level}, or a
#' character vector of indicator names for internal benchmarking with the survey
#' weights. Defaults to \code{NULL}, which means no benchmarking.
#' @param benchmark_type a character indicating the type of benchmarking, as in
#' \code{\link{xgb}}. Defaults to \code{"ratio"}.
#' @param benchmark_level a character string with the name of the variable that gives the
#' level at which benchmarking is performed. It must be present in the sample and
#' population data. Defaults to \code{NULL}.
#' @param benchmark_weights the name of the variable containing benchmark weights.
#' Defaults to \code{NULL}.
#' @param weightedBS logical. If \code{TRUE} and \code{smp_weights} is supplied, bootstrap
#' residuals are drawn with probabilities proportional to the weights. If
#' \code{FALSE}, they are drawn with equal probability. Defaults to \code{TRUE}.
#' @param cpus number of cores for the bootstrap. If not \code{NULL}, it overrides
#' \code{bootstrap_cores}. Defaults to \code{NULL}.
#' @param ... additional arguments forwarded to \code{MEGB::megb}.
#'
#' @return An object of class \code{c("megb", "xgb", "povmap")} with elements:
#'   \describe{
#'     \item{\code{ind}}{data frame of domain-level point estimates
#'       (\code{Domain}, \code{Mean}).}
#'     \item{\code{var}}{data frame of uncertainty estimates (\code{Domain},
#'       \code{Mean}, and \code{Var_bench} with a benchmark). With \code{mse_type = "mse"}
#'       (default) the bootstrap MSE, with \code{"var"} the variance of the bootstrap
#'       errors. The element keeps its name for compatibility. \code{mse_type} in the
#'       result says which it holds. \code{NULL} if \code{mse = FALSE}.}
#'     \item{\code{CI}}{data frame of confidence intervals (\code{Domain},
#'       \code{Lower}, \code{Upper}). With \code{ci_type = "normal"} (default with
#'       \code{mse_type = "mse"}) the estimate plus or minus \eqn{z} times the root of
#'       \code{var}, with \code{"basic"} (default with \code{"var"}) the basic bootstrap
#'       interval. \code{NULL} if \code{mse = FALSE}.}
#'     \item{\code{mse_type}, \code{ci_type}}{the measure in \code{var} and the
#'       interval in \code{CI}, with \code{mse = TRUE}.}
#'     \item{\code{yhat}}{data frame of back-transformed sample-unit predictions
#'       (\code{obs_id}, \code{hat}).}
#'     \item{\code{model}}{the fitted GB model object (the LightGBM or xgboost
#'       booster with those engines).}
#'     \item{\code{megb_model}}{the full MEGB model list including both the
#'       booster and the LME4 random-effects model.}
#'     \item{\code{gbm_engine}}{the engine used.}
#'     \item{\code{smp_data}}{the original sample data.}
#'     \item{\code{out_call}}{the matched call.}
#'     \item{\code{transformation}}{the transformation string.}
#'     \item{\code{framework}}{internal framework list with domain metadata.}
#'     \item{\code{boot_bias}}{data frame of the bootstrap bias of each area
#'       (\code{Domain}, \code{Bias}, \code{Bias_se}, and \code{Bias_bench},
#'       \code{Bias_bench_se} with a benchmark): the mean over the replicates of
#'       the estimate minus its bootstrap truth, on the reporting scale, with its
#'       Monte Carlo standard error. \code{mse_type = "mse"} includes the squared
#'       bias. \code{mse_type = "var"} and the basic interval leave it out, and
#'       \code{megb()} gives a message when the squared bias exceeds a quarter of the
#'       variance in some areas. \code{NULL} if
#'       \code{mse = FALSE}.}
#'   }
#'
#' @seealso \code{\link{xgb}}, \code{\link{write.excel}},
#'   \code{\link{estimators}}
#'
#' @references
#' Duan, N. (1983). Smearing estimate: a nonparametric retransformation method.
#' Journal of the American Statistical Association, 78, 605-610.
#'
#' Hawala, S. and Lahiri, P. (2010). Variance Modeling in the U.S. Small Area
#' Income and Poverty Estimates Program for the American Community Survey.
#' U.S. Census Bureau working paper.
#'
#' Krennmair, P. and Schmid, T. (2022). Flexible domain prediction using mixed effects
#' random forests. Journal of the Royal Statistical Society Series C, 71(5), 1865-1894.
#'
#' Mendez, G. and Lohr, S. (2011). Estimating residual variance in random forest
#' regression. Computational Statistics & Data Analysis, 55(11), 2937-2950.
#'
#' Merfeld, J. D., Dang, H., & Newhouse, D. (2025). Improving Estimates of
#' Mean Welfare and Uncertainty in Developing Countries. The World Bank.
#'
#' Messer, P. and Schmid, T. (2026). Gradient boosting for hierarchical data
#' in small area estimation. Statistics and Computing, 36, 218.
#' \doi{10.1007/s11222-026-10970-1}
#'
#' @importFrom stats qnorm tapply
#' @export
#'
#' @examples
#' \donttest{
#' if (requireNamespace("fastmegb", quietly = TRUE)) {
#' data("eusilcA_pop")
#' data("eusilcA_smp")
#'
#' megb_model <- megb(
#'   fixed   = eqIncome ~ eqsize + cash + self_empl + unempl_ben +
#'             age_ben + surv_ben + sick_ben + dis_ben + rent +
#'             fam_allow + house_allow + cap_inv + tax_adj,
#'   smp_data = eusilcA_smp,
#'   pop_data = eusilcA_pop,
#'   domains  = "district",
#'   gradient_params = list(eta = 0.1, nrounds = 100, max_depth = 3, nthread = 1),
#'   # few bootstrap replicates on one core and no tuning keep the example fast
#'   B = 5, bootstrap_cores = 1, tune = FALSE
#' )
#'
#' estimators(megb_model, indicator = "Mean", MSE = TRUE, CV = TRUE)
#' }
#' }

megb <- function(fixed,
                 smp_data,
                 smp_weights      = NULL,
                 pop_data,
                 pop_weights      = NULL,
                 domains,
                 transformation   = "no",
                 mse              = TRUE,
                 mse_type         = c("mse", "var"),
                 ci_type          = NULL,
                 bootstrap_refit  = c("leaves_only", "full", "lmm_only"),
                 bench_target     = c("truth", "fixed"),
                 bench_target_dist = c("beta", "normal"),
                 B                = 100,
                 bootstrap_cores  = 0,
                 conf_level       = 0.95,
                 gradient_params  = NULL,
                 gbm_engine       = getOption("megb.gbm_engine", "lightgbm"),
                 na.rm            = FALSE,
                 seed             = 123,
                 benchmark        = NULL,
                 benchmark_type   = "ratio",
                 benchmark_level  = NULL,
                 benchmark_weights = NULL,
                 weightedBS       = TRUE,
                 cpus             = NULL,
                 cv_folds         = getOption("megb.cv_folds", "domain"),
                 early_stopping   = getOption("megb.early_stopping", TRUE),
                 predict_sampled  = NULL,
                 predict_unsampled = NULL,
                 cv_nfold         = getOption("megb.cv_nfold", 10L),
                 em_maxit         = 100L,
                 em_tol           = NULL,
                 em_stop          = c("plateau", "tolerance"),
                 em_combine       = c("average", "last", "best"),
                 perturb_benchmark = FALSE,
                 benchmark_target_se = NULL,
                 allow_zero_benchmark_se = FALSE,
                 bench_boundary   = c("estimated", "model", "agresti_coull"),
                 arcsin_backtransform = c("exact", "plain"),
                 errors           = c("empirical", "normal"),
                 boot_area_var = c("centred", "centred_mm"),
                 boot_truth       = c("ea", "area"),
                 ea_noise_var     = NULL,
                 ea_id            = NULL,
                 ea_var           = NULL,
                 ea_size          = NULL,
                 ea_count         = NULL,
                 boot_var_model   = c("predicted", "constant"),
                 boot_synthetic = FALSE,
                 ci_scale = c("original", "truncated", "logit"),
                 tune             = getOption("megb.tune", TRUE),
                 tune_grid        = NULL,
                 tune_cores       = NULL,
                 clip             = "auto",
                 clip_units       = FALSE,
                 n_bag            = getOption("megb.n_bag", 5L),
                 tune_bags        = getOption("megb.tune_bags", "chosen"),
                 bag_bootstrap    = getOption("megb.bag_bootstrap"),
                 uncertainty      = c("bootstrap", "simulation"),
                 psu              = NULL,
                 ...) {
  # weightedBS: when TRUE and smp_weights is supplied, the bootstrap residual
  # sampling uses probabilities proportional to weights (mirroring xgb's
  # weightedBS semantics). When FALSE, residuals are sampled with equal
  # probability (the historical default before weights were plumbed through).

  out_call        <- match.call()
  if (!is.numeric(n_bag) || length(n_bag) != 1L || is.na(n_bag) || n_bag < 1 || n_bag != round(n_bag))
    stop("n_bag must be a whole number of at least 1.")
  n_bag <- as.integer(n_bag)
  .require_fastmegb()
  .check_fastmegb_build()
  gbm_engine <- .megb_resolve_engine(gbm_engine,
                                     explicit = !missing(gbm_engine) || !is.null(getOption("megb.gbm_engine")))
  if (!.megb_fm_engine(gbm_engine)) {
    if (!missing(n_bag) && n_bag > 1L)
      stop("n_bag > 1 is implemented for gbm_engine = \"lightgbm\" and \"xgboost\" only.")
    n_bag <- 1L
  }
  mse_type        <- match.arg(mse_type)
  bootstrap_refit <- match.arg(bootstrap_refit)
  # perturb_benchmark draws the target error itself, so without an explicit bench_target it goes with "fixed".
  bt_missing <- missing(bench_target)
  if (bt_missing && isTRUE(perturb_benchmark)) bench_target <- "fixed"
  bench_target    <- match.arg(bench_target)
  # The target matters only for a benchmarked bootstrap.
  if (is.null(benchmark) || !isTRUE(mse)) {
    if (!bt_missing && identical(bench_target, "truth"))
      stop("bench_target = \"truth\" needs a benchmark, a benchmark_level and mse = TRUE.")
    bench_target <- "fixed"
  }
  dist_explicit     <- !missing(bench_target_dist)
  bench_target_dist <- match.arg(bench_target_dist)
  bench_boundary    <- match.arg(bench_boundary)
  arcsin_backtransform <- match.arg(arcsin_backtransform)
  errors          <- match.arg(errors)
  boot_area_var   <- match.arg(boot_area_var)
  boot_truth      <- match.arg(boot_truth)
  .megb_check_ea_args(ea_noise_var, ea_id, ea_var, smp_data, pop_data, ea_size, ea_count)
  bvm_explicit    <- !missing(boot_var_model)
  boot_var_model  <- match.arg(boot_var_model)
  if (boot_var_model == "predicted" && isTRUE(mse) && bvm_explicit) {
    if (is.null(ea_noise_var) || !is.null(ea_var) || boot_truth != "ea")
      stop("boot_var_model = \"predicted\" estimates the variances itself. It needs boot_truth = \"ea\" and ea_noise_var, without ea_var.")
    if (!identical(transformation, "no"))
      stop("boot_var_model = \"predicted\" needs transformation = \"no\".")
    if (identical(match.arg(uncertainty), "simulation"))
      stop("boot_var_model = \"predicted\" is for uncertainty = \"bootstrap\".")
  }
  # The default "predicted" gives way to "constant" where the call lacks what it needs. No second message where
  # the one below already says that there is no EA term, and none where the user chose boot_truth = "area" or the
  # simulation, which has no such variances. Negative outcomes and a noise variance of 0 in every row are found after the fit.
  if (boot_var_model == "predicted" && !bvm_explicit) {
    bvm_why <- if (!isTRUE(mse) || boot_truth != "ea" || identical(match.arg(uncertainty), "simulation")) ""
      else if (!is.null(ea_var)) "ea_var fixes the EA variance"
      else if (is.null(ea_noise_var)) ""
      else if (!identical(transformation, "no")) "the outcome is transformed"
    if (!is.null(bvm_why)) {
      if (nzchar(bvm_why)) .megb_var_fallback(bvm_why)
      boot_var_model <- "constant"
    }
  }
  # boot_truth = "ea" (the default) needs the sampling noise of each sample row, or sigma_a^2 itself. Without
  # either, the EA-level variance cannot be told apart from that noise, so the bootstrap stays as before.
  if (boot_truth == "ea" && isTRUE(mse) && is.null(ea_noise_var) && is.null(ea_var)) {
    message("megb(): the bootstrap truth has no EA term, because neither ea_noise_var nor ea_var was given. ",
            "The bootstrap variances also do not follow the predicted level (boot_var_model = \"constant\"). ",
            "For an EA-level model, pass ea_noise_var (the sampling variance of each sample row's direct value, ",
            "on the model scale) and, if possible, ea_id. Set boot_truth = \"area\" to silence this message.")
    boot_truth <- "area"
  }
  uncertainty     <- match.arg(uncertainty)
  tune_bags       <- match.arg(tune_bags, c("chosen", "finalists"))
  bag_bootstrap   <- if (is.null(bag_bootstrap)) "all" else
                       match.arg(bag_bootstrap, c("first", "rotate", "all"))
  if (tune_bags == "finalists" && uncertainty == "simulation")
    stop("tune_bags = \"finalists\" needs uncertainty = \"bootstrap\" so far. The simulation ",
         "draws build on one run of the EM.")
  if (uncertainty == "simulation") {
    if (!isTRUE(mse)) stop("uncertainty = \"simulation\" needs mse = TRUE.")
    if (!identical(transformation, "no"))
      stop("uncertainty = \"simulation\" supports transformation = \"no\" only so far.")
    if (!.megb_fm_engine(gbm_engine))
      stop("uncertainty = \"simulation\" needs gbm_engine = \"lightgbm\" or \"xgboost\".")
    if (isTRUE(perturb_benchmark))
      stop("uncertainty = \"simulation\" does not draw benchmark target errors yet. Set perturb_benchmark = FALSE.")
    if (isTRUE(boot_synthetic)) stop("boot_synthetic = TRUE needs uncertainty = \"bootstrap\".")
    if (!is.null(psu) && (!is.character(psu) || length(psu) != 1L || !psu %in% names(smp_data)))
      stop("psu must name a column of smp_data.")
    if (missing(B)) B <- 200
  } else if (!is.null(psu)) {
    stop("psu is used by uncertainty = \"simulation\" only.")
  }
  # Checked here for the settings, and again for the values of the outcome and the targets once the framework is built.
  bench_target_dist <- .megb_resolve_target_dist(bench_target_dist, dist_explicit,
    drawn = bench_target == "truth" && uncertainty == "bootstrap")
  # ci_type: the interval. "basic" is the basic bootstrap interval from the centred error quantiles, the default
  # with mse_type = "var". "normal" is the estimate plus or minus z times the root of the reported value, the
  # default with mse_type = "mse". "percentile" (default with the simulation) is the draws' percentile interval.
  ci_choices <- if (uncertainty == "simulation") c("percentile", "normal") else c("basic", "normal")
  if (is.null(ci_type)) ci_type <- if (uncertainty == "simulation") "percentile" else if (mse_type == "mse") "normal" else "basic"
  if (!is.character(ci_type) || length(ci_type) != 1L || !ci_type %in% ci_choices)
    stop("ci_type must be one of ", paste0("\"", ci_choices, "\"", collapse = " or "),
         " with uncertainty = \"", uncertainty, "\".")
  ci_scale        <- match.arg(ci_scale)
  if (ci_scale == "logit" && ci_type == "normal")
    stop("ci_scale = \"logit\" needs ci_type = \"basic\" (bootstrap) or \"percentile\" (simulation).")
  boot_synthetic  <- isTRUE(boot_synthetic)
  em_stop         <- match.arg(em_stop)
  em_combine      <- match.arg(em_combine)
  if (boot_synthetic && !mse) stop("boot_synthetic = TRUE needs mse = TRUE.")
  cv_folds        <- match.arg(cv_folds, c("domain", "rows"))
  if (!is.logical(early_stopping) || length(early_stopping) != 1L || is.na(early_stopping))
    stop("early_stopping must be TRUE or FALSE.")
  if (!is.numeric(cv_nfold) || length(cv_nfold) != 1L || is.na(cv_nfold) || cv_nfold < 2 || cv_nfold != round(cv_nfold))
    stop("cv_nfold must be a whole number of at least 2.")
  cv_nfold <- as.integer(cv_nfold)
  if (!is.numeric(em_maxit) || length(em_maxit) != 1L || is.na(em_maxit) || em_maxit < 1 || em_maxit != round(em_maxit))
    stop("em_maxit must be a whole number of at least 1.")
  em_maxit <- as.integer(em_maxit)
  clip_bounds <- .megb_resolve_clip(clip_units)
  area_clip <- .resolve_clip_range(clip, NULL, "clip")   # validates; the "auto" range is set from y below
  # Until 1.0.8.9034, clip clipped the unit predictions (now clip_units). A script that still passes clip = TRUE or
  # bounds with that meaning now clips the area estimates instead, so it is told for one release.
  if (!missing(clip) && (isTRUE(clip) || is.numeric(clip)))
    warning("megb(): clip now clips the area estimates (default \"auto\"). Until povmap 1.0.8.9034 it clipped ",
            "the unit predictions, which is now clip_units. If this call meant the unit-level clip, pass ",
            "clip_units = ", if (isTRUE(clip)) "TRUE" else deparse(clip), " instead. This warning will be removed in the next release.",
            call. = FALSE)
  if (!is.null(em_tol) && (!is.numeric(em_tol) || length(em_tol) != 1L || is.na(em_tol) || em_tol <= 0))
    stop("em_tol must be a positive number.")
  if (!is.logical(tune) || length(tune) != 1L || is.na(tune))
    stop("tune must be TRUE or FALSE.")
  if (!is.null(tune_cores) && (!is.numeric(tune_cores) || length(tune_cores) != 1L ||
                               is.na(tune_cores) || tune_cores < 1 || tune_cores != round(tune_cores)))
    stop("tune_cores must be a whole number of at least 1.")
  if (!is.logical(perturb_benchmark) || length(perturb_benchmark) != 1L || is.na(perturb_benchmark))
    stop("perturb_benchmark must be TRUE or FALSE.")
  if (perturb_benchmark) {
    if (is.null(benchmark) || is.null(benchmark_level) || !mse)
      stop("perturb_benchmark = TRUE needs a benchmark, a benchmark_level and mse = TRUE.")
    if (is.null(benchmark_target_se))
      stop("perturb_benchmark = TRUE needs benchmark_target_se, a named vector of the standard errors of the benchmark targets, keyed by benchmark_level group.")
  }
  if (bench_target == "truth") {
    if (perturb_benchmark)
      stop("bench_target = \"truth\" already draws the target error (it replaces perturb_benchmark); set perturb_benchmark = FALSE.")
    if (is.null(benchmark_level))
      stop("bench_target = \"truth\" (the default) needs a benchmark_level. Set bench_target = \"fixed\" to treat the target as known.")
    if (is.null(benchmark_target_se))
      stop("bench_target = \"truth\" (the default) needs benchmark_target_se, a named vector of the standard errors of the benchmark targets, keyed by benchmark_level group. Use 0 for a target known exactly, with allow_zero_benchmark_se = TRUE.")
    if (is.null(pop_weights))
      stop("bench_target = \"truth\" (the default) needs pop_weights: the simulated truth of a benchmark group is aggregated with the weights the benchmark uses.")
  }
  # Fold-model prediction (predict_sampled = "crossfit", predict_unsampled =
  # "foldmean"; the defaults from povmap 1.0.1) needs the lightgbm or xgboost engine, folds of
  # whole domains and, with mse = TRUE, a bootstrap that refits it
  # ("leaves_only" or "full"). NULL means: the fold-model setting where it applies,
  # otherwise "full" with a message. An explicit request it cannot honour is an error.
  .fold_why <- c(if (!.megb_fm_engine(gbm_engine)) "gbm_engine is not \"lightgbm\" or \"xgboost\"",
                 if (cv_folds != "domain") "cv_folds is not \"domain\"",
                 if (mse && bootstrap_refit == "lmm_only") "bootstrap_refit = \"lmm_only\" has no fold-model bootstrap")
  .resolve <- function(x, arg, alt) {
    if (is.null(x)) {
      if (!length(.fold_why)) return(alt)
      message("megb: ", arg, " = \"full\" because ", paste(.fold_why, collapse = " and "), ".")
      return("full")
    }
    x <- match.arg(x, c("full", alt))
    if (x == alt && length(.fold_why))
      stop(arg, " = \"", alt, "\" is not available: ", paste(.fold_why, collapse = " and "), ".")
    x
  }
  predict_sampled   <- .resolve(predict_sampled, "predict_sampled", "crossfit")
  predict_unsampled <- .resolve(predict_unsampled, "predict_unsampled", "foldmean")
  .fold_pred <- predict_sampled == "crossfit" || predict_unsampled == "foldmean"
  # boot_synthetic: the synthetic prediction of a sampled area must be the held-out (cross-fitted) one, as in MEGB_BOOT_FIX_PREREG_v8_final.md
  if (boot_synthetic && !identical(predict_sampled, "crossfit"))
    stop("boot_synthetic = TRUE needs predict_sampled = \"crossfit\" (the synthetic prediction of a sampled area is its cross-fitted one).")

  # Local %||% so the diagnostic message below isn't fragile to NULLs.
  `%||%` <- function(a, b) if (is.null(a)) b else a

  if (!is.null(cpus)) bootstrap_cores <- cpus

  if (is.null(benchmark_weights) && !is.null(smp_weights))
    benchmark_weights <- smp_weights

  # ── 1. Framework ─────────────────────────────────────────────────────────────
  .require_fastmegb()
  fwk <- framework_megb(
    fixed             = fixed,
    smp_data          = smp_data,
    pop_data          = pop_data,
    smp_weights       = smp_weights,
    pop_weights       = pop_weights,
    domains           = domains,
    transformation    = transformation,
    conf_level        = conf_level,
    na.rm             = na.rm,
    benchmark_weights = benchmark_weights
  )

  # ── 1b. Local benchmark helper ────────────────────────────────────────────────
  # Route through benchmark_xgb_level for level-based benchmarking so megb
  # supports the same benchmark_type set as xgb (notably "logit_raking",
  # which benchmark_ebp_level does not implement and would silently return
  # all-NA Mean_bench).
  add_benchmark_megb <- function(x, benchmark_level, fwk, fixed,
                                 benchmark, benchmark_type, domain_labels = NULL, .cache = NULL,
                                 boundary = "agresti_coull") {
    # Carry the domain labels so benchmark_xgb_level matches the estimates to domains by name (it refuses unlabelled
    # estimates). Every caller passes them: the point estimate and each bootstrap replicate (benchmark_fn).
    point_estim       <- if (!is.null(domain_labels))
                           list(ind = data.frame(Mean = x, Domain = domain_labels,
                                                 stringsAsFactors = FALSE))
                         else list(ind = data.frame(Mean = x))
    # A data.frame target (columns benchmark_level and Mean) goes in as a named numeric vector. benchmark_xgb_level
    # treats any non-numeric benchmark as internal, so the data.frame was ignored (as benchmark_fn already notes).
    if (is.data.frame(benchmark) && !is.null(benchmark_level))
      benchmark <- stats::setNames(as.numeric(benchmark[["Mean"]]), as.character(benchmark[[benchmark_level]]))
    if (is.null(benchmark_level)) {
      point_estim$ind <- benchmark_ebp_national(
        point_estim    = point_estim,
        framework      = fwk,
        fixed          = fixed,
        benchmark      = benchmark,
        benchmark_type = benchmark_type)
    } else {
      point_estim$ind <- benchmark_xgb_level(
        point_estim     = point_estim,
        framework       = fwk,
        fixed           = fixed,
        benchmark       = benchmark,
        benchmark_type  = benchmark_type,
        benchmark_level = benchmark_level,
        .cache          = .cache,
        boundary        = boundary)
    }
    point_estim$ind$Mean_bench
  }
  # Lean env: only package functions needed, no local-scope capture
  environment(add_benchmark_megb) <- getNamespace("povmap")

  bench_target_dist <- .megb_resolve_target_dist(bench_target_dist, dist_explicit, drawn = TRUE, y = fwk$Y_smp,
    targets = if (is.data.frame(benchmark)) as.numeric(benchmark[["Mean"]]) else if (is.numeric(benchmark)) as.numeric(benchmark))

  # ── 2. Transformation functions ───────────────────────────────────────────────
  if (transformation == "arcsin") {
    transform_outcome      <- arcsin_transform
    back_transform_outcome <- arcsin_transform_back
  } else if (transformation == "log") {
    transform_outcome      <- log_transform
    back_transform_outcome <- log_transform_back
  } else if (transformation == "log.shift") {
    ls_lambda              <- if (min(fwk$Y_smp) <= 0) abs(min(fwk$Y_smp)) + 1 else 0
    transform_outcome      <- function(y) list(y = log(y + ls_lambda), shift = NULL)
    back_transform_outcome <- function(y) exp(y) - ls_lambda
  } else if (transformation == "logistic") {
    transform_outcome      <- logit_transform_epsilon
    back_transform_outcome <- logit_transform_back
  } else if (transformation == "poisson") {
    if (min(fwk$Y_smp) < 0)
      stop("Outcome must be non-negative when using the poisson transformation")
    transform_outcome      <- poisson_transform
    back_transform_outcome <- poisson_transform_back
  } else {
    transform_outcome      <- no_transform
    back_transform_outcome <- no_transform_back
  }

  # ── 3. Transform outcome ──────────────────────────────────────────────────────
  Y_smp_t <- transform_outcome(fwk$Y_smp)$y

  # ── 4. Prepare data for MEGB::megb ───────────────────────────────────────────
  # Domain must be a factor; align factor levels across sample and population
  all_levels <- union(
    as.character(unique(fwk$smp_data[[domains]])),
    as.character(unique(fwk$pop_data[[domains]]))
  )

  smp_megb           <- fwk$smp_data[, c(domains, fwk$covariates), drop = FALSE]
  smp_megb[[domains]] <- factor(smp_megb[[domains]], levels = all_levels)

  pop_megb           <- fwk$pop_data[, c(domains, fwk$covariates), drop = FALSE]
  pop_megb[[domains]] <- factor(pop_megb[[domains]], levels = all_levels)

  X_smp <- smp_megb[, fwk$covariates, drop = FALSE]

  # ── 5. Fit MEGB model (MSE computed separately below after corrected_bt is known)
  megb_fit <- megb_em(
    Y               = Y_smp_t,
    X               = X_smp,
    dom_name        = domains,
    smp_data        = smp_megb,
    pop_data        = pop_megb,
    gradient_params = gradient_params,
    na.rm           = FALSE,
    seed            = seed,
    mse             = FALSE,
    gbm_engine      = gbm_engine,
    smp_weights_vec = fwk$smp_weights_vec,
    cv_folds        = cv_folds,
    early_stopping  = early_stopping,
    predict_sampled = predict_sampled,
    predict_unsampled = predict_unsampled,
    cv_nfold        = cv_nfold,
    # the leaves_only bootstrap re-estimates the random effects from the fold
    # models' out-of-fold residuals, as the point estimate does
    keep_fold_models = mse && bootstrap_refit == "leaves_only" && .megb_fm_engine(gbm_engine),
    em_maxit        = em_maxit,
    em_tol          = em_tol,
    em_stop         = em_stop,
    em_combine      = em_combine,
    tune            = tune,
    tune_grid       = tune_grid,
    tune_cores      = tune_cores,
    n_bag           = n_bag,
    tune_bags       = tune_bags,
    ...
  )

  # ── 5b. Jensen-corrected back-transformation ─────────────────────────────────
  # E[g^{-1}(hat_t + e)] > g^{-1}(hat_t) for convex g^{-1}. We correct using
  # the MEGB-estimated error variance sigma2_e. Analytical formulae follow
  # expected_untransformed_mean() in point_estimation.R (exact
  # E[sin^2] formula for arcsin; exact lognormal formula for log/log.shift/poisson).
  sigma2_e <- tryCatch({
    err_sd <- megb_fit$megb_model$error_sd
    if (!is.null(err_sd) && !is.na(err_sd) && err_sd > 0) err_sd^2 else 0
  }, error = function(e) 0)

  # Jensen-corrected back-transformation (adds the random effect's conditional variance to sigma2_e)
  corrected_bt <- .megb_make_corrected_bt(sigma2_e, transformation,
    if (transformation == "log.shift") ls_lambda else NULL,
    arcsin_plain = arcsin_backtransform == "plain")
  # Marks the identity back-transform, the one case in which the leaves_only
  # bootstrap may aggregate from leaf values (povmap.leaves_only.leaf_aggregate).
  attr(corrected_bt, "identity") <- identical(transformation, "no")
  # The point estimate's back-transformation. errors = "empirical" smears the fastmegb fit's rescaled
  # out-of-fold residuals (Duan 1983); the bootstrap keeps corrected_bt, because it draws normal errors.
  point_bt <- .megb_point_bt(corrected_bt, errors, transformation,
    smear = tryCatch(megb_fit$megb_model$megb_fit$smear, error = function(e) NULL),
    ls_lambda = if (transformation == "log.shift") ls_lambda else NULL,
    arcsin_plain = arcsin_backtransform == "plain")

  # ── 5c. Clipping ─────────────────────────────────────────────────────────────
  # Opt-in: the unit predictions are clipped before the domain means, in the point estimate and (through
  # corrected_bt) in the bootstrap's estimates and truth.
  if (!is.null(clip_bounds)) {
    corrected_bt <- .megb_clip_bt(corrected_bt, clip_bounds)
    point_bt     <- .megb_clip_bt(point_bt, clip_bounds)
  }

  # ── 6. Back-transform unit predictions and aggregate to domain level ──────────
  unit_preds_pop      <- megb_fit$unit_preds_all       # columns: unit_preds, dom_name
  # conditional random-effect variances: from the fastmegb package fit (averaged over
  # the EM iterates the prediction averages over), or from the random-effect fit
  .megb_re_src <- if (!is.null(megb_fit$megb_model$megb_fit)) megb_fit$megb_model$megb_fit
                  else megb_fit$megb_model$effect_model
  # Conditional variance of each domain's random effect (sigma_b^2 for unsampled domains,
  # the BLUP's prediction variance for sampled ones), from the same lmer fit that predicts
  # the random effect; added to sigma2_e in the back-transformation.
  re_cv_dom <- .megb_re_var(corrected_bt, .megb_re_src, all_levels)
  re_cv_row <- as.numeric(re_cv_dom[match(as.character(unit_preds_pop$dom_name), all_levels)])
  unit_preds_pop$hat  <- point_bt(unit_preds_pop$unit_preds, re_cv_row)
  clipped <- c(below = 0L, above = 0L)
  if (!is.null(clip_bounds)) {
    raw_hat <- attr(point_bt, "unclipped")(unit_preds_pop$unit_preds, re_cv_row)
    clipped <- c(below = sum(raw_hat < clip_bounds[1], na.rm = TRUE),
                 above = sum(raw_hat > clip_bounds[2], na.rm = TRUE))
    rm(raw_hat)
  }

  if (!is.null(pop_weights)) {
    pw           <- fwk$pop_weights_vec                # same row order as pop_megb
    domain_means <- tapply(unit_preds_pop$hat * pw, unit_preds_pop$dom_name, sum) /
                    tapply(pw,                   unit_preds_pop$dom_name, sum)
  } else {
    domain_means <- tapply(unit_preds_pop$hat, unit_preds_pop$dom_name, mean)
  }

  ind <- data.frame(
    Domain = names(domain_means),
    Mean   = as.numeric(domain_means),
    stringsAsFactors = FALSE
  )

  # ── Benchmark key-alignment fix ───────────────────────────────────────────────
  # benchmark_xgb_level() positionally zips point_estim$ind$Mean against
  # unique(pop_data[[domains]]) (and the per-domain population weights). megb builds
  # `ind` via tapply(), which orders domains ALPHABETICALLY; pop_data is in
  # first-appearance order. When the two differ, every misplaced territory is raked
  # under the wrong benchmark-level target, silently corrupting the benchmarked
  # estimates (observed: ~90% of territories mis-assigned, with non-monotone
  # within-level redistribution and spurious zeros). xgb is unaffected because it
  # builds `ind` in pop_data order natively. Reorder `ind` to pop_data's domain
  # order so the positional contract holds; the assertion in benchmark_xgb_level
  # turns any residual mismatch into a loud error rather than silent corruption.
  .pop_dom_order <- as.character(unique(fwk$pop_data[[domains]]))
  ind <- ind[match(.pop_dom_order, as.character(ind$Domain)), , drop = FALSE]
  rownames(ind) <- NULL

  # predict_sampled = "crossfit": ind$Mean is cross-fitted. The same fit's
  # estimates with the full booster for every domain (Mean_full, what
  # predict_sampled = "full" returns) and with unsampled domains predicted by the
  # mean of the fold models (Mean_foldmean) are aggregated identically.
  crossfit_out <- NULL
  if (.fold_pred) {
    .agg <- function(u) {
      h <- point_bt(u, re_cv_row)
      m <- if (!is.null(pop_weights))
             tapply(h * fwk$pop_weights_vec, unit_preds_pop$dom_name, sum) /
             tapply(fwk$pop_weights_vec,     unit_preds_pop$dom_name, sum)
           else tapply(h, unit_preds_pop$dom_name, mean)
      as.numeric(m[match(ind$Domain, names(m))])
    }
    cf <- megb_fit$crossfit
    sampled <- ind$Domain %in% names(cf$fold_of_domain)
    crossfit_out <- list(
      ind = data.frame(Domain = ind$Domain, sampled = sampled,
                       fold = unname(cf$fold_of_domain[ind$Domain]),
                       Mean = ind$Mean, Mean_full = .agg(cf$unit_preds_full),
                       Mean_crossfit = .agg(cf$unit_preds_crossfit),
                       Mean_foldmean = .agg(cf$unit_preds_foldmean),
                       stringsAsFactors = FALSE),
      oof_max_abs_diff = cf$oof_max_abs_diff
    )
  }

  # ── 6b. Benchmarking of point estimates ───────────────────────────────────────
  ind_bench <- NULL
  if (!is.null(benchmark)) {
    .bd_env <- if (bench_boundary != "agresti_coull" && identical(benchmark_type, "logit_raking")) list2env(list(record_boundary = TRUE), parent = emptyenv())   # collects the groups with a target of exactly 0 or 1
    bench_vals <- add_benchmark_megb(
      x               = ind$Mean,
      domain_labels   = ind$Domain,
      benchmark_level = benchmark_level,
      fwk             = fwk,
      fixed           = fixed,
      benchmark       = benchmark,
      benchmark_type  = benchmark_type,
      .cache          = .bd_env,
      boundary        = bench_boundary
    )
    # Guard against silent benchmark failures (unsupported benchmark_type,
    # missing benchmark_level column, etc.) which previously surfaced as
    # all-empty Mean_bench / Var_bench / Lower_bench columns in write.excel.
    if (is.null(bench_vals) || length(bench_vals) != length(ind$Mean) ||
        all(is.na(bench_vals))) {
      stop(sprintf(
        "Benchmarking returned %s. Common causes: benchmark_type '%s' is not supported by the level-benchmarker (supported: 'ratio', 'ratio_bound', 'ratio_complement', 'logit_raking'); benchmark_level '%s' missing from smp_data or pop_data; or fixed[2] '%s' missing from smp_data.",
        if (is.null(bench_vals)) "NULL"
          else if (all(is.na(bench_vals))) "all-NA"
          else paste0("length ", length(bench_vals),
                      " (expected ", length(ind$Mean), ")"),
        as.character(benchmark_type),
        as.character(benchmark_level),
        as.character(fixed[[2]])
      ))
    }
    ind_bench <- data.frame(
      Domain = ind$Domain,
      Mean   = bench_vals,
      stringsAsFactors = FALSE
    )
  }

  # ── 6b'. Clipping of the area estimates (clip, default "auto") ──────────────────
  # On the original scale, after the back-transformation and after the benchmark, which acts on the unclipped
  # estimates. The range comes from the support of the outcome (see .resolve_clip_range). The replicates of the
  # bootstrap are clipped the same way after it (section 6e'), and the interval bounds in section 7.
  area_clip <- .resolve_clip_range(clip, fwk$Y_smp, "clip")
  clip_info <- NULL
  if (!is.null(area_clip)) {
    clip_raw <- list(Mean = ind$Mean)
    if (!is.null(ind_bench)) clip_raw$Mean_bench <- ind_bench$Mean
    clip_info <- list(setting = clip, bounds = area_clip, areas = .clip_table(clip_raw, area_clip))
    ind$Mean <- .clip_values(ind$Mean, area_clip)
    if (!is.null(ind_bench)) {
      ind_bench$Mean <- .clip_values(ind_bench$Mean, area_clip)
      clip_info$bench_gap <- .clip_bench_gap(ind_bench$Domain, clip_raw$Mean_bench, ind_bench$Mean, fwk, benchmark_level)
    }
    .clip_message("megb", clip_info$areas, area_clip)
    rm(clip_raw)
  }

  # ── 6c. Build benchmark_fn closure for the bootstrap ─────────────────────────
  # When bench_target = "fixed" AND benchmark is character (internal), we
  # precompute the target ONCE from the observed survey using the same
  # survey-weighted-mean formula benchmark_xgb_level applies for internal
  # benchmarking. The closure then uses this fixed value instead of
  # recomputing from boot_smp_data$y_star each iteration, yielding a
  # conditional bench variance Var(theta_hat_bench | target = observed)
  # rather than the unconditional one that double-counts survey sampling
  # uncertainty on the target side.
  fixed_bm_val <- NULL
  if (!is.null(benchmark) && mse && bench_target == "fixed" &&
      !is.numeric(benchmark) && !is.data.frame(benchmark)) {
    bench_w_var <- if (!is.null(fwk$benchmark_weights)) fwk$benchmark_weights
                   else fwk$smp_weights
    if (!is.null(benchmark_level)) {
      grp_obs   <- fwk$smp_data[[benchmark_level]]
      y_obs     <- fwk$Y_smp
      w_obs     <- if (!is.null(bench_w_var)) fwk$smp_data[[bench_w_var]]
                   else rep(1, length(y_obs))
      lev_means <- tapply(seq_along(y_obs), grp_obs, function(idx)
        sum(y_obs[idx] * w_obs[idx]) / sum(w_obs[idx]))
      df <- data.frame(as.character(names(lev_means)),
                       as.numeric(lev_means),
                       stringsAsFactors = FALSE)
      names(df) <- c(benchmark_level, "Mean")
      fixed_bm_val <- df
    } else {
      # National-level internal benchmarking: scalar target.
      w_obs <- if (!is.null(bench_w_var)) fwk$smp_data[[bench_w_var]]
               else rep(1, length(fwk$Y_smp))
      fixed_bm_val <- c(Mean = sum(fwk$Y_smp * w_obs) / sum(w_obs))
    }
  }

  if (!is.null(benchmark) && mse) {
    # Use a lean captured environment: explicit values only, parent = package ns.
    # This prevents serialising the full megb() scope to each parallel worker.
    # domain_labels: the domain of each element of est_orig, in the order of est_orig. Required: the benchmark matches the
    # replicate's estimates to benchmark groups by these names (povmap <= 1.0.6 assumed the first-appearance order of
    # pop_data, which differs from the order of est_orig, so replicates were benchmarked under another domain's group).
    benchmark_fn <- function(est_orig, boot_smp_data, domain_labels) {
      if (missing(domain_labels) || is.null(domain_labels) || length(domain_labels) != length(est_orig))
        stop("benchmark_fn: domain_labels (one per element of est_orig) are required.")
      # Branch order: the replicate's own target (bench_target = "truth") → explicit
      # user-supplied target → precomputed fixed target (internal + bench_target = "fixed").
      bm_val <- if (!is.null(attr(boot_smp_data, "bm_target"))) {
        attr(boot_smp_data, "bm_target")   # bench_target = "truth": this replicate's own target
      } else if (is.numeric(.bm) || is.data.frame(.bm)) {
        .bm
      } else if (!is.null(.fixed_bm)) {
        .fixed_bm
      } else {
        stop("benchmark_fn: no benchmark target for the replicate.")
      }
      # benchmark_xgb_level discards non-numeric benchmark inputs and instead
      # recomputes from framework$smp_data (because of an `if (!is.numeric)`
      # branch upstream). For a data.frame target like our precomputed
      # .fixed_bm or the per-iteration random target above, that means our
      # value would be silently ignored. Convert to a named numeric vector,
      # which goes through the branch that actually uses the input.
      if (is.data.frame(bm_val) && !is.null(.bm_level)) {
        bm_val <- stats::setNames(as.numeric(bm_val[["Mean"]]),
                                  as.character(bm_val[[.bm_level]]))
      }
      .add_bm(
        x               = est_orig,
        domain_labels   = as.character(domain_labels),
        benchmark_level = .bm_level,
        fwk             = .fwk,
        fixed           = .fixed,
        benchmark       = bm_val,
        benchmark_type  = .bm_type,
        .cache          = .bm_cache,
        boundary        = .boundary
      )
    }
    # What the workers receive: the framework without the census columns benchmark_fn never reads, and the formula
    # without the environment it was written in (the whole megb() frame). Neither changes any number.
    fixed_lean <- fixed
    if (inherits(fixed_lean, "formula")) environment(fixed_lean) <- globalenv()
    environment(benchmark_fn) <- list2env(
      list(
        .bm       = benchmark,
        .bm_level = benchmark_level,
        .bm_type  = benchmark_type,
        .boundary = bench_boundary,
        .bm_w_var = if (!is.null(fwk$benchmark_weights)) fwk$benchmark_weights
                    else fwk$smp_weights,
        .fwk      = .megb_lean_framework(fwk, benchmark_level),
        .fixed    = fixed_lean,
        # y_star = gb + u* + e* already contains the unit error draw e*, like the observed y the
        # fixed target uses, so it takes the plain back-transform (sigma2_e = 0): no Jensen correction.
        .corr_bt  = .megb_make_corrected_bt(0, transformation,
                                            if (transformation == "log.shift") ls_lambda else NULL,
                                            arcsin_plain = arcsin_backtransform == "plain"),
        .add_bm   = add_benchmark_megb,
        .bm_cache = new.env(parent = emptyenv()),   # domain list and crosswalk of the replicates' benchmark, filled on the first call
        .fixed_bm = fixed_bm_val
      ),
      parent = getNamespace("povmap")
    )
  } else {
    benchmark_fn <- NULL
  }

  # ── 6d. Parametric bootstrap MSE (now that corrected_bt/benchmark_fn are ready)
  # pop_data_proc / smp_data are one-hot encoded and lack the benchmark_level
  # column. Re-attach it from fwk$pop_data and fwk$smp_data so the bootstrap
  # samples (now derived from smp_data, not a pop subsample) carry it through
  # to benchmark_fn, which calls tapply(y_bt, boot_smp_data[[bm_level]], ...).
  boot_pop_data <- megb_fit$pop_data_proc
  boot_smp_data <- megb_fit$inp_smp_data$smp_data
  if (!is.null(benchmark_level) && mse) {
    if (!benchmark_level %in% colnames(boot_pop_data)) {
      bm_pop <- fwk$pop_data[[benchmark_level]]
      if (!is.null(bm_pop) && length(bm_pop) == nrow(boot_pop_data))
        boot_pop_data[[benchmark_level]] <- bm_pop
      else
        warning("benchmark_level '", benchmark_level,
                "' not found in pop_data or row count mismatch - ",
                "benchmarked bootstrap MSE will be skipped.")
    }
    if (!benchmark_level %in% colnames(boot_smp_data)) {
      bm_smp <- fwk$smp_data[[benchmark_level]]
      if (!is.null(bm_smp) && length(bm_smp) == nrow(boot_smp_data))
        boot_smp_data[[benchmark_level]] <- bm_smp
      else
        warning("benchmark_level '", benchmark_level,
                "' not found in smp_data or row count mismatch - ",
                "benchmarked bootstrap MSE will be skipped.")
    }
  }

  # Benchmark groups without a target (no sampled unit under internal benchmarking, or no finite value in a supplied
  # target): their domains are not benchmarked in the point estimate, so the bootstrap leaves them unbenchmarked too.
  bm_target_groups <- NULL
  if (!is.null(benchmark) && !is.null(benchmark_level) && mse) {
    bm_target_groups <- .megb_bench_target_groups(benchmark, fwk, benchmark_level, fixed)
    bm_untargeted <- setdiff(unique(as.character(stats::na.omit(fwk$pop_data[[benchmark_level]]))), bm_target_groups)
    if (length(bm_untargeted))
      message(sprintf("Benchmarking: %d benchmark group(s) have no target and are not benchmarked: %s",
                      length(bm_untargeted), paste(utils::head(sort(bm_untargeted), 10), collapse = ", ")))
  }

  # bench_target = "truth": the group of each domain, its population total (the weight benchmark_xgb_level aggregates the
  # estimate with) and the B x G draws of the target error, made once before the bootstrap from a stream of their own.
  bench_star <- NULL
  if (bench_target == "truth" && mse) {
    dom_lab   <- as.character(fwk$pop_data[[domains]])
    dom_u     <- .megb_sort(unique(dom_lab))   # sorted, not first-appearance: the draws are assigned to groups in this order, so they must not depend on the row order of pop_data (as in .megb_perturb_bench)
    dom_group <- stats::setNames(as.character(fwk$pop_data[[benchmark_level]][match(dom_u, dom_lab)]), dom_u)
    dom_w     <- tapply(as.numeric(fwk$pop_data[[fwk$pop_weights]]), dom_lab, sum)
    # Only the groups with a target in the real fit get a replicate target. benchmark_xgb_level leaves the others
    # unbenchmarked in the replicates as in the point estimate, and they need no standard error.
    bm_groups <- unique(dom_group[!is.na(dom_group)])
    bm_groups <- bm_groups[bm_groups %in% bm_target_groups]
    bm_err    <- .megb_bench_draws(benchmark_target_se, bm_groups, B, seed,
                                   allow_zero_benchmark_se, "bench_target = \"truth\"")
    bm_draws  <- bm_err$draws
    bm_bounds <- .megb_bench_bounds(transformation)
    bench_star <- list(dom_group = dom_group, dom_w = stats::setNames(as.numeric(dom_w), names(dom_w)),
                       draws = bm_draws, lo = bm_bounds[["lo"]], hi = bm_bounds[["hi"]],
                       dist = bench_target_dist, se = bm_err$se)
  }

  mse_estimated <- NULL
  if (mse) {
    message("Bootstrap with ", B, " iterations has started")
    # Attach weights as a column on boot_smp_data to guarantee row alignment.
    # fwk$smp_weights_vec was built from fwk$smp_data, but boot_smp_data
    # (= megb_fit$inp_smp_data$smp_data) may have a different row count or
    # ordering after framework + megb_em processing. Pulling weights from a
    # column ensures they always match the smp_data rows downstream consumers
    # iterate over.
    if (!is.null(fwk$smp_weights_vec)) {
      if (length(fwk$smp_weights_vec) == nrow(boot_smp_data)) {
        boot_smp_data$.megb_w <- as.numeric(fwk$smp_weights_vec)
      } else {
        warning("smp_weights_vec length (", length(fwk$smp_weights_vec),
                ") does not match boot_smp_data row count (",
                nrow(boot_smp_data), "). Falling back to unweighted bootstrap.")
        boot_smp_data$.megb_w <- NULL
      }
    }
    # boot_truth = "ea": the rows' noise variances and EA ids travel as columns, like the weights above.
    # EA ids become integer codes, so the bootstrap refits never see a character column.
    if (boot_truth == "ea") {
      .ea_cols <- .megb_ea_columns(fwk, ea_noise_var, ea_id, nrow(boot_smp_data), nrow(boot_pop_data),
                                   ea_size = ea_size, pop_weights = pop_weights, ea_count = ea_count)
      boot_smp_data$.megb_ea_s2 <- .ea_cols$smp_s2
      boot_smp_data$.megb_ea_id <- .ea_cols$smp_id
      boot_pop_data$.megb_ea_id <- .ea_cols$pop_id
      boot_pop_data$.megb_ea_m  <- .ea_cols$pop_m   # ea_size: the EAs of each row's unit (NULL leaves no column)
    }
    if (boot_var_model == "predicted" && !bvm_explicit) {
      bvm_why <- if (any(megb_fit$inp_smp_data$target_var < 0, na.rm = TRUE)) "the outcome has negative values"
        else if (all(boot_smp_data$.megb_ea_s2 == 0)) "ea_noise_var is 0 (household-level data), where this has not been tested"
      if (!is.null(bvm_why)) {
        .megb_var_fallback(bvm_why)
        boot_var_model <- "constant"
      }
    }
    # uncertainty = "simulation": the PSU ids travel as a column too.
    if (!is.null(psu)) {
      if (nrow(fwk$smp_data) != nrow(boot_smp_data))
        stop("psu: the sample rows of the fit do not line up with the input rows.")
      boot_smp_data$.megb_psu <- fwk$smp_data[[psu]]
    }
    mse_estimated <- mse_megb(
      Y                      = megb_fit$inp_smp_data$target_var,
      X                      = megb_fit$X_proc,
      dom_name               = domains,
      smp_data               = boot_smp_data,
      model                  = megb_fit$megb_model,
      error_sd               = megb_fit$megb_model$error_sd,
      pop_data               = boot_pop_data,
      B                      = B,
      initial_random_effects = 0,
      ErrorTolerance         = em_tol,
      MaxIterations          = em_maxit,
      cov_names              = megb_fit$cov_names_proc,
      gradient_params        = megb_fit$gradient_params,   # with defaults filled in (NULL failed in the full refit)
      formula_random_effects = megb_fit$formula_random_effects,
      bootstrap_cores        = bootstrap_cores,
      seed                   = seed,
      gbm_engine             = gbm_engine,
      unit_pred_smp          = megb_fit$unit_pred_smp,
      gb_smp                 = megb_fit$gb_smp,
      unit_preds             = megb_fit$unit_preds_all,
      bootstrap_refit        = bootstrap_refit,
      corrected_bt           = corrected_bt,
      benchmark_fn           = benchmark_fn,
      smp_weights_col        = ".megb_w",
      weightedBS             = weightedBS,
      # Same per-cell population weights the point estimate aggregates with
      # (megb.R: domain_means = sum(hat*pw)/sum(pw) over pop cells). Passed so the
      # bootstrap's per-cell-then-aggregate domain means use identical weighting;
      # NULL reproduces the historical unweighted bootstrap aggregation.
      pop_weights_vec        = if (!is.null(pop_weights)) fwk$pop_weights_vec else NULL,
      cv_folds               = cv_folds,
      early_stopping         = early_stopping,
      cv_nfold               = cv_nfold,
      fold_fit               = .megb_fold_fit(megb_fit$megb_model),
      predict_sampled        = predict_sampled,
      predict_unsampled      = predict_unsampled,
      bench_star             = bench_star,
      boot_area_var          = boot_area_var,
      boot_truth             = boot_truth,
      boot_var_model         = boot_var_model,
      ea_var                 = ea_var,
      boot_synthetic         = boot_synthetic,
      em_stop                = em_stop,
      em_combine             = em_combine,
      uncertainty            = uncertainty,
      psu                    = if (is.null(psu)) NULL else ".megb_psu",
      bag_bootstrap          = bag_bootstrap
    )
  }

  # ── 6e. Benchmark-target perturbation (perturb_benchmark = TRUE) ──────────────
  # As in xgb: after the bootstrap, add the pre-drawn target noise to the benchmarked replicates on the
  # model's transformed scale; the truth side is not perturbed.
  bm_perturbation <- NULL
  if (perturb_benchmark && !is.null(mse_estimated$tau_b_bench)) {
    mse_estimated <- .megb_perturb_bench(
      mse_estimated, benchmark_target_se = benchmark_target_se,
      allow_zero = allow_zero_benchmark_se, B = B, seed = seed,
      dom_group = .megb_keep_targeted(fwk$pop_data[[benchmark_level]][match(as.character(mse_estimated$MSE_estimates[[1]]),
                                                         as.character(fwk$pop_data[[domains]]))], bm_target_groups),
      transformation = transformation, transform_outcome = transform_outcome,
      back_transform_outcome = back_transform_outcome)
    bm_perturbation <- mse_estimated$benchmark_perturbation
  }

  # ── 6e'. Clipping of the replicates ──────────────────────────────────────────────
  # Each replicate (or simulation draw) is clipped as the point estimate is, after its own benchmark and any
  # target perturbation, so the MSE, variance and interval describe the clipped estimator. The truth is not
  # clipped. clip$replicates counts the clipped replicate values, and the truth values outside the range.
  if (!is.null(area_clip) && !is.null(mse_estimated)) {
    rep_n <- function(m) { n <- .clip_count(m, area_clip); c(values = sum(!is.na(m)), n) }
    rc <- list()
    for (nm in c("tau_b_orig", "tau_b_bench", "tau_b_bench_unperturbed")) {
      if (!is.null(mse_estimated[[nm]])) {
        rc[[nm]] <- rep_n(mse_estimated[[nm]])
        mse_estimated[[nm]] <- .clip_values(mse_estimated[[nm]], area_clip)
      }
    }
    for (nm in c("tau_star_orig_unb", "tau_star_orig_bench"))
      if (!is.null(mse_estimated[[nm]])) rc[[paste0(nm, " (not clipped)")]] <- rep_n(mse_estimated[[nm]])
    if (!is.null(mse_estimated$simulation)) {
      for (nm in c("theta", "theta_bench")) {
        if (!is.null(mse_estimated$simulation[[nm]])) {
          rc[[paste0("simulation_", nm)]] <- rep_n(mse_estimated$simulation[[nm]])
          mse_estimated$simulation[[nm]] <- .clip_values(mse_estimated$simulation[[nm]], area_clip)
        }
      }
    }
    if (length(rc)) {
      clip_info$replicates <- data.frame(matrix = names(rc), values = vapply(rc, `[[`, 0, "values"),
                                         below = vapply(rc, `[[`, 0, "below"), above = vapply(rc, `[[`, 0, "above"),
                                         stringsAsFactors = FALSE)
      rownames(clip_info$replicates) <- NULL
    }
  }

  # Interval bounds are clipped too, once the benchmarked bounds are merged in (section 9b').
  clip_ci <- function(df) {
    if (is.null(area_clip) || is.null(df)) return(df)
    for (cl in intersect(c("Lower", "Upper", "Lower_bench", "Upper_bench"), names(df)))
      df[[cl]] <- .clip_values(df[[cl]], area_clip)
    df
  }

  # ── 7. MSE / variance and CI ─────────────────────────────────────────────────
  # mse_type = "mse" (default from 17 Dec 2026): the bootstrap MSE, the mean over the replicates of
  #   (estimate - truth)^2 on the reporting scale. mse_type = "var": the variance of those errors.
  # ci_type = "basic" (default with "var"): the basic bootstrap interval from the centred error quantiles.
  #   ci_type = "normal" (default with "mse"): estimate +/- z * sqrt(reported value).
  # Benchmarked values use the benchmarked replicates against the same truth.
  var_df       <- NULL
  ci_df        <- NULL
  var_bench_df <- NULL
  ci_bench_df  <- NULL

  if (mse && !is.null(mse_estimated$simulation)) {
    # ── 7-sim. uncertainty = "simulation": the draws are draws of the area mean given the sample. With
    # mse_type = "mse" (default) the reported value is the MSE, the mean squared deviation of the draws from the
    # point estimate (their variance plus the squared shift of their mean from the point estimate). With "var"
    # it is the variance of the draws, which leaves the shift out. The interval is the draws' percentile
    # interval (ci_type = "percentile", default) or the point estimate plus or minus z times the root of the
    # reported value (ci_type = "normal"). ──
    sim   <- mse_estimated$simulation
    alpha <- 1 - conf_level
    sim_tab <- function(est_df, draws) {
      est_df$Domain <- as.character(est_df$Domain)
      i <- match(est_df$Domain, as.character(sim$domains))
      dr <- draws[i, , drop = FALSE]
      m <- if (mse_type == "mse") rowMeans((dr - est_df$Mean)^2, na.rm = TRUE) else
        apply(dr, 1, stats::var, na.rm = TRUE)
      q <- function(z, pr) apply(z, 1, stats::quantile, probs = pr, na.rm = TRUE, names = FALSE)
      if (ci_type == "normal") {
        z_val <- stats::qnorm(1 - alpha / 2)
        lo <- est_df$Mean - z_val * sqrt(pmax(m, 0)); hi <- est_df$Mean + z_val * sqrt(pmax(m, 0))
      } else {
        lo <- q(dr, alpha / 2); hi <- q(dr, 1 - alpha / 2)
      }
      if (ci_scale == "logit") {
        eps <- 1e-4; lg <- function(p) stats::qlogis(pmin(pmax(p, eps), 1 - eps))
        lo <- stats::plogis(q(lg(dr), alpha / 2)); hi <- stats::plogis(q(lg(dr), 1 - alpha / 2))
      }
      list(var = data.frame(Domain = est_df$Domain, Mean = m, stringsAsFactors = FALSE),
           ci = data.frame(Domain = est_df$Domain, Lower = lo, Upper = hi, stringsAsFactors = FALSE),
           shift = rowMeans(dr, na.rm = TRUE) - est_df$Mean)
    }
    clamp_sim <- function(df) {
      y_obs <- fwk$Y_smp[is.finite(fwk$Y_smp)]
      if (ci_scale == "truncated" && length(y_obs)) {
        if (min(y_obs) >= 0) df$Lower <- pmax(df$Lower, 0)
        if (min(y_obs) >= 0 && max(y_obs) <= 1) df$Upper <- pmin(df$Upper, 1)
      }
      df
    }
    st <- sim_tab(ind, sim$theta)
    var_df <- st$var; ci_df <- clamp_sim(st$ci)
    sim$shift <- data.frame(Domain = var_df$Domain, Shift = st$shift, stringsAsFactors = FALSE)
    sim$var <- apply(sim$theta, 1, stats::var, na.rm = TRUE)
    if (!is.null(benchmark) && !is.null(ind_bench) && !is.null(sim$theta_bench)) {
      sb <- sim_tab(ind_bench, sim$theta_bench)
      var_bench_df <- sb$var; ci_bench_df <- clamp_sim(sb$ci)
    }
    mse_estimated$simulation <- sim
    mse_estimated$boot_ran_eff_sd_boot <- sqrt(sim$sigma_u2)
    mse_estimated$boot_error_sd <- sqrt(if (all(is.na(sim$sigma_e2))) sim$sigma_a2 else sim$sigma_e2)
  } else if (mse && !is.null(mse_estimated)) {

    alpha <- 1 - conf_level
    z_val <- qnorm(1 - alpha / 2)

    # Helper: clamp CIs to the valid outcome support for bounded transformations.
    clamp_ci <- function(df) {
      if (transformation %in% c("arcsin", "logistic")) {
        df$Lower <- pmax(df$Lower, 0); df$Upper <- pmin(df$Upper, 1)
      } else if (transformation %in% c("poisson", "log", "log.shift")) {
        df$Lower <- pmax(df$Lower, 0)
      }
      df
    }

    boot_domains <- as.character(mse_estimated$domains)

    # ci_scale (transformation "no" only; the bounded transformations clamp as above). "truncated" cuts the
    # interval at the bounds of the outcome: 0 and 1 for an outcome in [0, 1], 0 for a non-negative outcome.
    # Truncation never moves a bound past a possible truth, so coverage is unchanged. "logit" forms the basic
    # bootstrap interval from the errors on the logit scale, logit(estimate) - logit(truth), and maps it back.
    y_obs <- fwk$Y_smp[is.finite(fwk$Y_smp)]
    y_unit <- length(y_obs) > 0 && min(y_obs) >= 0 && max(y_obs) <= 1
    if (ci_scale == "logit" && transformation == "no" && !y_unit)
      stop("ci_scale = \"logit\" needs an outcome in [0, 1].")
    if (ci_scale == "truncated" && transformation == "no") {
      clamp_ci0 <- clamp_ci
      clamp_ci <- function(df) {
        df <- clamp_ci0(df)
        if (length(y_obs) && min(y_obs) >= 0) df$Lower <- pmax(df$Lower, 0)
        if (y_unit) df$Upper <- pmin(df$Upper, 1)
        df
      }
    }
    use_logit <- ci_scale == "logit" && transformation == "no"
    logit_ci <- function(est, boot, truth, idx) {
      eps <- 1e-4
      lg <- function(p) stats::qlogis(pmin(pmax(p, eps), 1 - eps))
      EL <- .megb_error_interval(lg(boot) - lg(truth), alpha)
      list(Lower = stats::plogis(lg(est) - EL$q_hi[idx]), Upper = stats::plogis(lg(est) - EL$q_lo[idx]))
    }

    # ── 7a. Unbenchmarked and 7b. benchmarked ──
    # The errors of the replicates on the reporting scale, each replicate's area estimate minus its bootstrap
    # truth (with boot_truth = "ea" the truth carries the J3 EA term). mse_type = "mse" (default) reports their
    # mean square, the bootstrap MSE, which includes the bootstrap bias. mse_type = "var" reports their
    # variance, which leaves the bootstrap bias out. ci_type = "normal" (default with "mse") is the estimate plus or minus
    # z times the root of the reported value. ci_type = "basic" is the basic bootstrap interval, the estimate
    # minus the upper and lower quantiles of the centred errors. NULL pairs basic with var, normal with mse. Both matrices of a pair are restricted to the
    # same kept replicates by mse_megb.
    uncert_tab <- function(est_df, boot, truth) {
      est_df$Domain <- as.character(est_df$Domain)
      i   <- match(est_df$Domain, boot_domains)
      err <- boot - truth
      EB  <- .megb_error_interval(err, alpha)
      m   <- if (mse_type == "mse") rowMeans(err^2, na.rm = TRUE)[i] else EB$var[i]
      if (ci_type == "normal") {
        lo <- est_df$Mean - z_val * sqrt(pmax(m, 0)); hi <- est_df$Mean + z_val * sqrt(pmax(m, 0))
      } else if (use_logit) {
        LC <- logit_ci(est_df$Mean, boot, truth, i); lo <- LC$Lower; hi <- LC$Upper
      } else {
        lo <- est_df$Mean - EB$q_hi[i]; hi <- est_df$Mean - EB$q_lo[i]
      }
      list(var = data.frame(Domain = est_df$Domain, Mean = m, stringsAsFactors = FALSE),
           ci  = clamp_ci(data.frame(Domain = est_df$Domain, Lower = lo, Upper = hi, stringsAsFactors = FALSE)))
    }

    ind$Domain <- as.character(ind$Domain)
    ut <- uncert_tab(ind, mse_estimated$tau_b_orig, mse_estimated$tau_star_orig_unb)
    var_df <- ut$var; ci_df <- ut$ci

    if (!is.null(benchmark) && !is.null(mse_estimated$tau_b_bench) &&
        !is.null(mse_estimated$tau_star_orig_bench) && ncol(mse_estimated$tau_b_bench) > 0L) {
      ind_bench$Domain <- as.character(ind_bench$Domain)
      ub <- uncert_tab(ind_bench, mse_estimated$tau_b_bench, mse_estimated$tau_star_orig_bench)
      var_bench_df <- ub$var; ci_bench_df <- ub$ci
    }
  }

  # Bootstrap bias of each area, the mean over the replicates of the estimate minus its bootstrap truth, on the
  # reporting scale, with its Monte Carlo standard error. mse_type = "mse" includes its square, and mse_type =
  # "var" leaves it out (the errors are centred), as does the basic interval. Returned in either case.
  boot_bias <- NULL
  if (mse && !is.null(mse_estimated) && !is.null(mse_estimated$tau_b_orig) &&
      !is.null(mse_estimated$tau_star_orig_unb)) {
    bias_tab <- function(err) {
      nb <- rowSums(is.finite(err))
      data.frame(bias = rowMeans(err, na.rm = TRUE),
                 se = apply(err, 1, stats::sd, na.rm = TRUE) / sqrt(pmax(nb, 1)))
    }
    bt <- bias_tab(mse_estimated$tau_b_orig - mse_estimated$tau_star_orig_unb)
    boot_bias <- data.frame(Domain = as.character(mse_estimated$domains), Bias = bt$bias, Bias_se = bt$se,
                            stringsAsFactors = FALSE)
    if (!is.null(mse_estimated$tau_b_bench) && !is.null(mse_estimated$tau_star_orig_bench) &&
        ncol(mse_estimated$tau_b_bench) > 0L) {
      bb <- bias_tab(mse_estimated$tau_b_bench - mse_estimated$tau_star_orig_bench)
      boot_bias$Bias_bench <- bb$bias; boot_bias$Bias_bench_se <- bb$se
    }
    if (!is.null(var_df)) {
      v <- var_df$Mean[match(boot_bias$Domain, var_df$Domain)]
      big <- is.finite(v) & v > 0 & boot_bias$Bias^2 > 0.25 * v
      if (mse_type == "var" && any(big))
        message(sprintf(paste0("Bootstrap bias: in %d of %d areas the squared bootstrap bias exceeds a quarter of the ",
                               "reported variance, which leaves it out. See boot_bias."), sum(big), sum(is.finite(v))))
    }
  }

  # Unperturbed benchmarked variance (var) or MSE (mse), kept next to the perturbed one as in xgb.
  var_bench_unpert_df <- NULL
  if (!is.null(mse_estimated$tau_b_bench_unperturbed)) {
    err0 <- mse_estimated$tau_b_bench_unperturbed - mse_estimated$tau_star_orig_bench
    v0   <- if (mse_type == "var") .megb_error_interval(err0, alpha)$var else rowMeans(err0^2, na.rm = TRUE)
    var_bench_unpert_df <- data.frame(Domain = as.character(mse_estimated$MSE_estimates[[1]]),
                                      Var_bench_unperturbed = as.numeric(v0), stringsAsFactors = FALSE)
  }

  # ── 8. Sample-level predictions (back-transformed) ───────────────────────────
  unit_pred_smp_bt <- corrected_bt(megb_fit$unit_pred_smp)
  yhat <- data.frame(
    obs_id = seq_along(unit_pred_smp_bt),
    hat    = as.numeric(unit_pred_smp_bt)
  )

  # Store in framework for summary use
  fwk$unit_pred_smp <- as.numeric(unit_pred_smp_bt)

  # ── 9. Model reference ────────────────────────────────────────────────────────
  # For lightgbm and xgboost: expose the booster so add_model_megb can compute importance
  if (.megb_fm_engine(gbm_engine)) {
    model_ref <- megb_fit$megb_model$boosting
  } else {
    model_ref <- megb_fit$megb_model
  }

  # ── 9b. Align result structure with xgb so shared write.excel/estimators logic works ──
  # xgb stores Mean_bench as a column in $ind, Var_bench in $var, Lower/Upper_bench in $CI.
  if (!is.null(ind_bench)) {
    ind <- merge(
      ind,
      data.frame(Domain = ind_bench$Domain, Mean_bench = ind_bench$Mean,
                 stringsAsFactors = FALSE),
      by = "Domain", all.x = TRUE
    )
  }
  if (!is.null(var_df) && !is.null(var_bench_df)) {
    var_df <- merge(
      var_df,
      data.frame(Domain = var_bench_df$Domain, Var_bench = var_bench_df$Mean,
                 stringsAsFactors = FALSE),
      by = "Domain", all.x = TRUE
    )
  }
  if (!is.null(ci_df) && !is.null(ci_bench_df)) {
    ci_bench_renamed <- ci_bench_df
    names(ci_bench_renamed)[names(ci_bench_renamed) == "Lower"] <- "Lower_bench"
    names(ci_bench_renamed)[names(ci_bench_renamed) == "Upper"] <- "Upper_bench"
    ci_df <- merge(ci_df, ci_bench_renamed, by = "Domain", all.x = TRUE)
  }

  ci_df <- clip_ci(ci_df)
  ci_bench_df <- clip_ci(ci_bench_df)   # the same bounds, also returned on their own as CI_bench
  # predict_sampled = "crossfit": the estimates of the crossfit table are reported estimates too
  if (!is.null(area_clip) && !is.null(crossfit_out$ind))
    for (cl in intersect(c("Mean", "Mean_full", "Mean_crossfit", "Mean_foldmean"), names(crossfit_out$ind)))
      crossfit_out$ind[[cl]] <- .clip_values(crossfit_out$ind[[cl]], area_clip)

  # ── 9b'. Out-of-range warning ─────────────────────────────────────────────────
  # Under transformation "no", an outcome that lies in [0, 1] is treated as a proportion. Estimates outside [0, 1]
  # are reported in a warning and left unchanged.
  if (transformation == "no") .megb_warn_out_of_range(ind, fwk$Y_smp, clipped = !is.null(clip_bounds))

  # ── 9c. Bootstrap diagnostics ────────────────────────────────────────────────
  # Surface boot_ran_eff_sd / boot_error_sd alongside their non-bootstrap
  # counterparts so the caller can diagnose pathologies like "the EM in each
  # bootstrap iteration collapses to ran_eff_sd ~ 0", which would inflate the
  # prediction-MSE summary by removing the refit's ability to recover u_d*.
  boot_diag <- NULL
  if (!is.null(mse_estimated)) {
    qsum <- function(x) {
      x <- x[is.finite(x)]
      if (length(x) == 0L) return(rep(NA_real_, 5L))
      as.numeric(quantile(x, probs = c(0, 0.25, 0.5, 0.75, 1), na.rm = TRUE))
    }
    boot_diag <- list(
      ran_eff_sd_orig    = megb_fit$megb_model$ran_eff_sd,
      error_sd_orig      = megb_fit$megb_model$error_sd,
      boot_ran_eff_sd    = mse_estimated$boot_ran_eff_sd_boot,
      boot_error_sd      = mse_estimated$boot_error_sd,
      boot_em_iterations = mse_estimated$boot_em_iterations,
      boot_ran_eff_sd_q  = qsum(mse_estimated$boot_ran_eff_sd_boot),
      boot_error_sd_q    = qsum(mse_estimated$boot_error_sd)
    )
    if (!is.null(mse_estimated$simulation)) {
      sm <- mse_estimated$simulation
      boot_diag$simulation <- list(replications = ncol(sm$theta), n_failed = sm$n_failed, domains = as.character(sm$domains),
                                   draws = sm$theta, draws_bench = sm$theta_bench, sigma_u2 = sm$sigma_u2,
                                   sigma_e2 = sm$sigma_e2, sigma_a2 = sm$sigma_a2, shift = sm$shift, var = sm$var)
    }
    # boot_area_var: mode, the moment estimator sigma_b2(MM) and the pool sizes
    boot_diag$boot_area_var <- mse_estimated$boot_area_mm
    # boot_synthetic = TRUE: the point fit's synthetic area prediction, the replicates' (reporting scale, unbenchmarked), their truth and the MSE of the
    # synthetic prediction per area; the input of megb_level_calibration() (MEGB_BOOT_FIX_PREREG_v8_final.md, option A)
    if (boot_synthetic && !is.null(mse_estimated$synth_boot_orig)) {
      sy_dom <- as.character(mse_estimated$domains)
      re_syn <- .megb_re_var(corrected_bt, .megb_re_src, rep(".synthetic.", nrow(unit_preds_pop)))
      h_syn  <- corrected_bt(unit_preds_pop$gb_pop, re_syn)
      sy_pt  <- if (!is.null(pop_weights)) tapply(h_syn * pw, unit_preds_pop$dom_name, sum) / tapply(pw, unit_preds_pop$dom_name, sum)
                else tapply(h_syn, unit_preds_pop$dom_name, mean)
      sy_truth <- mse_estimated$tau_star_orig_unb
      boot_diag$synthetic <- list(
        domains   = sy_dom,
        sampled   = sy_dom %in% as.character(unique(fwk$smp_data[[domains]])),
        point     = as.numeric(sy_pt[match(sy_dom, names(sy_pt))]),
        boot      = mse_estimated$synth_boot_orig,
        truth     = sy_truth,
        mse_synth = rowMeans((mse_estimated$synth_boot_orig - sy_truth)^2, na.rm = TRUE))
    }
    message(sprintf(
      "Bootstrap diagnostics: original ran_eff_sd = %.4f, error_sd = %.4f.\n  Bootstrap ran_eff_sd quartiles (min,Q1,Q2,Q3,max) = %s\n  Bootstrap error_sd   quartiles                  = %s\n  Frac bootstrap iters with ran_eff_sd < 1e-4 = %.2f",
      megb_fit$megb_model$ran_eff_sd %||% NA_real_,
      megb_fit$megb_model$error_sd   %||% NA_real_,
      paste(sprintf("%.4f", boot_diag$boot_ran_eff_sd_q), collapse = ", "),
      paste(sprintf("%.4f", boot_diag$boot_error_sd_q),   collapse = ", "),
      mean(boot_diag$boot_ran_eff_sd < 1e-4, na.rm = TRUE)
    ))
  }

  # ── 10. Assemble result ───────────────────────────────────────────────────────
  result <- list(
    ind            = ind,
    var            = var_df,
    CI             = ci_df,
    ind_bench      = ind_bench,
    var_bench      = var_bench_df,
    CI_bench       = ci_bench_df,
    yhat           = yhat,
    model          = model_ref,
    megb_model     = megb_fit$megb_model,
    gbm_engine     = gbm_engine,
    smp_data       = smp_data,
    out_call       = out_call,
    transformation = transformation,
    framework      = fwk,
    boot_diag      = boot_diag,
    predict_sampled = predict_sampled,
    predict_unsampled = predict_unsampled,
    cv_nfold       = cv_nfold,
    crossfit       = crossfit_out,
    boot_bias      = boot_bias
  )

  if (perturb_benchmark) {
    result$Var_bench_unperturbed <- var_bench_unpert_df
    result$benchmark_perturbation <- bm_perturbation
  }
  if (identical(transformation, "arcsin") && arcsin_backtransform == "plain") result$arcsin_backtransform <- "plain"
  result$errors <- attr(point_bt, "errors")
  result$clip_units <- clip_bounds
  result$clip <- clip_info
  if (!is.null(benchmark) && !is.null(.bd_env)) {
    result$bench_boundary <- bench_boundary
    result$bench_boundary_targets <- .bd_env$boundary   # NULL when no target is exactly 0 or 1
  }
  if (isTRUE(mse)) {
    result$boot_truth <- boot_truth; result$boot_var_model <- boot_var_model; result$uncertainty <- uncertainty
    result$mse_type <- mse_type; result$ci_type <- ci_type
  }
  result$n_clipped <- clipped
  if (!is.null(bench_star)) {
    result$bench_target <- "truth"
    result$benchmark_target_draws <- bench_star$draws   # B x G draws of the target error (N(0, SE_g^2)), by benchmark group
    if (bench_star$dist == "beta") {
      # The targets again, from the same truths and draws: the errors actually used replace the normal draws.
      ts <- function(draws, ...) .megb_target_star(mse_estimated$tau_star_orig, mse_estimated$domains, bench_star$dom_group,
                                                   bench_star$dom_w, draws, ...)
      tgt   <- ts(bench_star$draws, dist = "beta", se = bench_star$se)
      truth <- ts(bench_star$draws * 0)
      result$bench_target_dist <- "beta"
      result$benchmark_target_draws <- t(matrix(tgt - truth, nrow(tgt), dimnames = dimnames(tgt)))
      result$bench_target_check <- .megb_target_check(truth, tgt, bench_star$draws, bench_star$se)
    }
  }

  class(result) <- c("megb", "xgb", "povmap")
  return(result)
}
