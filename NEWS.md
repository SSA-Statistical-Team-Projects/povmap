# povmap 1.0.8.9049 (development): megb() bootstrap variances follow calibrated predictions and no longer count the refitting error twice

* **Change in uncertainty.** `megb(boot_var_model = "predicted")`, the default, now lets the bootstrap variances follow the calibrated prediction, which is the mean outcome of sample rows with a similar booster prediction. It used the booster prediction itself. MSEs and intervals change. Point estimates do not change, and neither does anything under `"constant"`.
* Boosters can predict a rate below 0. All such predictions counted as 0.001 in the variance formula, which pulled the estimated exponent down and left the MSE too large where the outcome is rare. In simulations with low rates the estimated MSE over the actual MSE in the lowest third of areas fell by about 10 to 20%, for example from 2.6 to 2.1. It stays too large there. Coverage did not change, and other settings changed little. The mean MSE over all areas also changed little.
* For a rate, the formula has the form of the generalized variance function of Hawala and Lahiri (2010, Model III), which the help page now cites, with the differences.
* **The refitting error is counted once.** The replicates refit the booster, so their estimates already carry the error of its trees. The estimated area effects hold that error too, so drawing them at full variance counted it twice. With `bootstrap_refit = "leaves_only"`, the default, a first pass of up to 50 replicates estimates the variance that refitting adds to each area, and `megb()` takes it out of the area effects, leaving at least a tenth. The idea follows the residual variance correction of Mendez and Lohr (2011), which Krennmair and Schmid (2022) use in small area estimation. Applying it to area effects is new.
* In simulations with a first pass as long as the bootstrap, the estimated MSE over the actual MSE fell from about 1.10 to 1.02 in unsampled areas and from about 1.13 to 1.07 in sampled areas. Coverage of 95% intervals fell by 0.8 to 1.0 percentage points. In the hardest setting it fell from 88 to 85% in unsampled areas. The interval score was up to 1% worse.
* The first pass adds up to half the time of a bootstrap of 100 replicates. `boot_diag$boot_area_var$refit_var` reports the share of the area variance taken out. A first pass of 50 replicates instead of 100 moved the MSE of an area by 1% or less in most settings, against about 20% between two seeds.
* `splines`, which comes with R, is now imported.

# povmap 1.0.8.9048 (development): megb() bootstrap variances follow the predicted level by default

* **Default change.** `megb(boot_var_model = c("predicted", "constant"))`. MSEs and intervals change in calls that give `ea_noise_var` with `transformation = "no"`. Point estimates do not change. `boot_var_model = "constant"` gives the output of 1.0.8.9047 with its default exactly.
* Where a call that leaves the argument at its default lacks what `"predicted"` needs, megb uses `"constant"` and says so in a message. This happens without `ea_noise_var`, with `ea_var`, with a transformation, and with an outcome that has negative values. `boot_truth = "area"` and `uncertainty = "simulation"` use `"constant"` without a message. A call that sets `"predicted"` itself still stops. With `ea_noise_var = 0` in every row (household-level data) the default is also `"constant"`, with a message, because `"predicted"` has not been tested there. It can still be set. The version used is returned as `boot_var_model`.
* Give `ea_noise_var` as a pooled variance over the EA's sampled households, and give rates on a 0 to 1 scale. A rate in percent is treated as a level.

# povmap 1.0.8.9047 (development): megb() bootstrap variances that follow the predicted level, opt-in

* New argument `megb(boot_var_model = c("constant", "predicted"))`. The default `"constant"` changes nothing. With `"predicted"` the bootstrap's area effects and EA errors no longer have one variance each. Their variances follow the predicted level through one exponent `b` estimated from the data, on `f(1 - f)` for a rate and on `f` for an outcome of 0 or more. Point estimates do not change. `boot_diag$boot_area_var$ea_term` reports the exponent.
* The only input is still `ea_noise_var`, given as a pooled variance over the EA's sampled households. Each EA's own variance should not be used there. It enters only through the single estimate of the between-EA variance, and it biases that estimate. In a cloud simulation it was about 1/8 of its true value for a rare outcome and 2.8 times its true value with 4 to 7 households per EA. The pooled variance gave estimates close to the truth in all 8 settings.

# povmap 1.0.8.9046 (development): benchmark targets of exactly 0 or 1 are pooled with the model by default

* **Default change (23 Dec 2026, David).** `bench_boundary = c("estimated", "model", "agresti_coull")` in `megb()` and `xgb()`. With `benchmark_type = "logit_raking"`, a benchmark target of exactly 0 or 1 is now replaced by `(n p + k m) / (n + k)`, where m is the group's own model-based mean and k a weight estimated from how well the model fits the targets of all groups. The old rule, `(n p + 2) / (n + 4)`, pooled the target with one half. Point estimates change only in groups whose target is exactly 0 or 1. Bootstrap replicates change only where a replicate's target is on the boundary, which beta targets never are. The result lists the groups concerned, with the weight and the target used, in `bench_boundary_targets`.
* In about 3,000 synthetic states with a target of exactly 0 or 1, the root mean squared error of the area estimates was 6 to 25% lower than with the fixed weight of 4 (`"model"`), which was itself far better than the old rule.
* `bench_boundary = "agresti_coull"` gives the old output exactly. `options(povmap.bench_boundary_ac = FALSE)`, which rakes to exactly 0 or 1, now needs that setting to have an effect. Vectors of n supplied through this option are still used.

# povmap 1.0.8.9045 (development): beta draws of the benchmark target are the default in megb()'s bootstrap

* **Default change (23 Dec 2026, David).** `megb(bench_target_dist = c("beta", "normal"))`. Under `bench_target = "truth"` (the default), the replicate targets now come from a beta distribution when the outcome and the benchmark targets lie in [0, 1]. For other outcomes, such as an income or a Theil index, the bootstrap draws normal targets as before, without an option to set. Point estimates do not change. Benchmarked MSEs, variances and intervals do. Where no benchmark group comes near 0 or 1 the change is small. Where normal targets fell outside (0, 1), the MSE of the group's areas falls, often by a lot. `bench_target_dist = "normal"` gives the output of 1.0.8.9044 exactly.
* In a synthetic simulation with 40 samples, the estimated MSE of a poverty gap over the actual MSE fell from 3.7 to 1.2 in sampled areas and from 2.7 to 1.1 in unsampled areas.
* **New choice, not the default.** `megb()` and `xgb()` take `bench_boundary = "estimated"` for benchmark targets of exactly 0 or 1. It pools the target with the group's own model-based mean, as `"model"` does, but with a weight estimated from how well the model fits the targets of all groups, instead of the fixed weight 4. `bench_boundary_targets` reports the weight. The default remains `"agresti_coull"`.

# povmap 1.0.8.9044 (development): opt-in model-based rule for benchmark targets of exactly 0 or 1

* **New argument of `megb()` and `xgb()`, default unchanged.** `bench_boundary = c("agresti_coull", "model")`. Logit raking cannot reach a target of exactly 0 or 1. The default replaces such a target by `(n p + 2) / (n + 4)`, which pools it with one half. For a poverty gap, a rare outcome or a nearly universal one this moves the estimates far from the truth. `"model"` pools the target with the group's own model-based mean m instead, `(n p + 4 m) / (n + 4)`. It does not need to know whether the outcome is a proportion.
* It acts on the point estimate and on replicates whose target is on the boundary. Other targets are not affected. The result then holds `bench_boundary_targets`, a table of the groups concerned.
* In 896 synthetic states with a target of exactly 0 or 1, the root mean squared error of the benchmarked area estimates was 6 to 60 times smaller than under the default rule. It was also as small as, or smaller than, raking to exactly 0 or 1 in nearly every setting.

# povmap 1.0.8.9043 (development): opt-in beta draws of the benchmark target in megb()'s bootstrap

* **New argument, default unchanged.** `megb(bench_target_dist = c("normal", "beta"))`. Under `bench_target = "truth"`, each bootstrap replicate is benchmarked to its simulated group truth plus a normal draw with the target's standard error. That target can fall at or below 0, or at or above 1. Logit raking then replaced it by the Agresti-Coull value `(n p + 2) / (n + 4)`, with n the Kish effective number of sample rows of the group (divided by the pooled design effect when one is supplied). For a poverty gap this value can exceed the gap itself, which inflates the bootstrap MSE. Nigeria found this in a census-based simulation.
* `"beta"` draws the target from a beta distribution with the group truth as its mean and the target's standard error as its standard deviation. Every target then lies strictly between 0 and 1, the replacement never applies in the bootstrap, and the mean does not shift. It needs an outcome in [0, 1], binary or not, and uses the same random numbers as `"normal"`. Where the standard error exceeds about the distance from the truth to the nearer bound, the standard deviation is reduced to about that distance. The fit then also holds `bench_target_dist` and `bench_target_check`, a table by benchmark group of how often the normal target would have been at or outside a bound.
* The point estimate is the same under both. Its own rule for an observed target of exactly 0 or 1 is not changed.
* The help page now says that an area with two or more sampled units draws its bootstrap sampling errors from its own centred residuals.

# povmap 1.0.8.9042 (development): faster xgb() simulation intervals, same results

* **Speed, same results.** With `bootstrap_method = "simulation"` (the default where the EA term can be built), each replication refreshes the boosters' leaf values. xgboost copies each booster before the refresh with all cores, although the refresh runs on one thread, and the waiting threads kept spinning. The replications now run with one OpenMP thread. The EA-term likelihood, which `optim()` evaluates many times per replication, now sums its three terms by area in one compiled pass, with the same long double sums as `tapply()`. On a synthetic census of 12,000 EAs (300 areas, 1,600 sample EAs, B = 200) `xgb()` took 52 s instead of 71 s on one core, with identical estimates, variances and intervals. The compiled sums also serve the EA term of `megb()`.
* `xgb(cpus = )` now also runs the simulation replications on `cpus` PSOCK workers. Each replication sets its own seed, so the draws are the same as on one core, to the last bit. On 4 workers the example above took 32 s, including about 15 s to start the workers.
* Calling xgboost's routines directly was also tested. It saves little, because the refresh itself is most of the time.

# povmap 1.0.8.9041 (development): ebp's indicators in compiled code, same results

* **Speed, same results.** `ebp()` spent about 95% of its time computing the indicators of every domain for each Monte Carlo population, in the point estimate and in every bootstrap replicate. The R functions sort each domain about four times per population. The standard indicators (`Mean`, `Head_Count`, `Poverty_Gap`, `Poverty_Severity`, `Gini`, `Quintile_Share`, `Minimum`, `Maximum` and the quantiles) are now computed in compiled code in one pass, sorting each domain once. Sums are taken in the same order and precision as R's `sum()`, `cumsum()` and `mean()`, so every estimate and MSE is the same to the last bit. On eusilcA (L = 50, B = 50, log transformation) `ebp()` took 17 s instead of 162 s, and on a census four times as large 63 s instead of 370 s. Calls with `custom_indicator`, a population with missing values, or `data.table = TRUE` use the R functions as before. `options(povmap.mc_compiled = FALSE)` restores the R functions everywhere.
* povmap now contains compiled code (C++ through Rcpp). Installing it from source, for example from GitHub, needs a compiler (Rtools on Windows), as fastmegb already does.

# povmap 1.0.8.9040 (development): clip also covers CI_bench, the crossfit table and recomputed intervals

* **Fix.** With `clip` (default `"auto"`, 1.0.8.9036), `megb()` clipped the benchmarked bounds in `CI` (`Lower_bench`, `Upper_bench`) but returned `CI_bench` unclipped. `CI_bench` now holds the same clipped bounds. Nigeria found this. Its delivered bounds were right, because its release step clips them.
* A check of every other returned estimate and bound found three more that were missed and are now clipped: the estimates in `crossfit$ind` with `predict_sampled = "crossfit"` (`Mean`, `Mean_full`, `Mean_crossfit`, `Mean_foldmean`), the bounds that `megb_recompute_uncertainty()` rebuilds (with the fit's `clip$bounds`), and each configuration's estimate in `xgb()`'s `ind_by_config`. `ind_bench`, `var`, `var_bench`, the simulation draws in `boot_diag` and `xgb()`'s `replicates` were already consistent. The bootstrap truth, `boot_diag$synthetic`, the replicates behind `Var_bench_unperturbed` and the mdn replicates stay unclipped, as documented.
* With `clip = FALSE` nothing changes.

# povmap 1.0.8.9039 (development): ebp() checks sample domains after na.rm

* With `na.rm = TRUE`, `ebp()` checked that every sample domain is in the population before rows with missing values were dropped. A sample row that `na.rm` drops anyway, in a domain outside the population, therefore stopped the call. The check now runs on the rows the model uses, after the missing values are dropped. It also catches a sample domain whose population rows all have missing covariates, which used to fail later with a less clear error. With `na.rm = FALSE` nothing changes.
# povmap 1.0.8.9038 (development): Fay-Herriot parameter draws

* New `fh()` arguments `draw_coefficients`, `draw_variance_components` and `L`, for reporting Fay-Herriot estimates with parameter uncertainty treated as in `ebp(uncertainty = "simulation")`. Each of `L` draws takes beta from N(beta hat, (X'V^-1 X)^-1), and with `draw_variance_components = TRUE` also sigma_u2 from its sampling distribution (direct estimates regenerated under the fitted model and sigma_u2 re-estimated by the same method). Each area's value is then drawn from its posterior (areas without a direct estimate from the model) and back-transformed draw by draw under log or arcsin. The point estimate is the mean over the draws and the MSE the variance over the draws. With both off, `fh()` is unchanged. Without a transformation, the draws' MSE is close to the analytic g1 + g2 + 2 g3 (median ratio about 0.97 in sampled areas on eusilcA), since the draws measure g1 + g2.

# povmap 1.0.8.9037 (development): ebp's empirical household errors are centered under the probabilities they are drawn with

* **Fix and default change.** Under `household_errors = "empirical"` the residual pool was centered on survey-weighted area means and rescaled by its weighted mean square, but it was drawn with equal probability. Under equal-probability draws the pool's mean is then not zero. Every simulated income was shifted, which biased poverty rates (about -1 point in the SAE paper's MEX2020 cell). The pool is now centered and rescaled under the same probabilities as the draws.
* New `ebp()` argument `household_error_draws`, `"equal"` (default) or `"weighted"`. With `"equal"` households are drawn with equal probability, and the pool is centered on unweighted area means and rescaled by its unweighted mean square, as Stata's `sae` and the paper's semi-parametric estimator do. With `"weighted"` households are drawn in proportion to the fitted survey weights, and the pool is centered on weighted area means and rescaled by its weighted mean square. Either way the drawn errors have mean zero and the Henderson III variance. The bootstrap and the variance component draws use the same probabilities.
* Empirical household errors are now drawn after the area effects in each Monte Carlo population, the order of the paper's loop. Results under `household_errors = "empirical"` change, beyond the centering, by Monte Carlo noise. Results under normal household errors are unchanged.
* In-sample area effects are still recomputed from each coefficient draw by default.
* New `ebp()` argument `insample_area_effects`, `"recompute"` (default) or `"hold"`, from fork PR 11. With `"hold"` a coefficient draw shifts only the fixed part X beta of the census predictions, and the in-sample area-effect means stay at their fitted values, as in the paper's `ell_core.R` and `ell_core_e7.R`. It has no effect without `draw_coefficients = TRUE`.
* `ebp()` accepts zero population weights (`pop_weights`). Negative weights are still refused. A household with weight zero is simulated like any other but does not count in the indicators, so an aggregation over a subset of the census, such as households with observed income, keeps the census and the random draws unchanged. Dropping those rows instead would change the draws. A domain whose weights are all zero warns, and its indicators are NaN or NA. Earlier versions stopped on any zero weight.
* **Check.** With draws, centering and rescaling unweighted and the area effects held, `ebp(household_errors = "empirical", uncertainty = "simulation", draw_coefficients = TRUE, insample_area_effects = "hold")` reproduces the loop of `ell_core_e7.R` on synthetic data to 1e-12, given the same seed and the N_pop normals that loop draws and discards. Recomputed area effects, weighted draws, or weighted centering each miss it by more than 0.0005.
# povmap 1.0.8.9036 (development): megb() and xgb() clip area estimates to the valid range by default

* **Default change (21 Dec 2026, David).** New argument `clip` of `megb()` and `xgb()`, default `"auto"`. It clips every reported area estimate (`Mean`, `Mean_bench`, and `Mean_agg` in `xgb()`) and the bounds of the intervals to the valid range of the mean of the outcome. The population mean of values in a range lies in that range, so moving an estimate outside it to the nearest bound never moves it away from the true area mean. Nigeria found negative point estimates for electricity in 139 wards (2019) without benchmarking or clipping.
* `"auto"` takes the range from the support of the outcome in the estimation sample. If every value lies in [0, 1] (a 0/1 indicator, a share, a headcount or FGT rate, a Gini), the range is [0, 1]. If every value is at least 0 (an income, a Theil index), it is [0, Inf). Otherwise nothing is clipped. The sample minimum and maximum are not used, because the population can pass them. A non-negative outcome that happens to lie in [0, 1], such as an income scaled to that range, is clipped at 1 too, and `clip = c(0, Inf)` or `clip = FALSE` overrides that. `clip = TRUE` gives [0, 1], and `clip = c(lower, upper)` gives those bounds (`-Inf` and `Inf` allowed).
* Clipping is applied on the original scale, after the back-transformation and after benchmarking. The benchmark acts on the unclipped estimates. Each bootstrap replicate (and each draw of `uncertainty = "simulation"` or of `xgb(bootstrap_method = "simulation")`) is clipped the same way, after its own benchmark and any benchmark-target perturbation, so the reported MSE, variance and interval describe the clipped estimator. The bootstrap truth is not clipped. In `xgb()` the replicates behind `Var_bench_unperturbed` and those of `bootstrap_method = "mdn"` are not clipped, though the mdn point estimates and bounds are.
* The result has a new element `clip` (only when bounds apply). `clip$areas` counts the areas clipped per estimate and bound, `clip$replicates` counts the clipped replicate values (and, not clipped, the truth values outside the range), and a message reports any clipping. Clipping after benchmarking can move the benchmarked estimates of a benchmark group slightly off its target. `clip$bench_gap` reports, for each benchmark group, the population-weighted mean of the benchmarked estimates before and after clipping and their difference.
* **Renamed argument.** `megb(clip = )`, which clipped the back-transformed unit predictions before aggregation (opt-in since 11 Dec 2026), is now `clip_units`, with the same behaviour and the bounds returned in `clip_units`. For one release, `megb(clip = TRUE)` or bounds give a warning that `clip` now clips the area estimates. `xgb()` had no `clip` argument before.
* **Checks.** `clip = FALSE` gives output bit-identical to 1.0.8.9034 for megb (tuned default, benchmark, log transformation, simulation) and xgb (default, residual bootstrap with benchmark, mdn, no bootstrap). An outcome without bounds gives the `clip = FALSE` output exactly under `"auto"`. New tests cover a bounded mean, a headcount, a Theil index, an unbounded mean, the old-meaning warning and `xgb()`.

# povmap 1.0.8.9035 (development): faster megb bootstrap with a log (or other nonlinear) transformation

* **Speed, same results.** With `transformation = "log"` (or any back-transformation other than the identity) the leaves_only bootstrap cannot use leaf totals, so every replicate predicted every census row, once per fold model for the sampled areas and once for each of the `cv_nfold` fold models for the unsampled areas, and with `bag_bootstrap = "all"` (the default since 1.0.8.9034) for each of the `n_bag` runs. Nigeria's Theil fits (log) took about three times as long as with `"first"`. A replicate changes only the leaf values, so a census row falls in the same leaves in every replicate. The bootstrap now predicts the census rows for a batch of 10 replicates at once with fastmegb's new `megb_predict_leaf_values()`, which walks each tree once per row, and it skips the full booster's census predictions that the fold models' predictions replace. Every replicate's numbers are the same to the last bit, for any batch size and on parallel workers. On a synthetic census of 300,000 rows (600 areas, 180 sampled, B = 30, 5 runs, log) the bootstrap took 46 s instead of 240 s (34 s with batches of 25), about the time `"first"` took before (51 s). It needs a fastmegb with `megb_predict_leaf_values()` (LightGBM engine) and otherwise runs as before. `options(povmap.leaves_only.pop_batch = FALSE)` restores the replicate-by-replicate predictions, and a number sets the batch size. Memory grows by about three census-length vectors per replicate in a batch.

* `xgb_cv(cpus = 2 or more)` now gives the same result as `cpus = 1` when xgb() options are set in the session. The PSOCK workers are fresh R sessions and did not see the session's options, so with `options(xgb.n_bag = 1)` or `options(xgb.gbm_engine = )` the parallel folds were fitted with the defaults (5 bagged boosters) and the sequential ones with the options. The workers now receive the session's `xgb.*` and `povmap.*` options. Results with no such option set are unchanged. This was the long-standing failure of the 1 and 2 workers test in test_xgb_cv_configs.R, whose setup file sets `xgb.n_bag = 1`. It did not depend on the xgboost version.

# povmap 1.0.8.9034 (development): megb bag_bootstrap = "all" by default, tune_bags = "finalists" opt-in

* **New option, off by default.** `megb(tune_bags = )` (option `megb.tune_bags`) sets which tuned settings the `n_bag` runs of the EM use. `"chosen"`, the default, fits every run with the setting the tuner chose, and the point estimates are those of 1.0.8.9032 to the last bit. `"finalists"` gives the runs the tuner's finalists, the settings scored on every outer fold of every split. With the default folds search these are the reference and the 4 best on the first split. They are ordered with the chosen setting first and the others by cross-validation score, and the list starts again from the chosen setting when there are fewer finalists than runs. The estimate then averages the finalists with equal weight. Nigeria saw a change of the tuning folds alone change the chosen setting in 26 of 50 fits and move some ward estimates by up to 0.12. An average over the finalists should move less, A seed test (eusilcA and synthetic, 72 jobs) found 25% less seed spread on eusilcA but 0.21 pp higher unsampled RMSE, so it stays opt-in. It needs fastmegb with `megb_tune_bags()` (20 Dec 2026).
* The bootstrap uses the same settings as the runs, set by the new `bag_bootstrap` (option `megb.bag_bootstrap`). With `"rotate"`, replicate b uses run ((b - 1) mod n_bag) + 1 only. The `"leaves_only"` bootstrap refreshes that run's last-iterate trees and fits its random effect from that run's fold models, and the full refit fits that run's setting. Each replicate then costs the same as with one run, and its replicates spread evenly over the finalists, so the intervals include the spread between them. Each replicate is a single-run estimate, so the MSE is that of one run, which likely overstates the MSE of the average slightly, as with bagging already. With `"all"` every replicate refreshes (or refits) every run and averages them as the point estimate does, which is now the default (see above). `uncertainty = "simulation"` stops with `"finalists"` for now.
* **Default change (21 Dec 2026, David).** New `bag_bootstrap = "first"`, `"rotate"` or `"all"` (option `megb.bag_bootstrap`), default `"all"`. Each of the `n_bag` runs of the EM draws its own folds, and the point estimate averages them. Before, every leaves_only replicate refreshed only the first run, so the MSE rested on one run's folds. Now every replicate refreshes every run and averages them as the point estimate does, so the MSE is that of the estimator. In a seed test (eusilcA and synthetic, 72 jobs) intervals were 0.1 to 0.2 pp narrower than with one run per replicate. On a census of 1 million rows (B = 20, compiled leaf aggregation) a whole run took 434 s with `"first"`, 451 s with `"rotate"` and 459 s with `"all"`. With the full refit, `"all"` refits `n_bag` runs per replicate. `"first"` gives the earlier results, and `"rotate"` gives replicate b run ((b - 1) mod n_bag) + 1 at the cost of `"first"`.
* The leaves_only bootstrap setup now maps the census rows to (area, leaf) cells with fastmegb's compiled `megb_leaf_aggregate()` when fastmegb has it (LightGBM fits). On 700,000 rows and 88 trees one model took 0.67 s instead of 5.4 s, and `options(povmap.leaves_only.fused_nthread = )` adds threads with identical results. The sums come in another order, so MSE and intervals can differ from before in the last digits (about 1e-15). `options(povmap.leaves_only.fused = FALSE)` restores the old path.
* `megb_model$tune` now records `tune_bags` and, in `bags`, the setting of each run (bag, `max_depth`, `min_child_weight`, cross-validation score, whether it is the chosen and the reference setting), with either value.

# povmap 1.0.8.9032 (development): megb() gives the same results on Windows and Linux by default

* **Default change.** `megb()` now gives the same estimates on Windows, Linux and macOS for the same data, build and seed, with fastmegb's portable mode (`megb_control(portable = TRUE)`, the default from the same date). `options(fastmegb.portable = FALSE)` restores the earlier behaviour in both packages. Before, the same build could give different estimates on the two systems, up to about 1 point on eusilcA, while each system repeated its own result exactly. The size was that of a change of the fold seed, and it showed only when the trees were deep and the leaves small.
* povmap's own steps that sorted labels in the session's locale now sort them in byte order (C locale): the levels of character and factor covariates, and so the dummy columns of the design matrix, the order of the bootstrap rows by domain, the EA ids of the J3 EA term, and the benchmark groups that the benchmark draws are assigned to. Windows sorts in its own collation and Linux servers often in C.UTF-8, so labels with accents, mixed case or punctuation came out in different orders. fastmegb handles the rest: the tuner's folds, and the logarithms and fused multiply-add in the random-intercept step, the forest predictor and the leaf refresh. Bootstrap replicates on parallel workers use the session's setting.
* **Checks.** With the option on, Windows (bdat001) and Linux (RHEL 10) gave bit-identical estimates, tuning scores and EM paths on eusilcA, a synthetic sample and MEX2020 sample 1. With it off, each platform's results were bit-identical to the earlier build. Turning it on moved eusilcA estimates by up to 0.3 to 0.8 points against the old default (a different draw of the same size as a seed change) and MEX2020 sample 1 by 4e-9. It cost 0 to 11 percent of run time in single runs on shared servers.

# povmap 1.0.8.9031 (development): xgb() simulation draws use the first bagged booster only

* **Change.** With `bootstrap_method = "simulation"` and `n_bag > 1`, each draw of `xgb()` now refreshes the leaves of the first booster only. Before, it refreshed all `n_bag` point boosters and averaged them. Bagging now changes the point estimate only, as in `megb()` and in `xgb()`'s residual bootstrap, which already used one booster. `Mean` does not change. With `n_bag = 1` nothing changes.
* **Evidence.** A cloud test (20 synthetic samples, 9,000 census sub-areas, 1,500 sampled, B = 100, `subsample = 0.8`, EA term on) compared the two with the same samples and seeds. Calibration was the same (estimated over empirical MSE 0.926 against 0.924, coverage 0.915 for both). The interval score was 0.2 points lower (×100) with the first booster only (SE 0.15), so the two are not distinguishable. One fit with B = 200 took 101 s with all 5 boosters in the draws and 70 s with `n_bag = 1`. The draws now cost about the same as with `n_bag = 1`.
* With `subsample = 1` and every column fraction at 1, xgboost's bagged boosters are identical, so `n_bag > 1` then only adds time.

# povmap 1.0.8.9030 (development): the J3 EA term with population units larger than EAs (`megb(ea_size = )`)

* New argument `ea_size` of `megb()`, for population data whose rows are units larger than EAs, such as Ethiopia's Kebeles. `ea_id` then names the units in both data sets. `ea_size` is the population of one EA, in the units of `pop_weights`, as one number or as a `pop_data` column that is constant within a unit. Each unit counts as m_k = max(1, round(N_k / ea_size)) equal EAs, raised to its number of linked sample rows. Each linked sample row is one of those EAs, so sample rows may share a unit id. The unit's EA error in the bootstrap truth is the mean of its m_k EA errors, so the J3 term uses s_k^2 / m_k in place of the squared unit share s_k^2. This is what splitting each unit into m_k equal EA rows gives, without the extra rows. The back-transformation keeps the within-unit EA variance. It works for `uncertainty = "bootstrap"` and `"simulation"`.
* New argument `ea_count`, the alternative to `ea_size` when the sampling frame gives the number of EAs in each unit. It names a `pop_data` column of whole numbers, constant within a unit, used as m_k directly (still raised to the unit's number of linked sample rows). Give one of `ea_size` and `ea_count`, not both. Neither has a default.
* Point estimates do not change. Without `ea_size` nothing changes, except that a repeated `ea_id` in the sample now points to `ea_size` in its error message, and `megb()` reports how many sample rows have no `ea_id` match in the population. With one EA per unit and at most one sample row per unit, the results equal those without `ea_size` exactly.
* `boot_diag$boot_area_var$ea_term` adds `ea_mode`, `n_units_pop` and `n_sampled_ea_unlinked`. With `ea_size`, `n_ea_pop` is the number of pseudo-EAs.
* Ethiopia (Total product, B = 200) found the pseudo-EA split close to no J3 for sampled Woredas and 6 percent more MSE for unsampled ones, while mapping each Kebele to one sampled EA cut the ESS gain from 2.23 to 1.77. A cloud synthetic test (200 samples, 120 areas, EAs grouped into units of 5 to 10) found pseudo-EAs within 0.5 percent of real EA ids (median MSE ratio) in every group of EAs per area, while the one-EA mapping overstated MSE 1.5 to 2.8 times in areas with 2 or more EAs. Field checks in Malawi, the REStat countries and Brazil or Mexico are pending.

# povmap 1.0.8.9029 (development): xgb() simulation draws are unconditional by default

* **Default change.** With `bootstrap_method = "simulation"`, `xgb()` now draws every domain like an unsampled one. A sampled domain's model part comes from the point fit's boosters, and its area and EA effects are drawn from N(0, sigma_u^2) and N(0, sigma_a^2) without using its residuals. The new argument `sim_condition = TRUE` restores the conditional draws of 1.0.8.9023 to 1.0.8.9028. There a sampled domain's model part comes from a fold booster that held it out, and its effects are drawn given its residuals. Unsampled domains get identical draws under both settings, and `Mean` is unchanged.
* **Why.** The REStat check (Burkina Faso, Mozambique and two Tanzania outcomes, 15 samples each, 18 and 19 December 2026) found that conditional draws under-cover domains with two or more sampled EAs, at 79 to 87 percent. For these domains the unconditional draws improved the interval score by 0.33 in Burkina Faso, 0.20 in Mozambique and 0.11 in Tanzania assets (SE 0.03 to 0.04). In Tanzania poverty the change was 0.02 (SE 0.02), a tie. Their intervals were 0.17 to 0.23 wider. Overall coverage rose from 85 to 90 percent to 91 to 97 percent.
* **Known limits.** The default is conservative where the sample is informative. In Tanzania poverty the area variance is about 2.3 times the EA variance, and the unconditional intervals over-covered domains with two or more EAs (98 percent, variance 2.3 times the MSE). The change also cannot repair a total variance that is too small. Mozambique's domains with two or more EAs covered 87 percent, and unsampled domains in the Tanzania asset setting covered 85 percent under both settings. That deeper problem is left for after the release.
* New argument `sim_detail = TRUE` adds `sim_diag$detail`. It holds each census cell's base of the draws and each sample row's out-of-fold prediction and noise variance, for studies with census truth. `sim_diag` now also reports the drawn intercept `mu` and the setting `condition`. Both arguments replace the unexported options `povmap.xgb_sim_condition` and `povmap.xgb_sim_detail` of the diagnosis branch (1.0.8.9025), which were never merged.
* Tests in `tests/testthat/test_xgb_sim.R` check that unsampled domains, `Mean` and the variance components are identical under both settings, and that sampled domains differ. `sim_condition = TRUE` gave replicates identical to dev 1.0.8.9028 (61a1ce2) on 6 calls, with and without the EA term, with PSUs, with transformation `"no"`, with `n_bag = 1` and without `smp_weights`.

# povmap 1.0.8.9028 (development): xgb() works without smp_weights

* **Bug fix.** `xgb()` stopped with an xgboost error ("Size of weights must equal to number of rows") whenever `smp_weights` was left `NULL`. This happened with every `bootstrap_method`, including the simulation default, and also without the bootstrap. `framework_xgb()` built the vector of ones from `length()` of a one-column data frame, which is 1. Later steps also read the weights by column name.
* Without `smp_weights`, `xgb()` now adds a column of ones named `.povmap_unit_weight` to the sample, so every row weighs the same. The returned `smp_data` carries this column. Results equal those of a call with a weight column of ones. `weightedBS` still applies only when weights are given.
* Results with `smp_weights` are unchanged. They were checked identical to dev 9a4940e for the simulation (with and without the EA term), the out-of-fold bootstrap, the `"mdn"` bootstrap and the point estimate. `tests/testthat/test_xgb_sim.R`.

# povmap 1.0.8.9027 (development): megb() works with a single covariate

* **Bug fix.** `megb()` stopped with "'.' in formula and no 'data' argument" whenever the model had one covariate, with every engine. In `megb_em()` the one-column covariate frame collapsed to a vector before the design matrix was built. It now keeps its data frame shape, so one numeric covariate or one factor works, with the bootstrap, the simulation and tuning.
* **Bug fix.** With the xgboost engine and xgboost 3.x, a one-covariate fit then stopped in `xgb.importance()`, which fails on any booster with a single feature (an xgboost bug). The importance table for such a booster is now built directly, giving the one feature all the gain, cover and splits. Other errors are passed on.
* Results with two or more covariates are unchanged, since those calls do not reach either change. `tests/testthat/test-megb-single-covariate.R`.

# povmap 1.0.8.9024 (development): simulation intervals are xgb()'s default where the EA term can be built

* **Default change.** `bootstrap_method` now defaults to `"simulation"` when the EA term can be built. That means `bootstrap = TRUE`, `ea_noise_var` is given, `sub_domains` is the EA (one sample row each), and the call fits the simulation's limits (transformation `"no"` or `"arcsin"`, `gbm_engine = "xgboost"`, no early stopping, benchmarking, `configs` or explicit residual pools). Otherwise an unset `bootstrap_method` falls back to the out-of-fold residual bootstrap (`"povmap"`) with a message that says why, so existing calls give the results they gave before. Checked identical to dev e7a83fd on 11 calls with `n_bag = 1`.
* **Why.** In the Malawi simulation (DRC Code, 30 samples per design, EA layout) the simulation had the lowest interval score overall and for sampled TAs, with sampled-TA coverage of 92 to 96 percent and variance over MSE near 1. The out-of-fold bootstrap covered 99 percent with intervals about 0.74 to 0.84 wide on a 0 to 1 outcome (variance over MSE 1.7 to 2.0).
* **Known shortfall.** The simulation under-covers unsampled TAs in Malawi, at 85.8 and 88.0 percent (variance over MSE 0.58 and 0.76). The gap is bias, not too little variance, and it sits in unsampled TAs of region 2, which the point fit under-predicts by about 0.16 (coverage 70 and 75 percent there). Unsampled TAs elsewhere cover 94 percent. The intervals take their area variance from held-out sampled TAs, so they cannot see a bias that only unsampled TAs have.
* **Run time.** The simulation took 51 to 134 seconds per Malawi sample, against 1 to 3 seconds for the out-of-fold bootstrap.

# povmap 1.0.8.9023 (development): simulation-based uncertainty for xgb() (opt-in)

* New option `bootstrap_method = "simulation"` of `xgb()`, with `ea_noise_var`, `psu` and `sim_folds`. It is the `xgb()` analogue of `megb(uncertainty = "simulation")`. Each replication resamples the sample's PSUs within domains and refreshes the boosters' leaf values on the resample, keeping the trees' shapes. Sampled domains take their model part from domain-fold boosters that held them out, and unsampled domains from the point fit's boosters. The variance components come from the out-of-fold residuals on a resample of whole domains. A sampled domain's effect is drawn given its residuals, and an unsampled one's from N(0, sigma_u^2). With `ea_noise_var`, every census cell gets an EA error as in megb's J3 bootstrap. `Mean` is unchanged, `var` is the mean squared deviation of the draws from it, and the interval is the draws' percentile interval.
* The EA term needs `sub_domains` to be the EA, with one census row per EA. With one census cell per domain (`sub_domains` equal to the domain), the sub-area residuals of all three interval methods are not averaged over the domain's EAs.
* Synthetic test (16 samples, 80 areas, 60 sampled, EA-level rows with EA noise, arcsin rate, B = 200). Coverage of 95 percent intervals was 93.2 and 93.8 percent in sampled and unsampled areas with the EA term, against 99.8 and 96.6 for the out-of-fold default and 99.6 and 96.6 for `"mdn"`. The ratio of reported variance to actual MSE was 1.08 and 0.94, against 2.97 and 1.49 for the default.
* Malawi simulation (DRC Code, 30 samples per design, tuned configuration, EA layout). It had the lowest interval score overall and for sampled TAs, with coverage of 91.9 to 95.7 percent in sampled TAs and variance over MSE of 0.89 to 1.22. It under-covered unsampled TAs (85.8 and 88.0 percent, variance over MSE 0.58 and 0.76), as did the deflated out-of-fold pool. It took 51 to 134 seconds per sample, against 1 to 3 for the other methods.
* The default is unchanged. Checked identical to dev 56a6679 on 11 calls with `n_bag = 1`.

# povmap 1.0.8.9022 (development): megb() needs the final fastmegb

* `megb()` now stops when the installed fastmegb predates worldbank/fastmegb 4c87687 (16 Dec 2026), the build that `megb()`'s defaults are set for. That build's tuner searches over the outer folds by default. Every fastmegb build so far is numbered 0.1.0, so `fastmegb (>= 0.1.0)` in DESCRIPTION cannot tell them apart, and the check reads the default of `megb_tune()`'s `search` instead. Before, an older build ran without a message and tuned by successive halving, and builds from before 15 Dec fitted with xgboost. This includes the opt-in folds build e3f6b31, whose default search is still halving.
* fastmegb now lives at github.com/worldbank/fastmegb. `Remotes` in DESCRIPTION and the install message point there instead of davidn10/megb.
* Results with the final fastmegb are unchanged.

# povmap 1.0.8.9021 (development): xgb() bags 5 boosters by default, and the paper's intervals as an option

## Labeled area draw weights

* New argument `area_draw_weight` of `xgb()`, with `draw_households`. It sets how area residuals are weighted when drawn with sampling weights (`weightedBS = TRUE`) and has no effect under `weightedBS = FALSE`. Write w_j for the per-household design weight of sampled EA j and h_j for its sampled households.
* `"population"` (the default) draws an area in proportion to the sum over its EAs of w_j h_j, its estimated population. This is what `xgb()` has always done when the row weights are w_j h_j, so default results are unchanged. Checked identical to dev 1b298b0 on 11 calls.
* `"mdn_legacy"` draws an area in proportion to (sum of w_j) times (sum of h_j). This counts area size twice. It exists only to reproduce Merfeld, Dang and Newhouse (2025) and is not recommended. It needs `bootstrap_method = "mdn"` and `draw_households`, and w_j is taken as the row's `draw_weights` divided by h_j.
* Sub-area residuals are still drawn in proportion to w_j h_j.
* It replaces an `area_draw_weights` column argument from an earlier draft of this change.

## xgb() can reproduce the paper's bootstrap intervals (opt-in)

* New option `bootstrap_method = "mdn"` of `xgb()`, with `draw_weights`. It is the residual bootstrap of Merfeld, Dang and Newhouse (2025), as in the replication script `xgbootstrap_weightedbs.R` of their REStat package. The default `"povmap"` is unchanged. With it and `n_bag = 1`, calls give the results of 1.0.8.9020 exactly, checked on 11 calls against dev 1b298b0.
* Under `"mdn"` the area residual of a sampled domain is its direct estimate minus the population-weighted mean prediction over all of its census cells. Sub-area residuals are not demeaned. Both pools are drawn in proportion to the summed `draw_weights` (design weight times sampled households in the paper, `smp_weights` if `NULL`) and centred. Nothing is refitted, and the interval is the percentile interval of the replicates. With arcsin the replicates are back-transformed cell by cell, and the interval is shifted by the point estimate minus their mean. The point estimate is the population-weighted mean of the back-transformed cell predictions, without smearing. It is for transformations `"no"` and `"arcsin"`, without benchmarking or `configs`.
* **Why.** With sample rows that are EAs, `xgb()` needs `area_pool = "in_sample"`. Its area residual is then the mean residual of the sampled cells, which the boosters fit closely, so its intervals were much narrower than the paper's. REStat Code found coverage of 0.60 to 0.67 against the paper's 0.94 to 0.95 in Burkina and Mozambique. In a synthetic test (16 samples, arcsin rate) `"mdn"` covered the truth in 99.4 percent of sampled and 96.9 percent of unsampled domains, against 63 and 48 percent for `area_pool = "in_sample"`.

## xgb() bags 5 boosters by default

* **Default change.** The default `n_bag` of `xgb()` is 5, set by the option `xgb.n_bag`. The point estimate averages the predictions of 5 xgboost boosters, each with its own seed, as `megb()` averages 5 runs. The bootstrap refits and the out-of-fold pool fits still use one booster, as in `megb()`. The point fit takes about 5 times as long, and the bootstrap's time is unchanged.
* In tests against the truth, the RMSE of domain means fell by 0.34 points on 12 eusilcA samples (SE 0.05) and by 0.11 points on 20 synthetic samples (SE 0.03). It fell in both sampled and unsampled domains. Each sample draws 70 of 94 districts and 12 units per district, and the poverty rate is fitted with the arcsin transformation.
* **Field evidence.** In the Malawi simulations with the `xgb()` defaults, the RMSE over all TAs fell from 17.33 to 15.84. With tuned hyperparameters it did not change. In the REStat point run (8 settings, 100 samples, 2,400 fits), 5 bags lowered the RMSE in nearly every setting, by less than 1 percent, at about 40 seconds a fit against 28. With `bootstrap_method = "mdn"` on the 8 REStat settings, coverage and interval width were essentially unchanged and the RMSE was a little lower in all 8, at about 17 seconds a fit against 7.
* **What changes earlier results.** Every `xgb()` call that leaves `n_bag` unset now gives different point estimates and intervals. That covers the DRC, Nigeria, Colombia and REStat runs. With `transformation = "no"` the estimate is the bagged prediction. With other transformations the smearing draws are the same as before and only the predictions they are added to change. The benchmarked bootstrap and the case bootstrap generate their populations from the bagged point fit, so their intervals change too, even though each refit is a single booster. `n_bag = 1`, or `options(xgb.n_bag = 1)` for a whole session, gives the results of 1.0.8.9020 exactly. This was checked on 11 calls (default, benchmark with perturbation, transformed interval scale, case bootstrap, configs, out-of-fold pools with deflation, no transformation, log, no bootstrap and `cpus = 2`), whose estimates objects were identical to dev 1b298b0.
* **Not changed. The engine stays xgboost.** LightGBM with random split thresholds (`gbm_engine = "lightgbm"`, `extra_trees = TRUE`) helps `megb()` but made `xgb()` less accurate in the same tests. The RMSE rose by 1.75 points on eusilcA (20 samples) and 0.48 points on synthetic data (30 samples), mostly in sampled domains. Without a random effect the random thresholds underfit the domain-level signal that the trees must carry. LightGBM without random thresholds was about as accurate as xgboost. The option `xgb.gbm_engine` sets the engine for a session.
* The tests set `options(xgb.gbm_engine = "xgboost", xgb.n_bag = 1)` in `setup-xgb-engine.R`, so their fixtures are unchanged.
# povmap 1.0.8.9020 (development): megb() uncertainty from saved replicates

* New function `megb_uncertainty_from_replicates()`. It computes the bootstrap MSE or variance, the normal or basic interval, and the bootstrap bias of each area from saved replicate estimates and their bootstrap truths. It gives what `megb()` reports from the same replicates. Use it for runs that saved the replicates but not the fitted object, where `megb_recompute_uncertainty()` cannot be used. Defaults follow `megb()`, the MSE with the normal interval. For benchmarked estimates, pass the benchmarked replicates with the same truth.

# povmap 1.0.8.9019 (development): megb() reports the bootstrap MSE with a normal interval by default

* **Default change.** `megb()` now reports the bootstrap MSE by default (`mse_type = "mse"`) instead of the variance of the bootstrap errors (`"var"`). An error is a replicate's area estimate minus its bootstrap truth, on the reporting scale. The MSE is the mean over the replicates of the squared error, with the J3 EA term in the truth when `boot_truth = "ea"`. It includes the bootstrap bias, which the variance leaves out. Point estimates do not change, but `var`, `Var_bench` and the intervals of existing calls do.
* **Default change.** New argument `ci_type`, `"normal"` or `"basic"`. The default `NULL` pairs each measure with its interval. The MSE gets the estimate plus or minus z times the root of the MSE, and the variance gets the basic bootstrap interval, which uses the quantiles of the centred errors. `mse_type = "var"` therefore gives the earlier default output exactly. Variance with the normal interval is also available. With `uncertainty = "simulation"` the choices are `"percentile"` (default) and `"normal"`.
* The reason is the SAE paper's comparison over 500 samples in five survey rounds, using the J3 bootstrap. MSE with the normal interval covered 94.5 to 96.4 percent, against 90.6 to 94.3 percent for the variance with the basic interval. Its interval score was lower in every round. The gain was largest in Brazil, at about 4 points of coverage. A Malawi check is still running.
* `mse_type = "mse"` is now computed on the reporting scale for every transformation. It used to be computed on the model scale and mapped back by the delta method for transformed outcomes, and that path also reordered the areas. For `transformation = "no"` without `clip` the values are as before.
* With `uncertainty = "simulation"` the MSE was already the measure. `mse_type = "var"` now gives the variance of the draws.
* `ci_scale = "logit"` needs a quantile interval, `ci_type = "basic"` or `"percentile"`.
* The result records the measure and the interval in `mse_type` and `ci_type`.
* New function `megb_recompute_uncertainty()`. It turns a saved fit into the other measure or into the normal interval without refitting. For a fit made with the earlier default, `megb_recompute_uncertainty(fit, mse_type = "mse")` gives the new default. It uses `var` and `boot_bias`, since MSE = (n - 1) / n x variance + bias^2 over the n replicates of each area. The result equals a fresh run up to rounding. It needs a fit from 9 Dec 2026 or later, when `boot_bias` was added. Simulation fits are recomputed from their stored draws.
* `ebp(uncertainty = "simulation")` is now documented as an MSE, as it is stored in `MSE`. The point estimate is the mean of the L Monte Carlo values, so their variance around it is the model-based MSE. The computation is unchanged.

# povmap 1.0.8.9013 (development): simulation-based uncertainty for megb() (opt-in)

* New arguments `uncertainty` and `psu` of `megb()`. `uncertainty = "bootstrap"` (the default) is unchanged. `uncertainty = "simulation"` draws the area means themselves, given the sample, with the parameters drawn too, and reports how far the draws spread around the point estimate. Point estimates are unchanged.
* Each replication (`B`, 200 when not given) does four things. It resamples the sample's PSUs with replacement within each area and refits the leaves of every tree on that resample, with the trees fixed (the fold models for sampled areas and the fold mean for unsampled ones, as in the point estimate). It estimates the variance components by maximum likelihood on a resample of whole sampled areas. It draws each sampled area's effect given the sample and each unsampled area's effect from N(0, sigma_u^2). With `boot_truth = "ea"` it also draws an error for every census EA, as the J3 bootstrap does, with a sampled EA drawn given its own residual.
* `Var` is the mean squared deviation of the draws from the point estimate, which is their variance plus the squared shift of their mean. The interval is the draws' percentile interval. `boot_diag$simulation` holds the draws, the drawn variance components, the draws' variance and the shift.
* `psu` names a column of PSU ids in `smp_data`. Without it each sample row is its own PSU, as for an EA-level model. Replications run on `bootstrap_cores` workers with the same draws as the sequential loop.
* Limits for now: `transformation = "no"`, the lightgbm or xgboost engine, `mse_type = "var"`, benchmarked draws raked to the point estimate's target, and no `perturb_benchmark`.
* It is opt-in until it has been tested against the J3 bootstrap on coverage and MSE tracking in the field.
# povmap 1.0.8.9012 (development): xgb() can use megb()'s engine, bagging and cross-validated rounds

* New arguments of `xgb()`, all off by default, so that `xgb()` and `megb()` can be fitted with the same booster and differ by the random effect alone. Default calls give the results of 1.0.8.9011 exactly. This was checked on 11 calls against dev e544eeb (default, benchmark with perturbation, transformed interval scale, case bootstrap, configs, out-of-fold pools with deflation, no transformation, log, no bootstrap and `cpus = 2`), whose estimates objects were identical.
* `gbm_engine`, `"xgboost"` (default) or `"lightgbm"`, read from `getOption("xgb.gbm_engine")`. LightGBM uses the parameter mapping of fastmegb, which fits `megb()`. Depth d allows 2^d leaves, `min_child_weight` is the minimum leaf weight with LightGBM's 20-row minimum off, and a covariate bin needs one row. xgboost's per-level and per-node column fractions become LightGBM's per-node fraction. `extra_trees = TRUE` (default) draws split thresholds at random, as in `megb()`.
* `n_bag`, read from `getOption("xgb.n_bag", 1L)`. It averages the predictions of `n_bag` boosters, each continuing R's random-number stream. The stream is put back after the first booster, so later draws are those of `n_bag = 1`. As in `megb()`, the bootstrap refits and the fold fits of the out-of-fold pools use one booster.
* `early_stopping_rounds` and `cv_nfold`. `NULL` (default) keeps the fixed `nrounds`. A number chooses each booster's rounds by cross-validation over `cv_nfold` (10) folds that hold out whole domains, as `megb()` does, with `nrounds` as the maximum. Bootstrap and pool refits choose their rounds the same way.
* To mimic `megb()`'s defaults without the random effect, use `gbm_engine = "lightgbm"`, `n_bag = 5`, `nrounds = 1000`, `early_stopping_rounds = 10`, `eta = 0.3`, `subsample = 1`, `colsample_bytree = 1`, `colsample_bylevel = 1`, `colsample_bynode = 1`, and the depth and `min_child_weight` that `megb()` chose (its tuner picks them, `megb_model$tune`). `pool_tune` needs the default engine settings.

# povmap 1.0.8.9011 (development): ebp() EA term with simulation uncertainty

* `ebp(ea_noise_var = )` now also works with `uncertainty = "simulation"`. It stopped before. In each of the `L` Monte Carlo populations the census EAs draw their unit errors with the between-EA variance `sigma_a^2` instead of the full `sigma_e^2`, which also holds the sampling noise of the direct estimates. The shrinkage of the sampled areas keeps the full `sigma_e^2`, as before. `sigma_a^2` is estimated from the point fit as in the bootstrap, or set with `ea_var`, and is returned in `ea_term`. With `draw_variance_components = TRUE` it is scaled by the drawn `sigma_e^2` over the fitted one. Census EAs are drawn independently of the sample, as in the usual EBP, so `ea_id` only groups population rows into EAs here.
* Unlike the bootstrap case, this changes the point estimates, because the back-transformation is nonlinear and the simulated mean depends on the error variance. It is opt-in. Without `ea_noise_var` every result is identical to e544eeb. In a synthetic EA-level test (80 areas, arcsin rates around 0.25, 10 households per EA, 20 samples, `L = 100`) the estimates moved by -0.8 percentage points on average (at most 2.3). The simulation standard error fell by about 10 percent. RMSE was unchanged (8.78 against 8.81 points), and 95 percent coverage went from 96.1 to 94.6 percent.
* It needs normal household errors, a one-fold model, `MSE = TRUE` and no `MSE_pop_weights`, as the bootstrap version does. `boot_type` is not used.

# povmap 1.0.8.9010 (development): megb() bootstrap leaves groups without a benchmark target alone

* **Bug fix.** A benchmark group with no target is not benchmarked in the point estimate of `megb()`. This is a group with no sampled unit under internal benchmarking (for example a state with no sampled area), or a group missing from a supplied target or NA there. The bootstrap still benchmarked such a group. With `bench_target = "truth"` (the default) it asked for a `benchmark_target_se` for the group, and given one it raked the group's replicates to their own simulated truth. `Var_bench` of its domains then came out at about half of `Var`, although their estimate is unbenchmarked. `perturb_benchmark = TRUE` also asked for a standard error and perturbed those replicates. Now the bootstrap draws no target and no perturbation for such a group, so its domains get `Var_bench` equal to `Var`, and no standard error is needed for it. `megb()` names the groups without a target in a message. Groups with a target give the same numbers as before. The fix runs in the main process before the bootstrap, so parallel bootstrap workers use it without any patch.
* **Bug fix.** A `benchmark` given as a data.frame (columns `benchmark_level` and `Mean`) was ignored in the point estimate of `megb()`, which benchmarked internally to the survey instead, or stopped when there were no sample weights. It is now used, as the same named vector would be. The bootstrap already used it.

# povmap 1.0.8.9009 (development): megb() tuning documents the folds search

* **Default change in fastmegb.** From fastmegb's 16 Dec 2026 version, `fastmegb::megb_tune()` searches by halving over the outer folds instead of successive halving over splits. Every setting is scored on one outer fold, then the reference and the best 18 on a second fold, the best 8 on the rest of the first split and the best 4 on the second split. It takes about 107 fits with the default grid, against 225. In a replay over 60 simulated samples (eusilcA poverty and log income, three synthetic designs, and samples of up to 4,500 rows) it chose settings as accurate as halving (RMSE of domain means -0.003 points, SE 0.004) and the same setting in 50 of 60 samples. `megb(tune = TRUE)` uses it automatically. `options(fastmegb.tune_search = "halving")` restores the earlier search. povmap code is unchanged, and only the documentation of `tune` and `tune_grid` is updated.

# povmap 1.0.8.9008 (development): bootstrap workers check fastmegb and lightgbm

* The parallel `leaves_only` bootstrap of `megb()` already stopped when a worker loaded another povmap or xgboost build than the main session. It now also checks the fastmegb installation and version and the lightgbm version, which the LightGBM bootstrap uses on the workers. An older fastmegb first on a worker's library path stops the call with a message, instead of running silently. Results are unchanged.

# povmap 1.0.8.9007 (development): megb() stops when tuning fails

* **Default change.** When the tuning run of `megb(tune = TRUE)` fails, `megb()` now stops with an error. Before, it warned and continued with the reference parameters (depth 2, `min_child_weight` 10), so a run of tuned fits could hold untuned ones that were easy to miss. This happened in tuned runs on 12f3dd0, where LightGBM ran out of memory inside the tuner. `options(megb.tune_failure = "warn")` restores the warning, and `megb_model$tune` is then `list(failed = TRUE, error = )`. Fits whose tuning succeeds are unchanged.

# povmap 1.0.8.9006 (development): LightGBM with random split thresholds in megb()

* **Default change.** The default `gbm_engine` of `megb()` is `"lightgbm"`, set by the option `megb.gbm_engine`. fastmegb fits the model, as with xgboost, with its LightGBM default that draws each split threshold at random (`extra_trees = TRUE` in `fastmegb::megb_params()`). Against xgboost this lowered the RMSE of unsampled area estimates by about 5 to 15 percent in EU-SILC and synthetic tests, by 2 to 6 percent in two Malawi simulations, and by 5 to 8 percent in census-based simulations for Brazil and Mexico. Sampled areas also improved slightly. It needs a fastmegb version with the LightGBM engine (15 Dec 2026 or later). With an older fastmegb the default falls back to xgboost with a message.
* `gbm_engine = "xgboost"` gives the results of 1.0.8.9005 exactly, in the point estimate, tuning and every bootstrap. The tests set `options(megb.gbm_engine = "xgboost")`, so their fixtures are unchanged.
* The `"leaves_only"` bootstrap now works with LightGBM. It refits the leaves of the fold models and the full booster on each replicate with `fastmegb::megb_refresh()`, tree by tree, each on the residuals of the trees before it, as xgboost's refresh updater does. Tuning, bagging (`n_bag`), cross-fitted prediction, the empirical-error back-transformation and feature importance also work with LightGBM. `gbm_engine = "lightgbm"` no longer uses povmap's own EM, whose LightGBM path had other defaults. catboost still does.

# povmap 1.0.8.9005 (development): bagging over cross-validation folds in megb()

* **Default change.** New argument `n_bag` of `megb()`, `getOption("megb.n_bag", 5L)` by default. The EM runs `n_bag` times (fastmegb's `megb_control(n_bag = )`, from 15 Dec 2026), each run drawing its own cross-validation folds, and the point estimate averages all runs. A single fit's area estimates move with the folds alone. In census-based simulations for Mexico and Brazil (20 samples each) they moved by about 0.4 to 0.7 points between seeds, and averaging 3 runs cut that by about 40 percent. The accuracy gain was small but never negative, and 5 runs gave little more than 3.
* Tuning uses one run, and its chosen settings serve every run. With tuning on, the extra time is a few percent. Without tuning, the point fit takes about `n_bag` times as long.
* The bootstrap is built on the first run only, so its time is unchanged. The `"leaves_only"` bootstrap refreshes the first run's trees, the full refit fits one run per replicate, and `"lmm_only"` uses the bagged point fit. The MSE is therefore that of a single run. It approximates the MSE of the averaged estimate and likely overstates it slightly, since averaging lowers the variance.
* `n_bag = 1` gives the results of 1.0.8.9004 exactly, draw for draw, in the point estimate and every bootstrap. Other engines than xgboost use one run. The tests set `options(megb.n_bag = 1)`.

# povmap 1.0.8.9004 (development): EA term in the ebp bootstrap for EA-level data

* New arguments `ea_noise_var`, `ea_id` and `ea_var` of `ebp()`, off by default. They are for EA-level data, where each unit is an EA and its response is the EA's direct estimate. There the fitted unit error variance holds the between-EA variance and the household sampling noise of each direct estimate. The default bootstrap draws every census EA's truth error with the full variance, although census EAs have no sampling noise. Its truth is therefore too dispersed and its MSE too large.
* `ea_noise_var` gives each sample row's sampling variance on the transformed scale, for example about 1/(4 n_j) for a rate under the arcsin transformation. The bootstrap then draws census EA truth errors with the between-EA variance sigma_a^2 only. Each bootstrap sample row gets an EA error plus independent noise with its own variance. With `ea_id`, a sampled EA shares its EA error with its census EA. sigma_a^2 is estimated by maximum likelihood from the fit's marginal residuals, net of the noise, or set with `ea_var`. It is returned in `ea_term`.
* Point estimates are unchanged. Without `ea_noise_var` the bootstrap is the same as before, draw for draw. The option needs `MSE = TRUE`, the parametric bootstrap, a one-fold model, normal household errors and no `MSE_pop_weights`.

# povmap 1.0.8.9003 (development): partial gradient_params lists

* **Default change.** With the xgboost engine, a `gradient_params` list that sets only some settings is now completed with `fastmegb::megb_params()`. Before, the missing settings fell to xgboost's own defaults, which are depth 6, `min_child_weight` 1 and all threads. A call that set, for example, only `eta` and `nrounds` with `tune = FALSE` therefore fitted much deeper trees than intended. Such calls now give different results. Calls with `gradient_params = NULL` or a full list are unchanged. Tuning, on by default, still chooses depth and `min_child_weight`.

# povmap 1.0.8.9002 (development): EA term in the megb bootstrap truth

* **Default change.** New argument `boot_truth` of `megb()`, `"ea"` by default. The bootstrap truth of each area now adds an EA-level error. Each replicate draws an error with variance sigma_a^2 for every census EA. The area truth adds the population-weighted mean of its EAs' errors. The added variance is sigma_a^2 times the sum of the squared EA population shares. It is the full sigma_a^2 in an area with one EA and close to zero in an area with many. Before, the truth was the booster prediction plus the area effect, so an area with one or a few EAs missed how much its EAs deviate from the model. `boot_truth = "area"` keeps that bootstrap. Point estimates are the same under both.
* The EA term needs the sampling noise of each sample row's direct value, given by the new argument `ea_noise_var`. For an EA-level model it is usually a pooled household variance divided by the EA's number of sampled households. sigma_a^2 is then estimated after the fit, by maximum likelihood, from the booster residuals, net of that noise. The new argument `ea_var` sets sigma_a^2 instead. Without either, `megb()` keeps the earlier bootstrap and says so in a message, so existing calls give the same results.
* The new argument `ea_id` names a column that identifies census EAs in both data sets. A sampled EA then shares its error between the replicate's sample and its truth, so the error is counted once. Without `ea_id`, each population row is its own EA.
* In a census-based simulation for Brazil and Mexico with EAs as units, the MSE intervals covered 90.3 percent of Brazilian municipalities instead of 75.7, and 95.4 percent of Mexican ones instead of 94.9. RMSE and bias were unchanged. Most Brazilian municipalities have a single EA. Mexican ones have about 98.
* The fitted sigma_a^2 and the number of matched sampled EAs are in `boot_diag$boot_area_var$ea_term`.
* For a household-level model, pass `ea_noise_var = 0`. Each population household is then its own EA, and the truth includes the household-level error, as in the ebp bootstrap. This matters when areas have few households. On eusilcA, with about 270 households per district, the bootstrap variance rose by about 15 percent at the median. In a full census it is close to zero.

# povmap (development): follow-ups from the MEGB paper rerun

* New argument `clip` of `megb()`, off by default. `clip = TRUE` clips the back-transformed unit predictions to [0, 1] before they are aggregated, for a rate or a poverty indicator modelled with `transformation = "no"`, and `clip = c(lower, upper)` sets other bounds. In a census-based simulation for Mexico and Brazil with enumeration areas as units, up to 0.08 percent of area estimates across samples fell outside [0, 1] without it. The bootstrap clips its replicate estimates and its simulated truth in the same way. The result holds the bounds in `clip` and the number of clipped unit predictions in `n_clipped`. With clipping the leaves_only bootstrap predicts every population row, because its leaf-level shortcut needs a linear back-transformation. Without `clip` nothing changes.
* **Default change.** The default `em_maxit` of `megb()` is 100 instead of 25, and so is the cap of the full-refit bootstrap replicates. In a census-based simulation for Mexico with enumeration areas as units, 25 ended 11 to 21 of 100 fits per round. With 100 every fit stopped by its own rule within 36 iterations, and the estimates changed little.
* With fastmegb's 11 Dec 2026 version, tuning tries depths 1, 2, 3, 4 and 6 and minimum leaf weights 1, 10, 30, 50 and 100, about 250 fits instead of 120. The tuner had chosen the edges depth 2 and weight 30 in 89 to 100 of 100 fits per round in the simulation.
* When some bootstrap replicates fail and are dropped, the MSE on the model scale now drops their truth columns too. Before, the arrays no longer matched. Runs without dropped replicates are unchanged.
* `?megb` now says that no bootstrap mode reruns the tuning, and that the leaves_only and lmm_only modes do not rerun the EM loop. The MSE is conditional on the tuned parameters and leaves out the variability of choosing them.

# povmap (development): follow-ups from the Ethiopia v6.4 rerun

* `megb(bootstrap_refit = "full")` with `bootstrap_cores` above 1 now restores the caller's random number generator afterwards, as the sequential loop does. Before, the session could be left under L'Ecuyer-CMRG, which changes the draws of later `set.seed()` calls. Results of `megb()` are unchanged.
* New `megb()` element `boot_bias`: the bootstrap bias of each area (`Bias`, `Bias_se`, and `Bias_bench`, `Bias_bench_se` with a benchmark), on the reporting scale. `mse_type = "var"` leaves the bias out of the variance and the interval, and `megb()` gives a message when the squared bias exceeds a quarter of the variance in some areas. `mse_type = "mse"` already includes the squared bias. Estimates, `var` and `CI` are unchanged.
* `megb(bootstrap_refit = "full")` now gives the same results for any `bootstrap_cores`. Each replicate refit gets its own seed, drawn once from `seed`. Before, the sequential loop and the parallel path drew from different random number streams. Results of the full refit change by about as much as with a new seed. The default leaves_only bootstrap was already independent of the number of cores and is unchanged.
* **Default change.** `megb()` now uses `boot_area_var = "centred"` and `bench_target = "truth"` by default, the settings of the country work. `?megb` explains both. The options `"legacy"` and `"random"` were removed. A call with a benchmark and `mse = TRUE` therefore needs `benchmark_target_se`, the standard errors of the benchmark targets (0 for targets known without error, with `allow_zero_benchmark_se = TRUE`). `perturb_benchmark = TRUE` keeps the fixed target. Without a benchmark the target plays no part. The MSE and the intervals change. The point estimates do not.
* The parallel leaves_only bootstrap sends its inputs to the workers as one serialised object. This avoids a crash in `serialize()` seen in one build and serialises the inputs once instead of once per worker. Results are unchanged.
* New argument `ci_scale` of `megb()` for `transformation = "no"`. `"truncated"` cuts the interval at the bounds of the outcome, which leaves coverage unchanged. `"logit"` forms the interval on the logit scale for outcomes in [0, 1]. The default, `"original"`, is unchanged.
* New argument `fpc` of `direct()`, a finite population correction for the linearized variance of the mean, the head count ratio and the poverty gap. It names a variable with the population number of PSUs in each domain by stratum cell, or the share of them that was sampled. The variance is then the two stage estimator (1 - f) V + f W. Without `fpc` nothing changes.

# povmap (development): megb defaults follow fastmegb

* **Default change.** With the xgboost engine, `megb()` now uses the defaults of the installed fastmegb package. When `gradient_params` is `NULL`, it takes `fastmegb::megb_params()` instead of its own list (eta 0.1, 100 rounds). The new default `em_tol = NULL` leaves fastmegb's own tolerance in place instead of passing 1e-04. Newer fastmegb versions compare the change in log-likelihood per observation with a default of 1e-05, and 1e-04 on that scale stopped some log-income fits after 5 or 6 iterations. With newer fastmegb versions the defaults are eta 0.3, up to 1000 rounds with early stopping, and fitting on one thread. Estimates therefore change by about as much as with a new seed, so results from the two settings should not be mixed. To keep the earlier settings, pass `gradient_params = list(eta = 0.1, max_depth = 3, nrounds = 100, subsample = 1)` and set `em_tol` for the installed fastmegb version.
* **Default change.** `megb()` now tunes the xgboost parameters by default with `fastmegb::megb_tune()`, when the installed fastmegb has it. Tuning holds out folds of whole domains and scores a grid of tree depth and `min_child_weight` against the held-out domains' direct means. It keeps the reference parameters unless another setting is better by more than one standard error. It costs about 120 extra fits, run in parallel (`tune_cores`). The bootstrap uses the chosen parameters and does not repeat the tuning. Turn it off with `tune = FALSE` or `options(megb.tune = FALSE)`. The choice is returned in `megb_model$tune`. If tuning fails, for example because there are too few sampled domains for the folds, `megb()` warns and keeps the reference parameters.
* **Default change.** New argument `errors` of `megb()`, `"empirical"` by default. With the log, log.shift, poisson and arcsin transformations, the point estimate's back-transformation now smears the rescaled out-of-fold residuals of the fastmegb fit (Duan 1983) instead of assuming normal unit errors, as `fastmegb::megb_sae()` does by default. The area effect stays normal. On eusilcA (log income, 20 draws) this cut the RMSE of log sampled means by about 0.9 points and of unsampled means by about 0.65, with ties on normal synthetic data and Malawi. `errors = "normal"` restores the previous estimates. It needs the xgboost engine and a fastmegb version with `megb_control(errors)`; otherwise `megb()` uses normal errors with a message. The bootstrap still draws normal errors and keeps the normal back-transformation. Fits with `transformation = "no"` are unchanged.
* With `transformation = "no"` and an outcome that lies in [0, 1], such as a poverty rate, `megb()` now warns when domain estimates (`Mean`, and `Mean_bench` when benchmarked) fall outside [0, 1]. The warning gives the counts below 0 and above 1. The estimates are not changed.
* povmap's own EM loops, for the lightgbm and catboost engines and the EM of the leaves_only bootstrap, still compare the relative change of the log-likelihood. With `em_tol = NULL` they use 1e-04 as before.

# povmap (development): direct estimates from clustered surveys

* `direct()` now warns when a domain has a variance of zero for an indicator and no model estimate for it was supplied in `center`. This happens, for example, when nobody in a domain is poor. The warning names up to five such domains per indicator.
* Notes on the smoothing and centering rules. Without `deff_group`, the between PSU variance B is pooled nationally within each stratum label, such as urban or rural. With `deff_group`, a pool with too few PSUs or a non-positive B falls back to coarser levels and then to the national value for its stratum label. Cells in which every household has the same value are left out of the pools. Centering applies only when `center` supplies a model estimate. Without one, such a domain can get a variance of zero. `lin_correction = "standard"` matches `survey::svyby()` only without centering. The linearized variance treats PSUs as drawn with replacement, so it overstates where a large share of a domain's PSUs is sampled.
* **Summary of the variance defaults.** With `cluster`, the variance of the mean, the head count ratio and the poverty gap is now computed by domain and stratum cell and combined with squared stratum shares. Strata with a single PSU are allowed and are no longer collapsed. The default for cells with two or more PSUs is the weight corrected variance, which is CR2 under an equal variance working model (`lin_correction = "cr2"`, `cr2_model = "equal"`). `cr2_model = "inverse_share"` gives the CR2 variance when the variance of a PSU mean is proportional to one over its weight share. `lin_correction = "standard"` gives m / (m - 1), which matches `survey::svyby()` when no model estimate is supplied in `center`. The `"leverage"` option of the development version is removed, because it fell back silently to the standard factor for every domain with two PSUs. Single PSU cells get the household level variance plus a between PSU variance pooled by `deff_group` and stratum label, with at least `smooth_min_psu = 20` PSUs per pool. One-status cells can be centered on model estimates with `center`. Every fallback is counted in `variance_info` and gives a warning. The variance treats PSUs as drawn with replacement and has no finite population correction, so it overstates where a large share of an area's PSUs is sampled. Details follow.
* `direct()` has a new argument `cluster` for the PSU identifier and a new argument `strata` for the sampling strata. The old argument `design` is used as `strata` when `strata` is not given. Before this change `design` had no effect on the variance.
* New argument `var_method` selects the variance estimator. `"linearized"` gives the linearized (ultimate cluster) variance of the mean, the head count ratio and the poverty gap. It uses household data with PSUs as clusters and strata where given. It matches `survey::svyby()` with `svymean()` when PSUs and strata are nested within domains. The other indicators use the cluster bootstrap. `"cluster_bootstrap"` resamples PSUs within each domain, and within strata where given, for all indicators. It uses the rescaled bootstrap of Rao and Wu (1988), so its variance of a mean agrees with the linearized variance on average. `"bootstrap"` is the previous household level bootstrap. `"HT"` is the previous Horvitz-Thompson option.
* New argument `single_psu` sets how domains with one PSU are treated. In such a domain the household level variance reflects only the variation within that PSU. The default `"smooth"` therefore adds a pooled between PSU variance. In each domain with two or more PSUs, the linearized variance minus the within PSU variance estimates the between PSU variance times the sum of squared PSU shares of the domain weight. The within PSU variance centers each household on the mean of its own PSU. The pooled value is the sum of these differences divided by the sum of the squared shares. New argument `deff_group` pools it within groups such as regions. It can name several nested levels, from finest to coarsest. A pool is used only if its domains hold at least `smooth_min_psu` PSUs (default 20) and the pooled value is positive. Otherwise the next coarser level is used, and finally all domains. If even that value is not positive, it is set to zero with a warning. A single PSU domain then gets its household level variance plus the pooled value. This does not depend on the size of its PSU. The design effects `deff`, relative to the household level variance, and `deff1`, relative to the within PSU variance, are reported for information. They are returned with the pooled value by group and indicator in the new element `deff`. The value `"na"` returns `NA` for single PSU domains.
* New argument `lin_correction` sets the linearized variance of domains with two or more PSUs. The default `"cr2"` uses the bias reduced linearization (CR2) of Bell and McCaffrey (2002). With the default working model `cr2_model = "equal"`, all PSU means in a cell have the same variance. Its estimate is the sum of a_c (ybar_c - ybar)^2 divided by 1 - sum(a_c^2), where a_c is the PSU share of the cell weight. The variance of the cell mean is that estimate times sum(a_c^2). This is the weight corrected variance. `cr2_model = "inverse_share"` makes the variance of a PSU mean proportional to 1 / a_c, which scales each squared PSU deviation by 1 / (1 - a_c). Both forms exist for every cell with two or more PSUs. `"standard"` uses m / (m - 1) and matches `survey::svyby()`. That factor is exact only when all PSUs carry the same share of the weight. Otherwise it understates the variance. New argument `smooth_correction`, also `"cr2"` by default, sets the same choice for the variances pooled to smooth single PSU cells. Variances are never replaced silently. Cells where CR2 cannot be computed get the standard factor, a count in `variance_info`, and a warning.
* `strata` may now hold a single PSU within a domain. Strata are no longer collapsed for the linearized variance. Each domain by stratum cell gets its own variance, and the variance of the domain is the sum over strata of the squared stratum share of the domain weight times the cell variance. New argument `stratum_share` takes known population shares instead of the sample shares. Single PSU cells are smoothed as above, with the between PSU variance pooled by `deff_group` and stratum label. If a pool has too few PSUs, the stratum label alone is used, and then all cells. Indicators that use the cluster bootstrap still collapse strata in such domains.
* New argument `center` takes model estimates of the mean, the head count ratio or the poverty gap. A cell where every household has the same value would otherwise get a variance of zero. With a model estimate, it is treated like a single PSU cell, whatever its number of PSUs. Its variance is the household level variance around the model estimate plus the pooled between PSU variance times the sum of squared PSU shares. Such cells are left out of the smoothing pools. Supplying `center` changes the variance of one-status cells under every correction, and with `"standard"` such domains no longer match `survey::svyby()`. Without `center`, nothing changes and `"standard"` still matches it exactly.
* The new element `variance_info` counts, by indicator, the cells, the single PSU cells, the single PSU cells whose between PSU variance came from above their `deff_group`, the cells whose between PSU variance was set to zero, the cells where every household has the same value and how many were centered, and the CR2 fallbacks. Each nonzero count also gives a warning.
* The variance of a domain with two or three PSUs has only one or two degrees of freedom. It is unbiased on average but too noisy to use domain by domain, for example as a Fay-Herriot sampling variance. The help page says so and suggests smoothing such variances first.
* fastmegb moves from Imports to Suggests. `megb()` stops with an error that explains how to install it when it is missing. The megb tests are skipped and the `megb()` example is not run without it.
* **Default change.** When `cluster` is given and `var_method` is not, `direct()` now uses the linearized variance with smoothing for single PSU domains. When `cluster` is not given, the default is unchanged. It is still the household level bootstrap, but `direct()` now warns that clustering is ignored. Set `var_method = "bootstrap"` to keep the previous behavior without the warning. The returned object records the method in the new element `var_method`.
* **Fix to the Horvitz-Thompson variance of means and rates.** With `HT = TRUE` the variance of the mean, the head count ratio and the poverty gap was not centered on the domain mean. It therefore estimated the variance of a total divided by the squared sum of weights, which greatly overstates the variance of a mean. The formula is now applied to the household variable minus the weighted domain mean. The HT variance of the Gini coefficient is unchanged. With an `HTmethod` other than `"Simple"`, each domain used the data of the whole sample. Each domain now uses its own households.
* Simulation tests on a two-stage sample with an intra-cluster correlation of 0.3 check each method against the Monte Carlo variance of the direct estimator. Over 200 samples with equal PSU sizes, the ratio of the average estimated variance to the Monte Carlo variance is about 0.97 for the standard linearized variance and 1.0 for the cluster bootstrap. The household level bootstrap gives 0.31 for the mean and 0.42 for the head count ratio, which reflects the design effect it ignores. The smoothed variance of single PSU domains gives 0.97 for the mean and 1.01 for the head count ratio. A second test uses PSU sizes from 5 to 30 and unequal household weights. Over 400 samples there, the standard linearized variance gives 0.87. The CR2 variance gives 1.02 with the equal variance working model and 0.95 with the inverse share model. The smoothed variance of single PSU domains gives 1.03 with the default and 0.89 with the standard factor.

# povmap (development): megb fits use the fastmegb package

* The megb package is renamed **fastmegb** for CRAN, where the unrelated package MEGB takes the name. povmap imports fastmegb (>= 0.1.0). The repository is still github.com/davidn10/megb.

* **Every MEGB model fit now uses the megb package** (github.com/davidn10/megb). With the xgboost engine the point fit and the refits of `bootstrap_refit = "full"` run `megb::megb_fit()`. Every random-intercept fit (the point fit's EM, the `leaves_only` and `lmm_only` bootstraps, and the lightgbm and catboost EM) runs `megb::ri_lmm()`, which gives the same fit as `lme4::lmer()` from domain sums in compiled code (ML, or REML for `lmm_only`). New file `R/megb_package_bridge.R`.
* **New EM stopping rule, on by default.** `megb(em_stop = "plateau", em_combine = "average")` stops once the log-likelihood has set no new maximum for 5 iterations and averages the predictions of the last 5 iterates. The EM usually cycles without converging, so the old rule ran to `em_maxit` and stopped at an arbitrary point in the cycle. On the Nigeria 2023 ward poverty model the new rule stops after 11 to 16 iterations instead of 75, takes about 130 s instead of 310 s, and halves the seed-to-seed standard deviation of the ward estimates (0.0052 to 0.0022). `em_stop = "tolerance", em_combine = "last"` gives the old rule, and with it point estimates match the previous code to about 1e-7 and bootstrap MSEs to about 1e-5 (eusilcA, all three `bootstrap_refit` options). The `leaves_only` bootstrap builds on the fold models of the last iterate kept.
* **`bootstrap_refit = "full"` with `gradient_params = NULL`** failed with "params must be a list", because the bootstrap received the NULL instead of the default parameters. Fixed.
* `options(povmap.megb.cv_group_map)` and `options(povmap.boot_ea.consist = TRUE)` have no counterpart in the megb package and now stop with an error when the xgboost engine is used.

# povmap (development): megb bootstrap pairing

* **`megb(bootstrap_refit = "full")`: the replicate estimates are now paired by area key with the replicate truths.** In 1.0.8 and earlier the replicate area means came out in the level order of the domain factor of the framework's population frame (sampled areas in sample order first, then the other areas in frame order), because `dplyr::group_by()` on a factor returns groups in level order, while the replicate truths (`tau_star`) and `domains` are in alphabetical order. `.mse_megb_collate()` subtracted them row by row, so each area was differenced against another area's replicate estimate: the bootstrap variance, standard errors and basic intervals were too wide whenever the level order differed from the alphabetical order (any fit with unsampled areas, or an unsorted sample). Point estimates are unaffected. The full-refit replicates now carry their area keys and `.mse_megb_collate()` puts every replicate vector into the order of `domains` by key (and stops if the keys do not match). `bootstrap_refit = "leaves_only"` and `"lmm_only"` build their replicate vectors in the order of `domains` and were already correct: the regression test covers both, with and without a transformation and a benchmark, and they pass on the unfixed code. Regression test: `test-megb-bootstrap-area-pairing.R` (60 areas, one population row per area, scrambled input order, sampled and unsampled areas interleaved; full, leaves_only and lmm_only; no transformation, and arcsine with ratio benchmarking to the replicate truth).

# povmap 1.0.8.9001 (branch nigeria-megb-2026; Nigeria MEGB 2026, "diag4")

The build that produced the Nigeria 2023 (7 November 2026), 2019 and MICS 2021 ECDI MEGB releases: 71986dc plus the changes below (commit 036a9ba). All are opt-in through `options()` and leave 71986dc behaviour unchanged when unset, except the boundary target in the last item.

* **EA-level noise in the bootstrap world.** `povmap.boot_ea.var` (EA variance sigma^2_eta within areas), `povmap.boot_ea.n_pop` (number of EAs per area, N_i), `povmap.boot_ea.floor`, `povmap.boot_ea.hh` (scalar household noise) and `povmap.boot_ea.hh_row` / `hh_row_y` / `hh_row_sorted` (per-row household noise variance, the household as the unit of sampling noise). `povmap.boot_ea.consist` nests the EA term in the lmer weights; `povmap.boot_ea.truth` and `povmap.boot_ea.bt` control how the EA term enters the bootstrap truth and the back-transform.
* **Per-EA eta draw.** `povmap.boot_ea.eta_draw` and `povmap.boot_ea.seed` draw eta per EA (sampled and unsampled EAs), so the unsampled EAs enter the bootstrap truth of each area.
* **District (state) tau2 split.** `povmap.boot_area_var.district_cap`, `.district`, `.district_len`, `.floor` and `.fixed`: part of the area variance is drawn once per district (the first `district_len` characters of the domain, the state in Nigeria) and shared by its areas, the rest per area; floor at the point fit's sigma_u^2, fixed value for checks.
* **`povmap.boot_area_var.tau2_uncap` (default FALSE, unchanged).** With `district_cap`, TRUE stops capping the district part at the moment total: `tau2_used = tau2` and the independent area part is `max(0, sb2 - tau2)`. Identical to the capped split whenever `tau2 <= sb2` (47 of the 50 regenerated Nigeria fits); only fits where the cap binds change.
* **Agresti-Coull boundary target in `benchmark_xgb()` (on by default).** A benchmark group whose target is at or below eps or at or above 1 - eps gets the target (n p + 2)/(n + 4), in the real fit and in every replicate, with n the Kish effective sample size of the group (`povmap.bench_boundary_se`, `povmap.bench_boundary_deff`). `options(povmap.bench_boundary_ac = FALSE)` turns it off; a named vector of n may be supplied.
* **Diagnostics.** `povmap.diag.range_file`, `povmap.megb.cv_group_map`.
* **Known issues.** `test_xgb_smearing.R` ("the correction removes the sqrt smearing bias") fails identically at 71986dc: its tolerance of 2e-4 is below the Monte Carlo noise of the 2e6-draw check (about 6e-4), so it depends on the random stream. To be fixed separately. `test_xgb_perturb_slope.R` now sets `povmap.bench_boundary_ac = FALSE` for its xgb() test, because the Agresti-Coull step moves the near-zero target that test pins.

# povmap (development version, after 1.0.8 / v0.6.6)

* **`megb(bootstrap_refit = "leaves_only")` can run its replicates in parallel.** `bootstrap_cores > 1` (or `cpus > 1`, which `megb()` copies into `bootstrap_cores`) now applies to the default `leaves_only` bootstrap; until now it was ignored there and the replicate loop was always sequential (only `bootstrap_refit = "full"` used workers). The replicates draw no random numbers, so the result is identical to the sequential loop for the same seed, whatever the number of workers: `ind`, `var`, `CI`, `MSE`, the benchmarked versions, `boot_diag` and the replicate matrices are bit-for-bit equal (checked on Nigeria 2023 pov LGA, 774 LGAs, B = 50 on 0, 2 and 23 workers and B = 1000 on 23 workers). With 23 workers the B = 1000 fit took 10.8 min instead of 110.7 min (the bootstrap about 13 times faster; the EM fit stays serial). `bootstrap_cores <= 1` (the default) runs the unchanged sequential loop; `options(povmap.leaves_only.diag_env)` also keeps it sequential. The workers are a PSOCK cluster that inherits the environment of the main process (`R_LIBS`, `R_PROFILE_USER`, `OMP_NUM_THREADS`): each worker checks that it loaded the same povmap (version, RemoteSha, library) and xgboost version as the main process and stops otherwise; replicates that fail on a worker (leaf EM, leaf refresh or random-effect fit returns nothing) are counted and reported in a warning with their messages, as the sequential loop message()s them. A warning is given when `OMP_NUM_THREADS` is unset and `gradient_params` has no `nthread`.
* **Memory: about 1.3 GB per worker at 478,221 census cells.** Each worker holds its own copy of the per-fit state (census feature matrix 0.4 GB for 106 features, the sample, 11 boosters, the benchmark closure); 23 workers plus the main process peaked at 31 GB for pov LGA. Size the number of workers to the memory of the machine.
* **New option `povmap.leaves_only.par_diag`.** `options(povmap.leaves_only.par_diag = TRUE)` prints the serialised size in MB of every object the parallel bootstrap sends to a worker. (A formula created inside `mse_megb()` carries the whole function frame as its environment and was 6.85 GB on pov LGA; the formula is now sent without its environment.)
* **`benchmark_xgb_level()` has an optional `.cache` environment.** `megb()` passes one per fit to the benchmark of its bootstrap replicates, so the domain list and the domain -> benchmark-group crosswalk (a `unique()` over the census) are computed once instead of once per replicate (about 7% of the sequential `leaves_only` bootstrap on pov LGA). The values are those computed without the cache.
* **Tests.** `test-megb-parallel-bootstrap.R` (0 vs 2 cores: identity of `ind`, `MSE`, `var`, `CI`; a second configuration with the arcsin plain back-transform, logit raking, `bench_target = "truth"`, `boot_area_var = "centred"` and `boot_synthetic = TRUE`; run with `NOT_CRAN=true` and the package installed) and `test-benchmark-xgb-cache.R` (cached vs uncached benchmark, ratio and logit raking).

# povmap 1.0.8 (v0.6.6)

* **`megb()` has an argument `boot_area_var = c("legacy", "centred", "centred_mm")` for the bootstrap world's area-level variance.** `"legacy"` (the default) reproduces 1.0.7 bit for bit. `"centred"` centres the residual pool of each area within the area (weighted mean when `weightedBS = TRUE`) and scales it by sqrt(n_i/(n_i - 1)); areas with a single sampled unit and unsampled areas draw from the pooled residuals of the areas with at least two units. `"centred_mm"` adds bootstrap area effects drawn from a moment estimator of the area variance (exploratory; it did not pass the Malawi rules). Point estimates are identical under every option; only the bootstrap, hence `MSE`, `Var`, the intervals and their benchmarked versions, changes. The default stays `"legacy"`; the DRC convention sets `boot_area_var = "centred"` explicitly. `boot_diag$boot_area_var` holds the mode, the moment estimator and the pool sizes when the option is not `"legacy"`.
* **`megb()` has an argument `boot_synthetic = FALSE`.** `TRUE` (needs `mse = TRUE`, `bootstrap_refit = "leaves_only"` and `predict_sampled = "crossfit"`) adds `boot_diag$synthetic`: the point fit's cross-fitted synthetic area prediction (booster part only, back-transformed as for an unsampled area, unbenchmarked, reporting scale), the same prediction for every bootstrap replicate, the replicates' unbenchmarked truth, and the bootstrap MSE of the synthetic prediction per area. Estimates, MSE and intervals are unchanged bit for bit.
* **New exported function `megb_level_calibration()`.** Takes a fit with `boot_synthetic = TRUE` and the direct estimates and variances of the sampled areas, and returns kappa = M/B (bounds [0.1, 10], fallback 1) and the unsampled-area MSE and intervals multiplied by it. Exploratory (arm D of the bootstrap-fix preregistration); not used by the DRC convention.
* **Tests.** `test-megb-boot-area-var.R` (legacy is bit-identical to 1.0.7; point estimates identical across options; centring and pool-size properties; `boot_synthetic` leaves estimates, MSE and intervals unchanged; held-out and transformed-path checks) and `test-megb-level-calibration.R`.

# povmap 1.0.7 (v0.6.5)

* **`megb()`: the benchmarked bootstrap now benchmarks each replicate under its own domains' groups.** In 1.0.6 and earlier the benchmark function of the bootstrap received the replicate's area estimates (in alphabetical domain order) without domain labels, and `benchmark_xgb_level()` assumed they were in the first-appearance order of `pop_data`. Whenever `pop_data` was not sorted by domain, each replicate's estimates were multiplied by the ratio factor of another domain's group: the benchmarked replicates, and with them `Var_bench`, `MSE_bench`, `Lower_bench` and `Upper_bench`, were too noisy (in one REStat census-truth fit (Malawi assets), the benchmarked bootstrap MSE was twenty times the unbenchmarked one and the interval half-widths four times wider, although the group factors were within 0.8 to 1.25 in 99% of replicate-groups). Point estimates were not affected (they pass their labels). Benchmarked intervals from `megb()` with a `benchmark_level` and a `pop_data` not sorted by domain should be recomputed. Unbenchmarked output is unchanged; benchmarked output is unchanged when `pop_data` is sorted by domain. `xgb()` was not affected: it passes the labels on both paths.
* **`benchmark_xgb_level()` stops when `point_estim$ind` has no `Domain` column.** It no longer assumes an order. (Callers inside the package, `add_benchmark()` and `megb()`, always pass labels.)
* **`megb(bench_target = "truth")`: the target-error draws no longer depend on the row order of `pop_data`.** The B x G draws were assigned to benchmark groups in first-appearance order of `pop_data`; they now follow the sorted domain order, as `perturb_benchmark` does. The same seed gives the same draws for any row order; results with an unsorted `pop_data` change by the draws only (statistically equivalent).
* **`megb(bench_target = "truth")` results from 1.0.6 differ by the target draws when `pop_data` is not sorted by domain.** The draws that belonged to a group in 1.0.6 depended on the row order; with a sorted `pop_data` they are unchanged.
* **`benchmark_ebp_national()` (benchmark_level = NULL) matches the population shares to the estimates by domain label.** The shares came out of `tapply()` in sorted domain order and were applied by position to the estimates, which `megb()` holds in the order of `pop_data`; with a `pop_data` not sorted by domain the national benchmark missed its target (5.004 against 4.999 in the Malawi test data) and depended on the row order. Labelled estimates must now cover the share domains exactly once, otherwise the function stops; unlabelled estimates (the EBP bootstrap matrix, in sorted domain order) are checked for length only.
* **Note on `xgb()` (no change in behaviour).** The bootstrap intervals and variances of `xgb()` depend on the row order of `pop_data` through the random-number stream, with or without a benchmark. Point estimates, benchmarked or not, are invariant to the row order. `xgb()` matches benchmark groups by domain name on both its point and its replicate path.
* **Test.** `tests/testthat/test-benchmark-row-order.R`: benchmarked point estimates, MSE and intervals of `megb()` (fixed target, `perturb_benchmark`, `bench_target = "truth"`; ratio, ratio and logit_raking, with log, no and arcsin transformations; `lmm_only` and `leaves_only`) are identical for sorted, reversed and shuffled `pop_data`.

# povmap 1.0.6 (v0.6.4)

* **`megb()` has a third bootstrap target, `bench_target = "truth"`.** Each replicate is benchmarked to T*_gb = (simulated truth of benchmark group g in replicate b) + eps_gb, with eps_gb ~ N(0, SE_g^2), SE_g from `benchmark_target_se`. The simulated truth is aggregated from the domain truths with the weights `benchmark_xgb_level` aggregates the estimate with (the domain population totals), so the benchmarked estimate meets T* exactly and its group error is eps_gb alone. With `"fixed"` the group error of a replicate is (observed target - simulated group truth), whose spread is the simulated truth's, and `perturb_benchmark` then adds SE_g^2 on top; with `"truth"` the sampling error of the target is counted once. The B x G draws come once from `seed` on the stream `perturb_benchmark` uses (`seed + 7919`), before the bootstrap, so they do not depend on `cpus`; T* is clamped as the perturbed replicates are (lower bound 1e-9 for arcsin, log and poisson, upper bound 1 - 1e-9 for arcsin); the point estimate, raked to the observed `benchmark`, is unchanged. With SE_g = 0 the group error is zero (needs `allow_zero_benchmark_se = TRUE`). Needs `benchmark`, `benchmark_level`, `pop_weights`, `mse = TRUE` and `benchmark_target_se`; exclusive with `perturb_benchmark` (an error). Works with all three `bootstrap_refit` values. The result then holds `bench_target = "truth"` and `benchmark_target_draws` (B x G). xgb() is not changed. The default is still `"fixed"` and every output without the option is identical to povmap 1.0.5.
* **`megb()` takes `arcsin_backtransform = c("exact", "plain")`.** With `"plain"` (arcsin only) every use of the back-transformation is the plain sin^2: the point estimate, the bootstrap area estimates and truths, the replicate benchmark target, and the random-effect variance term (not computed). REStat's preregistered census-truth test (Malawi and Tanzania poverty) found that the exact form, whose Gaussian correction overshoots near zero, biases low-prevalence areas upward; the plain form raised sampled-area coverage by 0.06 to 0.16 and cut that bias by about three quarters at no RMSE cost. The default stays `"exact"`, which is identical to povmap 1.0.5 (v0.6.3). The result holds `arcsin_backtransform = "plain"` when it was used.
* **Documentation.** The `bench_target` text no longer calls `"random"` the default and `"fixed"` artificial (a stale paragraph, contradicting the entry above it and the signature, which had also been rendered under `allow_zero_benchmark_se`). The coverage figures that entry quoted for `"fixed"` and `"random"` are removed: their source could not be traced.

# povmap 1.0.5 (v0.6.3)

* **Worker formulas have `globalenv()` as their environment.** The formula `megb()` ships to parallel bootstrap workers (`bootstrap_refit = "full"`, `cpus > 1`, with a benchmark) no longer carries the environment of the `megb()` call, which was most of what each worker received. A formula that refers to objects outside the data (a variable defined in the calling function, say) therefore does not work with `cpus > 1`; put every variable in `smp_data`/`pop_data`.

* **`megb()` ships less to its parallel bootstrap workers (engineering only; no number changes).** With `bootstrap_refit = "full"` and `cpus > 1`, each worker received the covariates of the census (needed) plus a second full copy of the census inside the benchmark closure (`.fwk`, all columns) and the model formula with the environment of the whole `megb()` frame. The benchmark closure now carries the framework with only the domain, benchmark-level, outcome and weight columns (`.megb_lean_framework()`), the formula has no environment, and the worker `pop_data` is cut to the domain and covariates (`.megb_keep_cols()`). On the DRC census (444,956 cells) the per-worker payload falls from 831 MB to 444 MB. Output is identical to 1.0.4 at the same seed (checked over arcsin, log, poisson and no transformation, with and without benchmark and perturbation, `cpus` 1 and 2, all three `bootstrap_refit` values: maximum difference 0).
* **Not changed.** `bootstrap_refit = "leaves_only"` (the default) is sequential and never sends anything to workers; `cpus` does not affect it. With `bootstrap_refit = "full"` the replicate streams differ between `cpus = 1` (session RNG) and `cpus > 1` (furrr L'Ecuyer streams), so the bootstrap intervals differ between the two; the point estimates and the benchmark perturbation draws do not. This was already so in 1.0.4.

# povmap 1.0.4 (v0.6.2)

* **`megb()` can perturb the benchmark target (`perturb_benchmark`, `benchmark_target_se`, `allow_zero_benchmark_se`).** The same method as `xgb()`: after the bootstrap, a draw from N(0, SE_g^2) for each benchmark group is added to the benchmarked replicate of every domain in the group, on the model's transformed scale (increment = draw times `.perturb_slope()`, back-transformed; added directly for `transformation = "no"`). The truth side is not perturbed, so the benchmarked intervals carry the sampling error of the targets. The B x G draws are made once from `seed` on a stream of their own (`seed + 7919`) and the caller's RNG state is restored, so the bootstrap itself is the same with and without perturbation. `benchmark_target_se` (a named vector keyed by `benchmark_level` group, validated as in `xgb()`) is required; there is no internal Horvitz-Thompson fallback. The result then also holds `Var_bench_unperturbed` and `benchmark_perturbation`. With the default `perturb_benchmark = FALSE` the output is identical to 1.0.3 (new fixture `megb_bench_identity_v061.rds`: benchmarked `ind`, `var`, `CI`, `mse_type` "var" and "mse", arcsin/logit_raking, log/ratio, no/ratio).
* **`megb()` takes `em_maxit` (default 25) and `em_tol` (default 1e-04).** The EM iteration cap and the stopping tolerance on the relative log-likelihood change were package constants (`.megb_em_max_iterations`, `.megb_em_error_tolerance`); they are now arguments, passed to the point fit, to the `bootstrap_refit = "full"` replicate fits and to the bootstrap's EM settings. The defaults are the old constants, so the output is unchanged.
* **Known limitation of the benchmark-target perturbation (`xgb()` and `megb()`).** The transformed-scale increment uses one group-level delta-method slope per benchmark group, evaluated at the unweighted mean of the group's benchmarked replicates (not per domain, not at the target), so it is a first-order approximation for domains far from the group mean. In `megb()` the lower clamp before the transformation applies to arcsin, log and poisson only; `log.shift`, logistic and `"no"` are not clamped.

# povmap 1.0.3 (v0.6.1 fixes on top of the convention release)

* **Arcsin back-transformation (`ebp`, `megb`).** The mean of `sin(x)^2` under normal error is now the exact `1/2 - 1/2 cos(2 mu) exp(-2 v)` (new internal `arcsin_expected_back()`), replacing a 9th-order series that had the wrong sign on the `v^2` term and lacked the double-factorial factors on the higher terms. Arcsin estimates move; the largest effect is at large `v`.
* **`ebp()` at `L > 0` runs again.** The `Quantiles` indicator returned a different number of values from the indicator-name list since d5c0068/b014b53 (9 probabilities, 8 names, and a mis-indexed `keepthese`), so `monte_carlo()` failed on a replacement-length error. `Quantiles` now returns the 7 values `Quantile_5` ... `Quantile_95` (Minimum and Maximum are their own indicators), the stray `"Quantile"` name is gone, and `monte_carlo()` sizes its results array from what the indicator functions return and stops with a clear message if that disagrees with the names.
* `sae` is in Suggests (the `hdp` example needs it).
* **`megb()` back-transformation adds the random effect's conditional variance (log, log.shift, poisson, arcsin).** The Jensen correction used only the unit-error variance `sigma_e^2`. It now uses `sigma_e^2 + v_d`, where `v_d` is the conditional variance of the area effect from the same `lmer` fit that predicts it (`lme4::ranef(condVar = TRUE)`, so weights are included): `sigma_b^2` for unsampled domains (effect set to 0) and `sigma_b^2 (1 - gamma_d)` for sampled ones. The bootstrap MSE applies it to each replicate's estimate from the replicate's own fit. Estimates for unsampled domains rise by `exp(sigma_b^2 / 2)` on the log scale. The arcsin mean also clamps `mu` to `[0, pi/2]`, as the plain back-transform does.
* **`megb()` bootstrap draws `y_star` take the plain back-transform.** The drawn `y_star` already contains the unit error `e*`, like the observed `y`, but the benchmark target built from it was also Jensen-corrected, which counted `sigma_e^2` twice in the bootstrap samples of transformed `megb` and affected its MSE. The target now back-transforms `y_star` without the correction. The bootstrap truth is unchanged: it back-transforms the drawn area effect with `sigma_e^2` only. The random-effect variance is computed only for the log, log.shift, poisson and arcsin transformations; untransformed (`"no"`) and logistic `megb` run as before (their `ind` and MSE are identical to 1.0.2).
* **Known gap: `megb(transformation = "logistic")`.** It back-transforms with the plain `plogis` and no variance correction (neither `sigma_e^2` nor the random effect's conditional variance), so estimates are biased away from 0.5: too low where p < 0.5, too high where p > 0.5. Its MSE uses a delta-method variance on the transformed-scale mean. Not changed in this release. If fixed later, use Gauss-Hermite quadrature over N(mu, sigma_e^2 + v_d), matching the exact arcsin treatment, not a probit approximation.

# povmap 1.0.2 (shared XGBoost estimation convention v0.6)

* **Defaults now follow the convention** (the arguments are unchanged; only their defaults): `xgb(area_pool = "out_of_fold", weightedBS = FALSE)`
  (`sub_pool = "in_sample"` and `area_deflate = FALSE` were already the defaults); `xgb_top_configs(floor = 1)`, so the paired one-SE set is not padded
  (`cap = 8`); `xgb_tune(n_iter = 150, nrounds_max = 3000)` and the default random-search bounds eta 0.01-0.3, max_depth 1-12, subsample 0.5-1,
  colsample_bytree 0.1-1, min_child_weight 1-1000, lambda 0.01-10000, nround 50-3000. `xgb_tune(search = )` stays `"grid"`, so existing grid calls are unchanged.
* **New `xgb_tune_repeated()`**: one draw of `n_iter` configurations (`draw_seed`), scored on fold seeds 123, 124, 125; the result goes to `xgb_top_configs()`.
* Calls that relied on the old defaults (`area_pool`, `weightedBS`, `floor`, the random-search bounds) give different results; pass the old value to reproduce them.

# povmap 1.0.1

* **`xgb()`: out-of-fold residual pools (opt-in).** The bootstrap population draws from two residual pools, the area pool
  (domain-mean residuals) and the sub-area pool (unit residual less domain mean). They were always the fit's own
  residuals; with `area_pool = "out_of_fold"` and/or `sub_pool = "out_of_fold"` they come from models that did not train on
  the unit. Area folds are grouped by domain (`pool_folds`, default 10, seeded by `pool_seed`, balanced; a data.frame
  gives an assignment); sub-area folds are grouped by sub-area within domains (a domain's sub-areas get different folds,
  so a held-out sub-area's model was trained on its siblings). `sub_pool = "out_of_fold_domain"` takes the sub-area pool
  from the domain-grouped fits (the DRC scratch-hook construction; no extra fits). `area_deflate`/`sub_deflate`
  remove the sampling error: pool values are multiplied by `sqrt(max(msr - msv, 0) / msr)`, msr the pool's mean
  squared residual and msv its mean sampling variance (bootstrap draw weights, model scale). **Sampling variances**
  (`area_sampling_var`, `sub_sampling_var`) are on the RESPONSE scale (squared standard errors) and are moved to the model
  scale by the delta method with the package slope `.perturb_slope`. `area_sampling_var`: a numeric vector NAMED by the
  domain labels (as in `smp_data[[domains]]`) holding the variance of each domain's direct (weighted-mean) estimate, or the name
  of a `smp_data` column constant within domain; domains of the pool without an entry are left out of both means (warning);
  `NULL` computes the cluster-robust (Taylor, with-replacement) variance of the weighted mean with the sample rows as the clusters.
  `sub_sampling_var`: the sampling variance of each sub-area MEAN, a numeric vector with one element per row of `smp_data` or a column name, REQUIRED for `sub_deflate` (`variance_y` is a relative heteroscedasticity weight, 1/n in DRC, not a sampling variance, and is not used). Domains without a variance (one sampled EA, or absent from the vector) are imputed by default (`impute_single_ea = TRUE`): the pooled within-domain EA variance / the domain's EA count; the number imputed is returned and reported; `FALSE` drops them with a warning. The deflation means use the weights the bootstrap draws the pool with.
  With `configs`, each configuration has its own pools and a replicate uses those of the configuration it draws. The pools are
  built after the point estimate and with the random-number state saved and restored, so **point estimates do not depend
  on the pool and an existing call is unchanged** (checked: `identical()` on the whole estimates object, pre-change build
  vs this one, for log, arcsin and poisson, with and without benchmarking, perturbation, `variance_y` and `configs`). The folds,
  pools and factors are returned in `$pools` (only when an option is used).
  - `area_pool = "by_status"`: in the bootstrap every census domain draws one area residual from the pool (a sampled domain's own residual is not attached
    to it); under `by_status` a sampled domain draws from the in-sample pool and a census-only domain from the out-of-fold pool, at the same pool position
    (same domains, same draw probabilities), so the random-number stream is that of the other settings. Without a benchmark the sampled domains' results equal
    `in_sample`'s and the census-only domains' equal `out_of_fold`'s (tested at a fixed seed); with a benchmark the in-bootstrap re-estimation and the raking
    mix the domains of a province, so only the draws are guaranteed equal. With `area_deflate`, each pool is deflated separately with its own residuals,
    mean squared residual and the bootstrap's draw weights: `$pools$configs[[k]]$area_deflation` (in-sample pool) and `area_deflation_alt` (out-of-fold pool),
    each with factor, msr, msv, n_missing and n_imputed. Works with `configs` and `pool_tune`.
  - `deflate_from = "residuals"` (default `"outcomes"`, unchanged): the sampling variance of the area-pool deflation is the cluster-robust variance of the
    domain's weighted mean of the unit residuals of the fit that produced the pool, on the model (transformed) scale, no conversion:
    `m/(m-1) * sum_c (sum_{i in c} w_i (r_i - rbar))^2 / (sum w)^2`, clusters = sample rows grouped by `sub_domains`. A one-cluster domain is imputed (`impute_single_ea`:
    pooled within-domain unit-residual variance per cluster / the domain's cluster count; the count is returned). Area pool only: the sub-area route
    (`sub_sampling_var`) is unchanged. Not allowed together with `area_sampling_var`.
  - `xgb_tune(keep_oof = TRUE)` keeps each candidate's out-of-fold predictions; `xgb(pool_tune = tune, area_pool = "out_of_fold")`
    builds the area pool from them with no new fits (saving `pool_folds` fits per configuration), after checking that the tune
    is the same model on the same data (transformation, weights, `variance_y`, covariates, domains, outcome, hyperparameters and
    rounds, and sample covariates equal to the census cells') and stopping with the reason otherwise.
  - Test: `tests/testthat/test_xgb_oof_pools.R`; the DRC scratch-hook construction (`oof_lib.R`) is reproduced exactly.

* **Least-overfit configuration selection (opt-in).** `xgb_top_configs()` gains `rule = "least_overfit"`:
  among the configurations of the paired one-SE set (floor 1, no cap), the single one with the lowest
  out-of-fold to in-sample residual ratio, ties to the better score; and `rule = "one_se_ratio"`: the
  set members with ratio at most `max_ratio` (default 2), averaged with equal weights (at most `cap`),
  falling back to the single lowest-ratio configuration when fewer than two qualify. New arguments
  `ratio`, `max_ratio` and `ratio_cap` (the best 40 set members are ratioed, as in the DRC selection);
  the ratio rules add an `overfit_ratio` column that `xgb(configs = )` and `xgb_cv(configs = )` ignore.
  The ratio comes from the new exported `xgb_overfit_ratio()` (full fit vs territory-grouped
  cross-validation, survey-weighted residual SD on the transformed scale, total, domain and
  within-domain pools) or from `xgb_tune(overfit_ratio = TRUE)`, which adds an `overfit` element on the
  search's own folds. **Nothing changes for existing callers**: `overfit_ratio` defaults to `FALSE`, the
  default `rule` is still `"one_se_paired"`, and outputs of the existing rules are identical to before.
  - **Residual pools.** `xgb_overfit_ratio()` returns all three pools in one object (printed together):
    `total` (unit-level residuals, the pool the DRC selection ranks on), `domain` (domain-mean
    residuals) and `within_domain` (unit residual less domain mean). `xgb_top_configs(ratio_pool = )`
    says which one is ranked and thresholded (default `"total"`); quote the pool with the number.
  - `max_ratio = 2` is a provisional, unvalidated default. If out-of-fold residual pools are adopted the
    threshold only needs to exclude badly overfitted configurations; observed ratios on comparable
    pools run about 1.1 to 1.9 (DRC, total pool, lowest-ratio member of each set).
  - `xgb_tune()` gains two opt-in arguments, both inert by default: `score_scale = "response"` scores the
    held-out domain means on the outcome's own scale (back-transformed predictions; with it,
    `transformation = "poisson"` trains on `log1p(y)` as `xgb()` does, whereas `xgb_tune()` otherwise
    leaves a poisson outcome untransformed), and `fit_seed` fixes the xgboost seed separately from the
    fold seed `seed`.
  - `inst/scripts/least_overfit_rescore.R` re-runs the DRC selection from the saved candidate tables with
    package code only (fresh folds 901 and 902, ratios, `rule = "least_overfit"`).
  - Test: `tests/testthat/test_xgb_least_overfit.R` (synthetic sets, ties, thresholds, defaults; the
    16 DRC indicators against the saved set B selection, using `tests/testthat/fixtures/`).

* **`xgb()` truncates the lower interval bounds of a log-transformed outcome at 0.** Intervals
  were truncated to [0, 1] for `arcsin` and at 0 for `poisson` and gamma outcomes, but not for
  `transformation = "log"`, so on the natural interval scale `Lower` and `Lower_bench` of a
  positive outcome such as the Theil index could be negative. They are now `pmax(., 0)`, as for
  `poisson`. Only bounds that were negative change (to 0); everything else, including
  `interval_scale = "transformed"` (positive by construction), is identical. `xgb()` already stops on a
  non-positive outcome for `"log"` (`xgb_check1()`), so a log outcome is always positive and the truncation
  is always valid; `"log.shift"` is untouched. `sqrt` is not
  clipped (an open question, not changed here).
  - Test: `tests/testthat/test_xgb_log_truncation.R`.

* **`xgb()` no longer lets the benchmark-target perturbation blow up for a group pinned at the boundary (arcsine).**
  With `perturb_benchmark = TRUE` the rate-scale standard error of a benchmark target is turned
  into an increment on the transformed scale by the delta-method slope dz/dp, evaluated at the
  group's mean benchmarked rate. For the arcsine, dz/dp = 1 / (2 sqrt(p (1 - p))) is unbounded
  at 0 and 1, and the rate was floored at 1e-9, giving a slope of about 100 (a finite
  difference over 1e-4) for a group benchmarked to a target of exactly 0. With a zero standard
  error that was harmless; with the positive, boundary-corrected one the guard now asks for
  (Agresti-Coull), the perturbation became a fraction of a radian to a radian: about half of
  the replicates ended at 0, the rest spread over (0, 1), and the upper bounds of the group's
  domains reached 0.1 to 0.6 (found in the DRC audit, ROUND3 section 4). The slope is now
  evaluated at no less than the target standard error from either bound: the rate is clamped
  into [se, 1 - se] (arcsine only; at se of 0.5 or more the slope is taken at 0.5). **Results
  change only for a group whose mean benchmarked rate lies within one standard error of 0 or 1
  and whose standard error is positive**; for every other group, and when the standard error is
  0 or missing, the slope, and so the intervals, are identical to before. The log and square-root
  transformations are unchanged: their slopes (1/p, 1/(2 sqrt(p))) are unbounded at 0 too, but
  only a log-scale outcome with a mean near 0 and a positive standard error would be affected,
  and none of the indicators estimated so far is.
  - Test: `tests/testthat/test_xgb_perturb_slope.R` (the helper is unchanged away from the
    boundary; through `xgb()` the realised slope equals the old one for groups away from the
    boundary and the clamped one, about 7 rather than about 100, for a group pinned at zero,
    whose upper bounds stay of the order of the standard error).

* **`xgb()` builds the benchmarked interval with the basic-bootstrap sign by default (`interval_method = "basic"`).**
  A replicate's error is its benchmarked estimate minus its simulated truth, centred. The
  interval was built as the estimate *plus* the quantiles of that error, i.e. [estimate + q(a/2),
  estimate + q(1 - a/2)]. For an error defined as estimate minus truth the basic bootstrap
  interval for the truth *subtracts* the reversed quantiles, [estimate - q(1 - a/2), estimate -
  q(a/2)], the correction megb received earlier in this release. The two agree when the errors are
  symmetric about zero and differ when they are skewed, typically near a bound. `"basic"` is now the
  default; `interval_method = "plus"` reproduces the results of earlier versions exactly. It applies on either `interval_scale`.
  The unbenchmarked interval is the spread of the simulated truth around the estimate, not an
  error interval, and is not affected. Simulation (100 datasets at moderate rates, 60 at low
  rates): benchmarked coverage 0.707 -> 0.709 (moderate), 0.778 -> 0.790 on the natural scale and
  0.804 -> 0.812 on the transformed scale (low rates).
  - Test: `tests/testthat/test_xgb_interval_method.R`.

* **`xgb()` stops on a zero, negative or non-finite `benchmark_target_se` when
  `perturb_benchmark = TRUE`.** A direct estimate on the boundary of its range (a proportion of
  exactly 0 or 1, a sample whose clusters all agree) has a design-based standard error of exactly
  zero. The perturbation of the benchmark target then added nothing for that group, and the
  intervals of its domains collapsed towards the target, silently. The error asks for a
  boundary-corrected standard error (for a proportion at 0 or 1, Agresti-Coull, which needs the
  effective sample size that only the caller has); the package does not substitute one. A zero
  can be accepted deliberately with the new `allow_zero_benchmark_se = TRUE` (a warning names the
  groups); negative and non-finite values always stop. The internal Horvitz-Thompson standard
  error used when no `benchmark_target_se` is supplied is checked the same way (it is zero when
  every sampled unit of a benchmark group has the same outcome, or the group has fewer than two
  units). With `perturb_benchmark = FALSE` no standard error is used and nothing is checked.
  - Test: `tests/testthat/test_xgb_benchmark_se_guard.R`.

* **`xgb()` can build its intervals on the transformation scale (`interval_scale = "transformed"`).**
  The default (`"natural"`) is unchanged: quantiles of the bootstrap error on the scale of the
  estimates, added to the estimate, then truncated to [0, 1] for `arcsin` (and at 0 for `poisson`).
  Near a bound that piles intervals onto 0 or 1 (with the benchmark-target perturbation, half the
  wards of a poverty map had an upper bound of exactly 1), and for `log` outcomes such as an
  inequality index it gives negative lower bounds. With `"transformed"` the benchmarked replicates
  and the simulated truths are transformed, the quantiles of their centred differences are added to
  the transformed benchmarked estimate and the result is back-transformed; the unbenchmarked
  interval is the same construction on the point-estimate replicates. Bounds are valid by
  construction and nothing is clipped. Point estimates and variances do not change. Available for
  `transformation` `"no"`, `"arcsin"`, `"log"` and `"sqrt"`.
  - New opt-in `keep_replicates = TRUE` stores the per-replicate domain estimates (point,
    benchmarked before and after the benchmark-target perturbation), the simulated truths and the
    perturbations in `$replicates`, so intervals can be rebuilt on any scale without re-running the
    bootstrap. Off by default (B x domains entries per matrix).
  - Test: `tests/testthat/test_xgb_interval_scale.R`.

* **megb's bootstrap is centred on the cross-fitted fit.** With
  `predict_sampled = "crossfit"`, each sampled domain is predicted by the fold model
  that held it out, and so is the bootstrap truth. The bootstrap outcome, however, was
  centred on the full booster's in-sample fit, and its residual pool was taken around
  that fit plus the random effect. Both now use the fold models' out-of-fold
  predictions instead. The random effect is the point fit's, as before. This applies
  to every `bootstrap_refit` option, including the default `"leaves_only"`. With
  `predict_sampled = "full"` nothing changes.
  - The full-refit bootstrap's replicate fits now use the point fit's EM settings
    (25 iterations, tolerance 1e-4), defined in one place
    (`.megb_em_max_iterations`). They were capped at 10.
  - Point estimates are unchanged. Intervals change under `predict_sampled = "crossfit"`
    (the default since 1.0.1), and under `bootstrap_refit = "full"`.
  - Test: `tests/testthat/test-megb-bootstrap-centre.R`.

* **megb's interval had its bootstrap error quantiles on the wrong side.** The interval
  is built from each replicate's prediction error, estimate minus bootstrap truth. It
  was the point estimate *plus* the error quantiles. The basic bootstrap interval
  *subtracts* them: [estimate - q(1 - alpha/2), estimate - q(alpha/2)]. The two agree only
  when the errors are symmetric. With skewed errors the old interval put its long tail
  on the wrong side of the estimate. This applies to every `mse_type = "var"` interval,
  benchmarked or not. The variance (of the centred errors) is unchanged.

* **The `leaves_only` bootstrap can run the point fit's EM in each replicate (opt-in).**
  By default each replicate still refreshes the leaves once on the replicate outcome,
  random effect included, and fits the random effect once. This single pass is a
  documented approximation to the point fit's EM.
  - `options(povmap.leaves_only.em = TRUE)` runs the EM with the trees fixed. It
    starts from a random-effect-only fit on the replicate outcome, then alternates:
    the fold models' leaves are refreshed on the outcome net of the estimated random
    effect, and the random effect is re-estimated by ML from those models'
    out-of-fold residuals. It stops at the point fit's iteration cap and tolerance.
  - `options(povmap.leaves_only.em_start = "point")` starts the EM from the point
    fit's random effect instead.
  - Why the single pass is the default: on the Colombian M19 gate (six outcomes,
    B = 100, same seeds), the EM took a median of 4 iterations (range 3 to 6) and
    cost 3.3 times the single pass (2.8 times with the warm start). It changed
    coverage by -0.4 points in sample and -0.2 out of sample, and mean width by
    -0.1 and -0.7 percent.
  - `boot_diag$boot_em_iterations` reports each replicate's iteration count (0 for
    the single pass).
  - Test: `tests/testthat/test-megb-bootstrap-interval-em.R`.

* **`xgb_cv()` gains `configs`**, so cross-validation scores the configuration-averaged
  estimator: every fold's model averages the configurations as `xgb(configs = )` does
  (benchmarked once if a benchmark is passed), with the same set in every fold. With
  `configs = NULL` (default) nothing changes. Test: `tests/testthat/test_xgb_cv_configs.R`.

* **Configuration averaging for `xgb()` (opt-in).** Tuned configurations are often
  near-equivalent: their cross-validation errors differ by less than their standard
  error, yet the single best one, and with it the domain estimates, changes with the
  fold split. New argument `xgb(configs = )` takes several configurations (one per
  row, optional `weight`) and averages their domain estimates; benchmarking is applied
  once to the average. In the bootstrap each replicate uses one configuration, drawn
  with probability equal to its weight from its own stream (`config_seed`, default
  `seed`), whose fit generates the replicate's population and whose hyperparameters
  refit it, so the intervals include the choice of configuration. The replicate random
  streams are unchanged. The result adds `configs`, `config_draws`, `ind_by_config` and
  `models`. With `configs = NULL` (default) nothing changes, and a one-row `configs` is
  identical to passing the same values as arguments.
  - New `xgb_top_configs(tune, rule = "one_se_paired", floor = 3, cap = 8)` picks the
    set from one or several `xgb_tune()` results on the same grid: scored by the mean
    cross-validation error over the fold splits, kept if the mean paired difference
    from the best is within its standard error, filled to `floor` and cut to `cap`.
    `rule = "one_se"` and `"k_best"` are also available.
  - New `xgb_tune(grid = )`: score a given list of configurations (for example more
    rounds only at the smaller `eta`) instead of the full cross of the vectors.
  - In a seed check on four Nigeria ward indicators (three fold splits per replicate,
    480 configurations), the averaged estimates moved 0 to 0.4 percent of wards by more
    than half their interval width between seeds, against 13 to 19 percent for the
    single best configuration on the original 32-configuration grid.
  - Tests: `tests/testthat/test_xgb_configs.R`; the default path is covered by
    `tests/testthat/test_xgb_nga_reproduction.R`.

* **`xgb_tune()` gains `variance_y`, so tuning also mirrors `xgb()`'s
  heteroscedasticity correction.** If given, each fold model's weights are multiplied
  by `variance_y^-0.5` and divided by their mean once more, exactly as `xgb()` weights
  its fit, so the tuner and `xgb()` pass identical weights to xgboost for the same
  training rows. Pass the same `variance_y` to both. With the default `NULL` the
  weights are bit-identical to those of the `rescale_weights` fix below. Tests:
  `tests/testthat/test_xgb_tune_weights.R` (the `variance_y` case) and
  `tests/testthat/test_xgb_tune_fit_weights.R` (`min_child_weight` and `lambda`
  change the CV scores; the scores do not depend on the scale of the survey weights).

* **`xgb_tune()` now fits its candidate models on the weights `xgb()` fits on (bug fix).**
  - **The bug.** The tuner passed the raw survey weights to xgboost, while `xgb()`
    rescales them within each domain (`rescale_weights = TRUE`) and divides them by
    their mean. With weights summing to population counts, the tuner's scale was
    hundreds to thousands of times the fit's, so `min_child_weight` almost never bound
    and `lambda` barely shrank a leaf during tuning, then both acted at full strength
    in the fit. The tuned values of those two parameters were effectively arbitrary.
  - **The fix.** New argument `rescale_weights = TRUE`, mirroring `xgb()`: each fold
    model's weights are computed from its own training rows exactly as `xgb()` would
    compute them, including the division by the mean when `rescale_weights = FALSE`.
    The held-out domain means that score the candidates keep the survey weights.
    The result records `rescale_weights`.
  - **Unchanged.** The fold assignment, the random draws and `xgb()` itself, so a
    search with the same `seed` evaluates the same candidates on the same folds as
    before; only their scores change. Equal weights (all 1) give the same result as
    before.
  - **Action.** Configurations tuned with an earlier `xgb_tune()` and survey weights
    should be retuned. `tidy_xgb_tune()` is not changed.

* **`megb()` defaults change: ten domain folds, cross-fitted prediction for sampled
  domains, the fold-model average for unsampled domains, and bootstraps that predict
  their replicates the same way.**
  - **New option.** `predict_unsampled = c("foldmean", "full")`: with `"foldmean"`, an
    unsampled domain's booster part is the average of the predictions of the fold
    models of the final EM iteration, rather than the full booster's.
  - **New defaults.**
    - `cv_nfold` defaults to 10 (was 5).
    - `predict_sampled` and `predict_unsampled` default to `NULL`, which means
      `"crossfit"` and `"foldmean"` wherever fold-model prediction applies: the
      xgboost engine, `cv_folds = "domain"` and, with `mse = TRUE`, a `"leaves_only"`
      or `"full"` bootstrap. Otherwise they fall back to `"full"` with a message.
      Asking explicitly for `"crossfit"` or `"foldmean"` where they cannot apply is
      an error.
  - **The bootstraps follow the prediction.**
    - The `"leaves_only"` bootstrap refreshes every fold model and takes sampled
      domains' booster parts from their refreshed fold models and unsampled
      domains' from the average of them.
    - The `"full"` bootstrap now supports fold-model prediction: each replicate fit
      keeps its own fold models and predicts from them as the point estimate does.
  - **Why.** In a Colombian evaluation (100 replicates), the new settings lowered
    RMSE against the old defaults:
    - by 4.3 percent with 19 municipal covariates and 3.5 percent with 24 (8.4 and
      6.4 percent in sample; the fold-model average 0.8 percent out of sample);
    - neutrally with sub-area covariates.
    The fold-model bootstrap was the best calibrated in sample (bootstrap variance
    over actual MSE 1.07-1.11, against 1.25-1.27 for the five-fold full-prediction
    bootstrap).
  - **Run-time cost.** A point fit takes 1.6 to 1.9 times as long as with five folds,
    and a fit with the default bootstrap (B = 100) about 2.1 times as long as the
    five-fold, full-prediction configuration.
  - **To reproduce results from before 1.0.1,** pass `cv_nfold = 5, predict_sampled =
    "full", predict_unsampled = "full"`.
  - **What is unchanged.** The fit (random effects, variance components) does not
    depend on the prediction settings. `$crossfit$ind` reports the estimates of the
    same fit under the other settings (`Mean_full`, `Mean_crossfit`, `Mean_foldmean`).
    The internal default of `train_gbmodel()` and `em_gb_lmm()` is also ten folds.
  - **Tests:** `tests/testthat/test-megb-defaults.R`, including one confirming that,
    on unperturbed data, the bootstrap's fold-model average for unsampled domains
    reproduces the point estimate's. Earlier megb tests pin the settings they were
    written for.

* `megb()` bootstrap (`bootstrap_refit = "leaves_only"`, the default): two fixes that
  change its intervals; the point estimates are unchanged.
  - The leaf refresh now uses the survey weights (rescaled within domains) that the
    booster was trained with. It was unweighted, so even on the original data it did
    not reproduce the fitted booster.
  - Each replicate's random effects are now re-estimated the same way as the point
    estimate's: the fold models of the final EM iteration are refreshed on their own
    training rows, and the mixed model is fitted by ML to their out-of-fold residuals.
    Until now, the replicates refitted it by REML to the refreshed full booster's
    in-sample residuals. That booster has seen the replicate's own rows, so with
    domain-level covariates it can absorb the drawn domain effect.
  The fit keeps its fold models when `mse = TRUE` (about one leaf refresh per fold per
  replicate in extra cost), and works with domain or row folds. `predict_sampled =
  "crossfit"` now also has a bootstrap: each sampled domain's replicate estimate takes
  its booster part from its refreshed fold model. `"lmm_only"` and `"full"` are
  unchanged. Tests: `tests/testthat/test-megb-bootstrap-fix.R`, including one that
  confirms the bootstrap's random-effect step reproduces the point estimate's on
  unperturbed data, and one that confirms the weighted refresh reproduces the booster
  on its own data while the unweighted one does not.

* `megb()`: new argument `cv_nfold` (default 5), the number of folds of the internal
  cross-validation (xgboost), of whole domains or of rows according to `cv_folds`. It is
  passed through to the fit and to the `bootstrap_refit = "full"` refits. With the default,
  `xgb.cv` receives exactly the historical arguments and fold assignment. More folds train
  each fold model on a larger share of the sample, at roughly proportional cost per EM
  iteration. Under `predict_sampled = "crossfit"` there is one fold model per fold, and ten
  folds removed the small in-sample cost cross-fitting had with five in a Colombian
  evaluation, while keeping its gain with area-level covariates. When omitted, the default
  comes from `getOption("megb.cv_nfold", 5L)`. Test: `tests/testthat/test-megb-crossfit.R`.

* `megb()`: new argument `predict_sampled = c("full", "crossfit")`. `"full"` (default)
  is unchanged. Under `"crossfit"`, each sampled domain's population rows are predicted by
  the fold model of the final EM iteration that held that domain out, plus its random
  effect. Those are the fold models whose out-of-fold residuals the random effects were
  estimated from, so the booster part and the random effect share one baseline. Under
  `"full"`, the booster has seen the domain's own rows; with covariates constant within
  domains (area-level covariates) it can learn the domain's level from them, and part of
  the deviation is then counted twice. Unsampled domains keep the full booster.
  `$crossfit$ind` also returns `Mean_full` (the `"full"` estimates from the same fit) and
  `Mean_foldmean` (unsampled domains predicted by the mean of the five fold models). The
  fit itself, including the random effects and variance components, is the same under
  both settings. **`"crossfit"` requires `cv_folds = "domain"`** (with row folds, no fold
  model excludes a whole domain), the xgboost engine, and `mse = FALSE`, since there is no
  bootstrap consistent with it yet; any other combination is an error. In a Colombian
  evaluation (20 replicates), it reduced in-sample RMSE by 7.3 percent with 19
  municipal-level covariates. With sub-area covariates it made no difference (+0.4
  percent, within about one or two standard errors). Test:
  `tests/testthat/test-megb-crossfit.R`.

* `estimators()`, `write.excel()` and `write.ods()` with `CV = TRUE` (or `MSE`/`var = TRUE`)
  now pair each variance or MSE column with the point estimate it measures by name, not by
  column position. Since the `xgb()` change below, `$ind` carries `Mean_agg` while `$var`
  has no variance for it, so the CV division stopped with "'/' only defined for
  equally-sized data frames". Even had the division gone through, the positional pairing
  would have labelled `Var_bench` as `Mean_agg_Var`. `$var$Mean` is paired with `$ind$Mean`,
  and `$var$Var_bench` with `$ind$Mean_bench`, so `Mean_bench_CV` is
  `sqrt(Var_bench) / Mean_bench`, as before. `Mean_agg` is exported without `_Var` or `_CV`
  columns. Rows are matched on `Domain`. A variance column with no matching point estimate
  is now an error. Objects without `Mean_agg` export exactly as before. Estimation is
  unchanged. Test: `tests/testthat/test_cv_export_pairing.R`.

* `megb()`: new arguments `cv_folds` and `early_stopping` control the internal
  cross-validation (`xgboost::xgb.cv`) whose out-of-fold residuals feed the random-effect
  and error variances. **The default changes to `cv_folds = "domain"`**, which holds out
  5 folds of whole domains; `"rows"` restores the previous 5 folds of random rows.
  `early_stopping = TRUE` (default) is unchanged. With row folds and covariates that are
  constant within domains, each held-out row's domain is in the training folds, the
  out-of-fold residuals lose their between-domain variation, and the random-effect
  variance is estimated at or near zero, which makes the bootstrap intervals far too
  narrow (in a Colombian evaluation, zero in about half the fits and out-of-sample
  coverage of 0.44-0.53 for 95 percent intervals; about 0.88 with domain folds, at the
  same point accuracy). When the arguments are omitted their defaults come from
  `getOption("megb.cv_folds", "domain")` and `getOption("megb.early_stopping", TRUE)`,
  so code that set those options still works. If domain folds are requested but no
  domain labels reach the booster, row folds are used with a message. The settings are
  passed explicitly to the `bootstrap_refit = "full"` refits, rather than relying on
  global options reaching parallel workers. Tests: `tests/testthat/test-megb-cv-options.R`.

* Parametric bootstrap MSE: the truth generator drew the unit-level error for census
  units in domains without sample observations at `sigmae2est + sigmau2est` and then
  added the domain effect, drawn at `sigmau2est`, to every unit, so those units had
  variance `sigmae2est + 2 * sigmau2est` around the regression line and their domains a
  within-domain variance of `sigmae2est + sigmau2est`. The unit error is now drawn at
  `sigmae2est` for every unit, as in Molina and Rao (2010) and in emdi's documented
  algorithm. Point estimates and in-sample MSEs are unchanged (same draws, same seed);
  out-of-sample MSEs change, in an indicator-dependent direction (on MEX2010 data the
  head-count MSE rises about 2 percent). The same construction in `superpopulation_2f()`
  and `true_indicators_weighted()` is corrected in the same way. The one-fold site is
  inherited from emdi and is in every released povmap; the other two are david3 only.
  Test: `tests/testthat/test_generator_unsampled_variance.R`.

* `xgb()`: the reported area point estimate and its bootstrap interval are now both
  computed by back-transforming each population cell and then aggregating (`hat_pc`),
  rather than aggregating on the model's transformed scale and back-transforming the
  area aggregate once (`hat`). The two orders differ whenever the transformation is
  nonlinear; for `transformation = "arcsin"` the difference is the Jensen term, which
  is positive below a rate of 0.5, negative above it, and zero at 0.5. Measured on a
  60-domain panel spanning rates 0.05-0.96 it reaches 0.069 on the rate scale and
  correlates 0.99 with the analytic leading term `cos(2*asin(sqrt(rate)))`. Because it
  changes sign at 0.5 its average over a symmetric panel is near zero, so an aggregate
  comparison will understate it. The previous value is retained as `ind$Mean_agg` (and
  `Mean_boot_agg` internally) for reconciliation. The bootstrap replicate is computed
  by reusing the already-drawn area effect, so no additional random numbers are
  consumed and the bootstrap stream is unchanged. With `transformation = "no"` the two
  orders are identical to floating point (max abs difference 2.8e-16 in test), and the
  benchmarked path already used the per-cell order, so benchmarked results are
  unaffected.

* Fit statistics: `summary.xgb`, `summary.megb`, and `xgb_cv` previously reported
  two different statistics under the single name "R2". `summary.*` reported the
  squared Pearson correlation `cor(y, yhat)^2` in-sample, while `xgb_cv` reported
  the proportion of variance explained out of sample. These are distinct and
  coincide only for in-sample OLS fits. Each function now reports BOTH statistics
  for its own setting, under unambiguous names:
    - `summary.*` `coeff_determ` gains `Squared_correlation` (the old "R2", the
      squared Pearson correlation) and `R2_prop_var` (the new `1 - SSE/SST`),
      plus the `Area_` counterparts, at both the unit and the area level.
    - `xgb_cv` keeps `r2_cv` (proportion of variance, against the noisy direct
      estimate) and gains `cor_cv` (Pearson correlation) and `cor2_cv` (its square).
  `xgb_cv`'s `r2_cv` also had a denominator inconsistency (`SSE/n` over `SST/(n-1)`),
  overstating it by a factor `(n-1)/n`; it is now exactly `1 - SSE/SST` with matched
  sum denominators. `mae_cv` is unchanged. Rank correlation and MAE were never
  ambiguous; the documentation now states their comparator (the noisy direct estimate
  out of sample). No point estimate or bootstrap interval is affected.

* `xgb()`: when `perturb_benchmark = TRUE`, the benchmark-target perturbation is now
  applied on the model's transformed (arcsin/log/poisson) scale and back-transformed,
  instead of being added on the rate scale and hard-clamped to `[0, 1]`. The rate-scale
  target SE is carried onto the transformed scale via the transform's local derivative
  (delta method), preserving the intended magnitude. This removes a clamp artefact that
  could contract bootstrap interval widths for boundary-proximate arcsin (rate)
  indicators. Non-arcsin indicators are unaffected in practice (the old log/poisson
  floor clamp never bound). Points are unchanged; only perturbed interval widths differ.

# povmap 1.0.0
  
* extension 1
* extension 2
