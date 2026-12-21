#' Empirical Best Prediction for Disaggregated Indicators
#'
#' Function \code{ebp} estimates indicators using the Empirical Best Prediction
#' approach by \cite{Molina and Rao (2010)}. Point predictions of indicators
#' are obtained by Monte-Carlo approximations. Additionally, mean squared error
#' (MSE) estimation can be conducted by using a parametric bootstrap approach
#' (see also \cite{Gonzalez-Manteiga et al. (2008)}). The unit-level model of
#' \cite{Battese, Harter and Fuller (1988)} is fitted by the restricted maximum
#' likelihood (REML) method and one of
#' five different transformation types for the dependent variable can be chosen.
#' This approach can be extended to data under informative sampling using
#' weights and is based on \cite{Guadarrama et al. (2018)}. Model  estimation
#' combines the uni-level model of \cite{Battese, Harter and Fuller (1988)} and
#' the approach of \cite{You and Rao (2002)} using survey weights. At the
#' moment, only the log-transformation is supported for this method.
#'
#' @param fixed a two-sided linear formula object describing the
#' fixed-effects part of the nested error linear regression model with the
#' dependent variable on the left of a ~ operator and the explanatory
#' variables on the right, separated by + operators. The argument corresponds
#' to the argument \code{fixed} in function \code{\link[nlme]{lme}}.
#' @param pop_data a data frame that needs to comprise the variables
#' named on the right of the ~ operator in \code{fixed}, i.e. the explanatory
#' variables, and \code{pop_domains}.
#' @param pop_domains a character string containing the name of a variable that
#' indicates domains in the population data. The variable can be numeric or
#' a factor but needs to be of the same class as the variable named in
#' \code{smp_domains}.
#' @param pop_subdomains a character string containing the name of a variable that 
#' indicates sub-domains in the population data. When this option is specified, a 
#' two-fold nested error model is used. Defaults to \code{NULL}
#' @param smp_data a data frame that needs to comprise all variables named in
#' \code{fixed} and \code{smp_domains}.
#' @param smp_domains a character string containing the name of a variable
#' that indicates domains in the sample data. The variable can be numeric or a
#' factor but needs to be of the same class as the variable named in
#' \code{pop_domains}.
#' @param smp_subdomains a character string containing the name of a variable that 
#' indicates sub-domains in the sample data. When this option is specified, a 
#' two-fold nested error model is used. Defaults to \code{NULL}
#' @param threshold a number defining a threshold. Alternatively, a threshold
#' may be defined as a \code{function} of \code{y} returning a numeric value.
#' Such a function will be evaluated once for the point estimation and in each
#' iteration of the parametric bootstrap. A threshold is needed for calculation
#' e.g. of head count ratios and poverty gaps. The  argument defaults to
#' \code{NULL}. In this case, the threshold is set to 60\% of the median of the
#' variable that is selected as dependent variable similary to the
#' at-risk-of-poverty rate used in the EU (see also
#' \cite{Social Protection  Committee 2001}). However, any desired threshold can
#' be chosen.
#' @param transformation a character string. Five different transformation
#' types for the dependent variable can be chosen (i) no transformation ("no");
#' (ii) log transformation ("log"); (iii) Box-Cox transformation ("box.cox");
#' (iv) Dual transformation ("dual"); (v) Log-Shift transformation
#' ("log.shift"); (Vi) rank-order transformation ("ordernorm"). Defaults to
#' \code{"box.cox"}.
#' @param interval a string equal to 'default' or a numeric vector containing a
#' lower and upper limit determining an interval for the estimation of the
#' optimal parameter. The interval is passed to function
#' \code{\link[stats]{optimize}} for the optimization. Defaults to 'default'
#' which equals c(-1,2) for Box-Cox, c(0,2) for Dual and an interval based on
#' the range of y for Log-Shift transformation. If the convergence fails, it is
#' often advisable to choose a smaller more suitable interval. For right skewed
#' distributions, the negative values may be excluded, also values larger than
#' 1 are seldom observed.
#' @param L a number determining the number of Monte-Carlo simulations that
#' must be at least 0. Defaults to 0, which selects analytical calculations of
#' point estimates for the Mean, Head Count rate, and poverty gap. Means and 
#' poverty gaps are not avalable for all transformations. Analytic calculations 
#' of the Gini coefficient area also available for log and log shift transformations 
#' but are disabled by default. When selecting positive L, all indicators are available. 
#' If using a positive value, values larger than 200 are recommended 
#' for practical applications (see also \cite{Molina, I. and Rao, J.N.K. (2010)}).
#' @param MSE if \code{TRUE}, MSE estimates using a parametric bootstrap
#' approach are calculated (see also \cite{Gonzalez-Manteiga et al. (2008)}).
#' Defaults to \code{FALSE}.
#' @param B a number determining the number of bootstrap populations in the
#' parametric bootstrap approach (see also
#' \cite{Gonzalez-Manteiga et al. (2008)}) used in the MSE estimation. The
#' number must be greater than 1. Defaults to 100. For practical applications,
#' values larger than 200 are recommended (see also
#' \cite{Molina, I. and Rao, J.N.K. (2010)}).
#' @param seed an integer to set the seed for the random number generator. For
#' the usage of random number generation, see Details. Defaults to \code{123}.
#' @param boot_type character string to choose between different MSE estimation
#' procedures,currently a \code{"parametric"} and a semi-parametric
#' \code{"wild"} bootstrap are possible. Defaults to \code{"parametric"}.
#' @param parallel_mode modus of parallelization, defaults to an automatic
#' selection of a suitable mode, depending on the operating system, if the
#' number of \code{cpus} is chosen higher than 1. For details, see
#' \code{\link[parallelMap]{parallelStart}}.
#' @param cpus number determining the kernels that are used for the
#' parallelization. Defaults to 1. For details, see
#' \code{\link[parallelMap]{parallelStart}}.
#' @param custom_indicator a list of functions containing the indicators to be
#' calculated additionally. Such functions must depend on the target variable
#' \code{y}, and optional can depend on \code{pop_weights} and the
#' \code{threshold}. Defaults to \code{NULL}.
#' @param na.rm if \code{TRUE}, observations with \code{NA} values are deleted
#' from the population and sample data. For the EBP procedure complete
#' observations are required. Defaults to \code{FALSE}.
#' @param weights a character string containing the name of a variable that
#' indicates weights in the sample data. If a character string is provided
#' a weighted version of the ebp will be used. The variable has to be numeric.
#' Defaults to \code{NULL}.
#' @param pop_weights a character string containing the name of a variable that
#' indicates population weights in the populatation data. If a character string
#' is provided weighted indicators are estimated using population weights.
#' The variable has to be numeric and non-negative. A household with weight zero is
#' simulated like any other but does not count in the indicators, so an indicator can
#' be restricted to a subset of the census without changing the random draws.
#' Defaults to \code{NULL}.
#' @param MSE_pop_weights a character string containing the name of a variable 
#' that indicates population weights to be used for MSE estimation. When constructing 
#' the super-population in the parametric bootstrap. This option is useful when 
#' substituting one observation for many identical observations in the population
#' data. It can only be used for Mean and Head_count. Defaults to \code{NULL}. 
#' @param aggregate_to a character string containing the name of a variable from
#' population data that indicates the target domain level for which the
#' results are to be displayed. The variable can be numeric or a factor.
#' Defaults to \code{NULL}.
#' @param weights_type a character string. Four different methods for survey
#' weights are available (i) EBP that adjusts the fixed effect coefficient 
#' and random effects estimates, but not the variance component estimates, for 
#' sample weights from \cite{Guadarrama et al. (2018)} ("Guadarrama"); 
#' (ii) EBP that incorporates heteroscedasticity weights in the 
#' likelihood function, but does not fully account for sample weights when conditioning on the sample, 
#' using the weighting options of \code{\link[nlme]{nlme}} from
#' \cite{Pinheiro and Bates (2023)} ("nlme"); (iii) considering survey
#' weights by using the weighting options of \code{\link[nlme]{nlme}} and use these
#' weights also to determine the optimal transformation parameter lambda
#' ("nlme_lambda"); (iv) Hybrid weights that adjust all model parameters to 
#' account for weights("hybrid"); Defaults to \code{"nlme"}.
#' @param benchmark The input depends on the type of benchmarking to be 
#' performed.
#' (i) Benchmarking with a fixed value:
#' (a) with one value for each indicator: a named vector containing the numeric
#' benchmark value(s). The names of the vector matchs to the chosen indicators.
#' Benchmarking is available for \code{"Mean"} and \code{"Head_Count"}.
#' (b) with values for the sub-level specified in the argument
#' \code{benchmark_level}: a data.frame composed of a variable of class
#' character containing the domain names at which the benchmarkaing is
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
#' benchmarked estimate in the benchmark level <=1 and ratio adjustment of the 
#' complement when the maximum benchmarked estimate >1 ("\code{ratio_bound}. 
#' Defaults to "\code{ratio}"
#' @param benchmark_level a character indicating the level at which the
#' benchmarking is performed. This name must be represented in the sample and
#' population data as variable name.
#' @param benchmark_weights the name of variable containing benchmark weights.
#' This is only possible for internal benchmarking and enable users to benchmark
#' with weights differing from the survey weights (Default for weighting for
#' internal benchmarking).
#' @param nlme_maxiter an integer indicating the maximum number of iterations
#' the \code{lme} function from package \code{\link[nlme]{nlme}} will run for
#' parameter convergence. Defaults to 1000. 
#' @param nlme_tolerance a real number indicating the tolerance criterion for the
#' the \code{lme} function from package \code{\link[nlme]{nlme}}. Defaults to 1e^-6. 
#' @param nlme_msmaxiter an integer indicating the maximum number of iterations
#' for the optimization step of the \code{lme} function from package \code{\link[nlme]{nlme}} 
#' will run for parameter convergence. Defaults to 1000. 
#' @param nlme_mstol a real number indicating the tolerance criterion for the
#' the optimization step of the \code{lme} function from package \code{\link[nlme]{nlme}}. 
#' Defaults to 1e^-7. 
#' @param nlme_method a string indicating the method to be used by the \code{lme}
#' function from package \code{\link[nlme]{nlme}}, either "REML" (the default) or "ML".
#' @param nlme_opt a string indicating the optimizer to be used by the \code{lme}
#' function from package \code{\link[nlme]{nlme}}, either "nlminb" (the default) or "optim".
#' @param nlme_optimmethod a string indicating the optimization method to be used 
#' with the optim optimizer the \code{lme} function from packages \code{\link[nlme]{nlme}} and  
#' \code{\link{optim}} Defaults to "BFGS".   
#' @param nlme_returnobject a logical indicating whether the fitted object should 
#' be returned with a warning (instead of an error via stop()) when the maximum 
#' number of iterations is reached without convergence of the algorithm. Defaults 
#' to FALSE 
#' @param rescale_weights a logical indicating if the sample weights are scaled.
#' If \code{FALSE} (default), the sample weights do not change. When \code{TRUE}
#' , the sample weights are rescaled such that the average weight is 1
#' within each domain.
#' @param Ydump a string specifying the name of a .csv file to save all simulated
#' values of the dependent value, model predictions, and error terms used for
#' point estimation.
#' @param gls_negative_var a character string, what \code{weights_type = "gls"} does when
#' Henderson III's area variance, a moment estimate, comes out negative. \code{"truncate"}
#' (default) sets it to zero, so gamma is zero and the area effect is not predicted; this is the
#' standard treatment of a negative moment estimate and where REML sits at the boundary. It
#' applies at the point fit and in every bootstrap replicate. \code{"redraw"} is the Stata
#' \code{sae} rule for bootstrap replicates (\code{_f_bootstrap_estall}): a replicate whose area
#' variance is negative is discarded and drawn again, up to 100 times per replicate, which
#' conditions the bootstrap on a positive variance; at the point fit it truncates, since Stata
#' has no rule there.
#' @param gls_error_var a character string, the residual variance that enters the GLS
#' covariance under \code{weights_type = "gls"}. \code{"henderson"} (default) uses the
#' Henderson III residual variance. \code{"ols_mse"} uses the weighted OLS mean squared
#' error minus the area variance, which is what the Stata \code{sae} package uses, so that
#' its results can be matched. The two differ: on the Mexican and Brazilian data this
#' package was validated on, the OLS-based value is 0.4 to 0.7 percent (Mexico) and 0.1 to
#' 0.2 percent (Brazil) below Henderson's, and the GLS coefficients move by a median of
#' 1e-4 to 8e-4, with one case at 3.4e-3. The reported variance components are Henderson's
#' either way. Refused with any other \code{weights_type}.
#' @param household_errors a character string, \code{"normal"} or \code{"empirical"}.
#' Empirical household errors are drawn from the GLS residuals, centered within each
#' area and rescaled to the Henderson III unit variance, both under the draw
#' probabilities set by \code{household_error_draws}.
#' Defaults to \code{"normal"}. Options other than the defaults need
#' \code{weights_type = "gls"}, a one-fold model and \code{L > 0}.
#' @param household_error_draws a character string, \code{"equal"} or \code{"weighted"}.
#' It sets the probabilities with which empirical household errors are drawn from the
#' residual pool. The pool is centered within each area and rescaled to the unit variance
#' under the same probabilities, so the drawn errors have mean zero and the Henderson III
#' variance. With \code{"equal"} every sampled household is drawn with equal probability
#' and the pool is centered on unweighted area means, as in Stata's \code{sae}. With
#' \code{"weighted"} households are drawn in proportion to the survey weights used in the
#' fit (rescaled to mean one within each area when \code{rescale_weights = TRUE}), and the
#' pool is centered on weighted area means. It has an effect only when
#' \code{household_errors = "empirical"}. Defaults to \code{"equal"}.
#' @param area_effects a character string, \code{"normal"} or \code{"mixture"}.
#' The mixture is fitted to the weighted area-mean residuals, with each area's
#' sampling noise treated as known, and is constrained to mean zero and total
#' variance equal to the Henderson III area variance. Sampled areas draw their
#' effect from the posterior mixture, and other areas from the fitted mixture.
#' The number of components is chosen by BIC, and a one-component fit is the
#' normal model. Defaults to \code{"normal"}.
#' @param max_components the largest number of mixture components, from 1 to 4.
#' Defaults to 2.
#' @param draw_coefficients a logical. If \code{TRUE}, each Monte Carlo population
#' draws the coefficients from a normal distribution with the GLS covariance
#' \code{gls_vcov}, and the in-sample area effects are recomputed from the draw.
#' The default \code{NULL} means \code{TRUE} when \code{uncertainty = "simulation"}
#' and \code{FALSE} otherwise.
#' @param insample_area_effects a character string, \code{"recompute"} or \code{"hold"}.
#' It sets what a coefficient draw does to the area effects of sampled areas. With
#' \code{"recompute"} they are recomputed from the drawn coefficients. With
#' \code{"hold"} they stay at their fitted values and only the fixed part
#' \eqn{X\beta} of the census predictions moves, as in the ELL method. It has an
#' effect only when \code{draw_coefficients} is \code{TRUE}. Defaults to
#' \code{"recompute"}.
#' @param draw_variance_components a logical. If \code{TRUE}, each Monte Carlo
#' population draws the variance components from their sampling distribution.
#' A new outcome is generated on the sample under the fitted model and the error
#' options set, and the Henderson III variance components are refitted to it.
#' The shrinkage factors and the empirical error pool are scaled to the drawn
#' values. With \code{area_effects = "mixture"} the mixture is refitted to each
#' simulated sample, so the draws also carry the uncertainty in its shape and in
#' the number of components. Defaults to \code{FALSE}.
#' @param uncertainty a character string, \code{"bootstrap"} or \code{"simulation"}.
#' With \code{"bootstrap"} the MSE comes from the parametric bootstrap, which generates
#' its populations under the error options set. With \code{"simulation"} the MSE is the
#' variance of each indicator across the \code{L} Monte Carlo populations, and
#' \code{B} is not used. It is returned in \code{MSE} like the bootstrap MSE. The point
#' estimate is the mean of the same \code{L} values, so their variance around it is the
#' model-based MSE of the point estimate, given the drawn parameters. It measures parameter
#' uncertainty only when the coefficients are drawn. Defaults to \code{"bootstrap"}.
#' @param data.table a logical indicating if the Monte-Carlo simulations should be conducted using
#' vectorized \pkg{data.table} code instead of a loop. This is faster if there is sufficient memory.
#' Defaults to FALSE.
#' @param nlme_update_re not used. Defaults to FALSE.
#' @param indicators a list of strings containing outcome indicators that should be calculated. 
#' Defaults to NULL, which selects all indicators. 
#' @param model_parameters deprecated and ignored. Its only working value was
#' \code{"fixed"}, which is what \code{ebp} always does. Use \code{draw_coefficients}
#' and \code{draw_variance_components} to draw the model parameters.
#' @param ea_noise_var for EA-level data, where each unit is an enumeration area (EA) and
#' its response is the EA's direct estimate. The sampling variance of each sample row's direct
#' value on the transformed scale, as the name of a numeric column of \code{smp_data} or a single
#' number. For example, a pooled household variance divided by the EA's number of sampled
#' households, which is about 1/(4 n_j) for a rate under the arcsin transformation. Giving it
#' turns on an EA term in the parametric bootstrap. The fitted unit error variance then splits
#' into a between-EA variance \eqn{\sigma_a^2} and the sampling noise \eqn{s_j^2}. Census EAs
#' draw truth errors with variance \eqn{\sigma_a^2} only, and each bootstrap sample row gets an
#' EA error plus independent noise with variance \eqn{s_j^2}. \eqn{\sigma_a^2} is estimated by
#' maximum likelihood from the fit's marginal residuals, under a random intercept by area with
#' error variance \eqn{\sigma_a^2 + s_j^2}, without weights. It is returned in \code{ea_term}.
#' Point estimates are unchanged. With \code{uncertainty = "simulation"} the EA term acts on the
#' \code{L} Monte Carlo populations instead. Census EAs draw their unit errors with variance
#' \eqn{\sigma_a^2}, while the shrinkage of the sampled areas keeps the full
#' \eqn{\sigma_e^2}. This changes the point estimates as well as the simulation variance,
#' because the back-transformation is nonlinear. Census EAs are drawn independently of the
#' sample, as in the usual EBP. Needs \code{MSE = TRUE}, the parametric bootstrap or
#' \code{uncertainty = "simulation"}, a one-fold model, normal household errors and no
#' \code{MSE_pop_weights}. Defaults to \code{NULL}, the usual bootstrap or simulation.
#' @param ea_id optional name of a column in both \code{smp_data} and \code{pop_data} that
#' identifies census EAs, for \code{ea_noise_var}. A sample row whose id is in the population then
#' shares its EA error with that census EA in each bootstrap replicate. Each id may appear in at
#' most one sample row. Without it, every population row is its own EA and the sample rows draw
#' their EA errors independently.
#' With \code{uncertainty = "simulation"} it only groups population rows into EAs that share
#' one error.
#' @param ea_var optional \eqn{\sigma_a^2} on the transformed scale, used with
#' \code{ea_noise_var} in place of the estimate.
#' @return An object of class "ebp", "povmap" that provides estimators for
#' regional disaggregated indicators and optionally corresponding MSE estimates.
#' Several generic functions have methods for the returned object. For a full
#' list and descriptions of the components of objects of class "povmap",
#' see \code{\link{povmapObject}}.
#' @details For Monte-Carlo approximations and in the parametric bootstrap
#' approach random number generation is used. Thus, a seed is set by the
#' argument \code{seed}. \cr \cr
#' The set of predefined indicators includes the mean, median, four further
#' quantiles (10\%, 25\%, 75\% and 90\%), head count ratio, poverty gap, Gini
#' coefficient and the quintile share ratio. \cr \cr
#' Since the sample observations often cannot be identified in practical
#' applications, a modified approach by Guadarrama et al. (2016) called census
#' EBP is implemented for the point estimation. For the MSE estimation, the
#' bootstrap sample is not extracted from the superpopulation, but generated by
#' the estimated model parameters. The lower the ratio between the sample and
#' the population size, the closer are the results to the proposed approach by
#' Molina and Rao (2010).
#' @references
#' Battese, G.E., Harter, R.M. and Fuller, W.A. (1988). An Error-Components
#' Model for Predictions of County Crop Areas Using Survey and Satellite Data.
#' Journal of the American Statistical Association, Vol.83, No. 401,
#' 28-36.\cr \cr
#' Gonzalez-Manteiga, W. et al. (2008). Bootstrap mean squared error of
#' a small-area EBLUP. Journal of Statistical Computation and Simulation,
#' 78:5, 443-462. \cr \cr
#' Guadarrama, M., Molina, I. and Rao, J.N.K. (2016). A comparison of small area
#' estimation methods for poverty mapping. Joint Issue: Statistics in Transition
#' New Series Survey Methodology, Vol.17, No. 1, 41–66. \cr \cr
#' Guadarrama, M., Molina, I. and Rao, J.N.K. (2018). Small area estimation of
#' general parameters under complex sampling designs. Computational Statistics &
#' Data Analysis, Vol. 121, 20-40. \cr \cr
#' Kreutzmann, A., Pannier, S., Rojas-Perilla, N., Schmid, T., Templ, M.
#' and Tzavidis, N. (2019). The R Package emdi for Estimating and
#' Mapping Regionally Disaggregated Indicators, Journal of Statistical Software,
#' Vol. 91, No. 7, 1--33, <doi:10.18637/jss.v091.i07> \cr \cr
#' Molina, I. and Rao, J.N.K. (2010). Small area estimation of poverty
#' indicators. The Canadian Journal of Statistics, Vol. 38, No.3,
#' 369-385. \cr \cr
#' Social Protection Committee (2001). Report on indicators in the field of
#' poverty and social exclusions, Technical Report, European Union.
#' You, Y., Rao, J.N.K. (2002).  A pseudo-empirical best linear unbiased
#' prediction approach to small area estimation using survey weights. The
#' Canadian Journal of Statistics. Vol. 30, No. 3, 431–439.
#' @seealso \code{\link{povmapObject}}, \code{\link[nlme]{lme}},
#' \code{\link{estimators.povmap}},  \code{\link{plot.povmap}},
#' \code{\link{povmap_summaries}}
#' @examples
#' \donttest{
#' # Loading data - population and sample data
#' data("eusilcA_pop")
#' data("eusilcA_smp")
#'
#' # Example 1: With default setting but na.rm=TRUE
#' povmap_model <- ebp(
#'   fixed = eqIncome ~ gender + eqsize + cash + self_empl +
#'     unempl_ben + age_ben + surv_ben + sick_ben + dis_ben + rent + fam_allow +
#'     house_allow + cap_inv + tax_adj, pop_data = eusilcA_pop,
#'   pop_domains = "district", smp_data = eusilcA_smp, smp_domains = "district",
#'   na.rm = TRUE
#' )
#'
#'
#' # Example 2: With MSE, two additional indicators and function as threshold.
#' povmap_model <- ebp(
#'   fixed = eqIncome ~ gender + eqsize + cash +
#'     self_empl + unempl_ben + age_ben + surv_ben + sick_ben + dis_ben + rent +
#'     fam_allow + house_allow + cap_inv + tax_adj, pop_data = eusilcA_pop,
#'   pop_domains = "district", smp_data = eusilcA_smp, smp_domains = "district",
#'   threshold = function(y) {
#'     0.6 * median(y)
#'   }, transformation = "log",
#'   L = 0, MSE = TRUE, boot_type = "wild", B = 100, custom_indicator =
#'     list(
#'       my_max = function(y) {
#'         max(y)
#'       },
#'       my_min = function(y) {
#'         min(y)
#'       }
#'     ), na.rm = TRUE, cpus = 1, nlme_opt="optim" 
#' )
#'
#' # Example 3: With default setting but na.rm=TRUE under informative sampling.
#' povmap_model <- ebp(
#'   fixed = eqIncome ~ gender + eqsize + cash + self_empl +
#'     unempl_ben + age_ben + surv_ben + sick_ben + dis_ben + rent + fam_allow +
#'     house_allow + cap_inv + tax_adj, pop_data = eusilcA_pop,
#'   pop_domains = "district", smp_data = eusilcA_smp, smp_domains = "district",
#'   weights = "weight", transformation = "log", na.rm = TRUE
#' )
#'
#' # Example 4: With default setting and random effect on the district level
#' # while the output is at state level
#' povmap_model <- ebp(
#'   fixed = eqIncome ~ gender + eqsize + cash + self_empl +
#'     unempl_ben + age_ben + surv_ben + sick_ben + dis_ben + rent + fam_allow +
#'     house_allow + cap_inv + tax_adj, pop_data = eusilcA_pop,
#'   pop_domains = "district", smp_data = eusilcA_smp, smp_domains = "district",
#'   na.rm = TRUE, aggregate_to = "state"
#' )
#'
#' # Example 5: With default setting using pop_weights to get weighted
#' # indicators according to equivalized household size and an using an
#' # custom_indicator using pop_weights
#' povmap_model <- ebp(
#'   fixed = eqIncome ~ gender + eqsize + cash + self_empl +
#'     unempl_ben + age_ben + surv_ben + sick_ben + dis_ben + rent + fam_allow +
#'     house_allow + cap_inv + tax_adj, pop_data = eusilcA_pop,
#'   pop_domains = "district", smp_data = eusilcA_smp, smp_domains = "district",
#'   custom_indicator =
#'     list(HCR_singleHH = function(y, pop_weights, threshold) {
#'                               mean(y[pop_weights == 1] < threshold)
#'                         }
#'     ), na.rm = TRUE, pop_weights = "hhsize"
#' )
#' }
#' @export
#' @importFrom nlme fixed.effects VarCorr lme random.effects varComb varIdent 
#' varFixed
#' @importFrom parallelMap parallelStop parallelLapply parallelLibrary
#' @importFrom parallel detectCores clusterSetRNGStream
#' @importFrom stats as.formula dnorm lm median model.matrix na.omit optimize
#' qnorm quantile residuals rnorm sd fitted ave
#' @importFrom utils flush.console write.table write.csv
#' @importFrom FNN knnx.index
#' @importFrom plm plm index
#' @import data.table
#' @importFrom pracma erf erfinv 

ebp <- function(fixed,
                pop_data,
                pop_domains,
                pop_subdomains = NULL, 
                smp_data,
                smp_domains,
                smp_subdomains = NULL, 
                L = 0,
                threshold = NULL,
                transformation = "log.shift",
                interval = "default",
                MSE = FALSE,
                B = 100,
                seed = 123,
                boot_type = "parametric",
                parallel_mode = ifelse(grepl("windows", .Platform$OS.type),
                  "socket", "multicore"
                ),
                cpus = 1,
                custom_indicator = NULL,
                na.rm = FALSE,
                weights = NULL,
                pop_weights = NULL,
                MSE_pop_weights = NULL, 
                aggregate_to = NULL,
                weights_type = NULL,
                nlme_update_re = FALSE, 
                benchmark = NULL,
                benchmark_type = "ratio",
                benchmark_level = NULL,
                benchmark_weights = NULL,
                nlme_maxiter = 1000,
                nlme_tolerance = 0.000001,
                nlme_opt = "nlminb",
                nlme_optimmethod = "BFGS", 
                nlme_method = "REML",
                nlme_mstol = 0.000001,
                nlme_msmaxiter = 1000, 
                nlme_returnobject = FALSE, 
                rescale_weights = FALSE,
                Ydump = NULL,
                gls_error_var = "henderson",
                gls_negative_var = "truncate",
                household_errors = "normal",
                household_error_draws = "equal",
                area_effects = "normal",
                max_components = 2,
                draw_coefficients = NULL,
                draw_variance_components = FALSE,
                uncertainty = "bootstrap",
                insample_area_effects = "recompute",
                data.table=FALSE,
                indicators = NULL,
                model_parameters = NULL,
                ea_noise_var = NULL,
                ea_id = NULL,
                ea_var = NULL
                ) {
 
   start.time <- Sys.time()
  ebp_check1(
    fixed = fixed, pop_data = pop_data, pop_domains = pop_domains,
    smp_data = smp_data, smp_domains = smp_domains, L = L, transformation=transformation, na.rm = na.rm
  )

  ebp_check2(
    threshold = threshold, transformation = transformation,
    interval = interval, MSE = MSE, boot_type = boot_type, B = B, L= L, 
    custom_indicator = custom_indicator, cpus = cpus, seed = seed,
    na.rm = na.rm, weights = weights, pop_weights = pop_weights,
    weights_type = weights_type, benchmark = benchmark,
    benchmark_type = benchmark_type, benchmark_level = benchmark_level,
    benchmark_weights = benchmark_weights,MSE_pop_weights=MSE_pop_weights,
    smp_subdomains=smp_subdomains, pop_subdomains=pop_subdomains 
  )

  if (!(is.character(gls_error_var) && length(gls_error_var) == 1L &&
        gls_error_var %in% c("henderson", "ols_mse"))) {
    stop("gls_error_var must be \"henderson\" or \"ols_mse\".")
  }
  if (!(is.character(gls_negative_var) && length(gls_negative_var) == 1L &&
        gls_negative_var %in% c("truncate", "redraw"))) {
    stop("gls_negative_var must be \"truncate\" or \"redraw\".")
  }
  if (!identical(gls_error_var, "henderson") && !identical(weights_type, "gls")) {
    stop("gls_error_var applies only to weights_type = \"gls\".")
  }
  ## model_parameters is deprecated. "fixed" was its only working value and is what ebp() does, so existing
  ## scripts that pass it keep running. Drawing parameters is now draw_coefficients and draw_variance_components.
  if (!is.null(model_parameters)) {
    if (!identical(model_parameters, "fixed")) {
      stop("model_parameters is deprecated. Use draw_coefficients and draw_variance_components ",
           "to draw the model parameters.", call. = FALSE)
    }
    warning("model_parameters is deprecated and ignored. ebp() always uses the estimated parameters ",
            "unless draw_coefficients or draw_variance_components is TRUE.", call. = FALSE)
  }
  ebp_opts <- ebp_error_options(
    household_errors = household_errors, area_effects = area_effects,
    max_components = max_components, draw_coefficients = draw_coefficients,
    draw_variance_components = draw_variance_components, uncertainty = uncertainty,
    insample_area_effects = insample_area_effects, household_error_draws = household_error_draws,
    weights_type = weights_type, L = L, MSE = MSE, boot_type = boot_type,
    smp_subdomains = smp_subdomains, pop_subdomains = pop_subdomains,
    MSE_pop_weights = MSE_pop_weights, data.table = data.table, benchmark = benchmark
  )
  ea_on <- !is.null(ea_noise_var)
  if (!ea_on && (!is.null(ea_var) || !is.null(ea_id)))
    stop("ea_var and ea_id need ea_noise_var: the bootstrap sample of an EA-level model needs each EA's sampling noise.")
  if (ea_on || !is.null(ea_id)) {
    .megb_check_ea_args(ea_noise_var, ea_id, ea_var, smp_data, pop_data)
    .ebp_check_ea_setting(ea_on, MSE = MSE, boot_type = boot_type, smp_subdomains = smp_subdomains,
                          pop_subdomains = pop_subdomains, MSE_pop_weights = MSE_pop_weights,
                          household_errors = household_errors, uncertainty = uncertainty)
  }
  if (identical(weights_type, "gls") && isTRUE(MSE) && identical(boot_type, "wild")) {
    stop("boot_type = \"wild\" needs the nlme fit and is not available with weights_type = \"gls\".")
  }

  # Save function call ---------------------------------------------------------

  call <- match.call()
  if (inherits(call$fixed, "name")) {
    call$fixed <- fixed
  }
  # Data manipulation and notational framework ---------------------------------
  if (!is.null(seed)) {
    if (cpus > 1 && parallel_mode != "socket") {
      RNG_kind <- RNGkind()
      set.seed(seed, kind = "L'Ecuyer")
    } else {
      set.seed(seed)
    }
  }

  if (is.null(weights_type) & !is.null(weights)) {
    weights_type <- "nlme"
  }
  
  if (is.null(benchmark_weights) & !is.null(weights)) {
    benchmark_weights <- weights
  }
  
  if (L==0 && is.null(indicators)) {
    #set default indicators to mean, headcount, Poverty_Gap, and Quantiles if calculating expected values 
    #because these are only indicators currently supported
    indicators <- c("Mean","Head_Count","Poverty_Gap")
  }
  

  # The function framework_ebp can be found in script framework_ebp.R
  framework <- framework_ebp(
    pop_data = pop_data,
    pop_domains = pop_domains,
    pop_subdomains = pop_subdomains, 
    smp_data = smp_data,
    smp_domains = smp_domains,
    smp_subdomains = smp_subdomains, 
    aggregate_to = aggregate_to,
    custom_indicator = custom_indicator,
    fixed = fixed,
    threshold = threshold,
    na.rm = na.rm,
    weights = weights,
    pop_weights = pop_weights,
    MSE_pop_weights = MSE_pop_weights, 
    weights_type = weights_type,
    benchmark_level = benchmark_level,
    benchmark_weights = benchmark_weights,
    nlme_maxiter = nlme_maxiter,
    nlme_tolerance = nlme_tolerance,
    nlme_opt = nlme_opt,
    nlme_optimmethod = nlme_optimmethod, 
    nlme_method = nlme_method, 
    nlme_mstol=nlme_mstol, 
    nlme_msmaxiter = nlme_msmaxiter, 
    nlme_returnobject = nlme_returnobject, 
    rescale_weights = rescale_weights,
    model_parameters = "fixed",
    data.table=data.table,
    indicators=indicators,
    ea_vars_smp = if (ea_on) c(if (is.character(ea_noise_var)) ea_noise_var, ea_id) else NULL,
    ea_vars_pop = if (ea_on) ea_id else NULL
  )



  framework$gls_error_var <- gls_error_var
  framework$gls_negative_var <- gls_negative_var
  framework$ebp_opts <- ebp_opts
  ## ea_noise_var with uncertainty = "simulation": the EA term acts on the Monte Carlo populations, so it is
  ## set up inside point_estim(), after the fit (R/ebp_ea_term.R).
  if (ea_on && identical(ebp_opts$uncertainty, "simulation"))
    framework$ea_sim <- list(ea_noise_var = ea_noise_var, ea_id = ea_id, ea_var = ea_var)
  ## glsf: build the census design matrix once, as gen_model() builds it, instead of once per call (once per bootstrap
  ## replicate). Not returned: ebp_out keeps a named subset of the framework. options(povmap.X_pop_cache = FALSE)
  ## restores the per-call build.
  if (!identical(getOption("povmap.X_pop_cache"), FALSE)) {
    pd <- framework$pop_data; pd[[paste0(fixed[2])]] <- seq_len(nrow(pd))
    framework$X_pop_cache <- model.matrix(fixed, pd); rm(pd)
  }

  # Point Estimation -----------------------------------------------------------
  # The function point_estim can be found in script point_estimation.R
  point_estim <- point_estim(
    framework = framework,
    fixed = fixed,
    transformation = transformation,
    interval = interval,
    L = L,
    keep_data = TRUE,
    Ydump = Ydump
  )

  # benchmarking
  if (!is.null(benchmark)) {
    if (is.null(benchmark_level)) {
      point_estim$ind <- benchmark_ebp_national(
        point_estim = point_estim,
        framework = framework,
        fixed = fixed,
        benchmark = benchmark,
        benchmark_type = benchmark_type)
    } else {
      point_estim$ind <- benchmark_ebp_level(
        point_estim = point_estim,
        framework = framework,
        fixed = fixed,
        benchmark = benchmark,
        benchmark_type = benchmark_type,
        benchmark_level = benchmark_level)
    }
    
    if (any(names(point_estim$ind) %in% c("Mean_bench"))) {
      if (any(is.na(point_estim$ind$Mean_bench))) {
        message(strwrap(prefix = " ", initial = "",
                        "Benchmark point estimates for
                          Mean contain missing values. Please check source data"))
      }
    }
    
    if (any(names(point_estim$ind) %in% c("Head_Count_bench"))) {
      if (any(is.na(point_estim$ind$Head_Count_bench))) {
        message(strwrap(prefix = " ", initial = "",
                        "Benchmark point estimates for
                          Head_Count contain missing values. Please check source data"))
      }
      else if(!all(point_estim$ind$Head_Count_bench >= 0 &
                   point_estim$ind$Head_Count_bench <= 1)){
        message(strwrap(prefix = " ", initial = "",
                        "Please note that benchmark point estimates for
                          Head_Count are outside the expected range [0,1]."))
      }
    }
  }



  # MSE Estimation -------------------------------------------------------------

  sim_mse <- attr(point_estim$ind, "simulation_mse")
  attr(point_estim$ind, "simulation_mse") <- NULL

  if (MSE == TRUE) {

    # uncertainty = "simulation": the MSE, the variance across the L Monte Carlo populations around their mean,
    # which is the point estimate (point_estimation.R).
    # Otherwise the parametric bootstrap, which can be found in script mse_estimation.R.
    # ea_noise_var / ea_var: the EA term of the bootstrap (R/ebp_ea_term.R), set up once from the point fit.
    ## Under uncertainty = "simulation" point_estim() has already set it up.
    if (ea_on) framework$ea_term <- if (!is.null(point_estim$ea_term)) point_estim$ea_term else
      .ebp_ea_setup(framework, point_estim, ea_noise_var, ea_id, ea_var)
    mse_estimates <- if (identical(ebp_opts$uncertainty, "simulation")) sim_mse else parametric_bootstrap(
      framework = framework,
      point_estim = point_estim,
      fixed = fixed,
      transformation = transformation,
      interval = interval,
      L = L,
      B = B,
      boot_type = boot_type,
      parallel_mode = parallel_mode,
      cpus = cpus,
      benchmark = benchmark,
      benchmark_type = benchmark_type,
      benchmark_level = benchmark_level
    )



    ebp_out <- list(
      ind = point_estim$ind,
      MSE = mse_estimates,
      transform_param = point_estim[c(
        "optimal_lambda",
        "shift_par"
      )],
      model = point_estim$model,
      model_par = point_estim$model_par,
      framework = framework[c(
        "N_dom_unobs",
        "N_dom_smp",
        "N_subdom_unobs",
        "N_subdom_smp",
        "N_smp",
        "N_pop",
        "smp_domains",
        "smp_data",
        "smp_subdomains",
        "smp_domains_vec",
        "smp_subdomains_vec",
        "pop_domains_vec",
        "pop_subdomains_vec",
        "weights",
        "weights_type",
        "pop_weights"
      )],
      transformation = transformation,
      method = "reml",
      fixed = fixed,
      call = call,
      successful_bootstraps = NULL,
      error_options = ebp_opts[c("household_errors", "area_effects", "max_components",
                                 "draw_coefficients", "draw_variance_components", "uncertainty",
                                 "insample_area_effects", "household_error_draws")]
    )
    if (!is.null(framework$ea_term))
      ebp_out$ea_term <- framework$ea_term[c("sigma_a2", "source", "sigma_u2_ea_fit", "n_ea_pop", "n_sampled_ea_matched")]
  } else {
    ebp_out <- list(
      ind = point_estim$ind,
      MSE = NULL,
      transform_param = point_estim[c(
        "optimal_lambda",
        "shift_par"
      )],
      model = point_estim$model,
      model_par = point_estim$model_par,
      framework = framework[c(
        "N_dom_unobs",
        "N_subdom_unobs",
        "N_dom_smp",
        "N_subdom_smp",
        "N_smp",
        "N_pop",
        "smp_domains",
        "smp_data",
        "smp_subdomains",
        "smp_domains_vec",
        "smp_subdomains_vec",
        "pop_domains_vec",
        "pop_subdomains_vec",
        "weights",
        "weights_type",
        "pop_weights",
        "response",
        "indicator_names"
      )],
      transformation = transformation,
      method = "reml",
      fixed = fixed,
      call = call,
      successful_bootstraps = NULL,
      error_options = ebp_opts[c("household_errors", "area_effects", "max_components",
                                 "draw_coefficients", "draw_variance_components", "uncertainty",
                                 "insample_area_effects", "household_error_draws")]
    )
  }

  
  end.time <- Sys.time()
  print(round(end.time - start.time,2))
  
  if (cpus > 1 && parallel_mode != "socket") {
    RNGkind(RNG_kind[1]) # restoring RNG type
  }
  class(ebp_out) <- c("ebp", "povmap")
  return(ebp_out)

  
}
