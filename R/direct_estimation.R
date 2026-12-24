#' Direct estimation of disaggregated indicators
#'
#' Function \code{direct} estimates indicators only based on sample information.
#' The variance can be estimated by a linearized (ultimate cluster) estimator,
#' by a cluster bootstrap, by a household level naive or calibrated bootstrap,
#' or by a Horvitz-Thompson approximation. The estimation is adapted from the
#' estimation of direct indicators in package \pkg{laeken},\pkg{SAE}, and
#' \pkg{UPSvarApprox}.
#'
#' @param y a character string indicating the variable that is used for
#' estimating the indicators. The variable must be contained in the sample data.
#' @param smp_data survey data containing variable y as well as sampling
#' domains, and weights if selected.
#' @param smp_domains a character containing the name of a variable
#' that indicates domains in the sample data. The variable must be numeric or a
#' factor.
#' @param weights a character string containing the name of a variable for
#' the sampling weights in the sample data. This argument is optional and defaults
#' to \code{NULL}.
#' @param design an older name for \code{strata}. It is used as \code{strata}
#' when \code{strata} is \code{NULL}. Defaults to \code{NULL}.
#' @param threshold a number defining a threshold. Alternatively, a threshold may
#' be defined as a \code{function} of \code{y} and \code{weights} returning a
#' numeric value. Such a function will be evaluated once for the point
#' estimation and in each iteration of the parametric bootstrap. See Example 2
#' for using a function as threshold.  A threshold is needed for calculation e.g.
#' of head count ratios and poverty gaps. The argument defaults to \code{NULL}.
#' In this case, the threshold is set to 60\% of the median of the variable that
#' is selected as \code{y} similarly to the at-risk-of-poverty rate used in the
#' EU (see also \cite{Social Protection Committee 2001}). However, any desired
#' threshold can be chosen.
#' @param var if \code{TRUE}, estimates for the variance are calculated using a
#' naive or calibrated bootstrap. Defaults to \code{FALSE}.
#' @param boot_type a character string containing the name of the bootstrap
#' specification. Either a \code{"naive"} or a \code{"calibrate"} bootstrap can
#' be used. See also \code{\link[laeken]{bootVar}}. Defaults to \code{naive}.
#' @param B a number determining the number of bootstrap populations for the
#' bootstrap variance. Defaults to \code{50}.
#' @param seed an integer to set the seed for the random number generator. Random
#' number generation is used in the bootstrap approach. If seed is set to
#' \code{NULL}, seed is chosen randomly. Defaults to \code{123}.
#' @param X_calib a numeric matrix including calibration variables if the calibrated
#' bootstrap is chosen. Defaults to NULL.
#' @param totals a numeric vector providing the population totals if the calibrated
#' bootstrap is chosen. If a vector is chosen, the length of the vector needs to
#' equal the number of columns in X_calib. Defaults to \code{NULL}. In this case,
#' the sampling weights are used to calculate the totals.
#' @param custom_indicator a list of functions containing the indicators to be
#' calculated additionally. Such functions must and must only depend on the
#' target variable \code{y}, the \code{weights} and the
#' \code{threshold} (numeric value) (see Example 3) even though some arguments
#' might not be used in the additional function. Defaults to \code{NULL}.
#' @param HT if TRUE use Horvitz Thompson estimator. Setting \code{var_method}
#' to \code{"HT"} has the same effect.
#' @param HTmethod a string indicating the method to be used to estimate the variance 
#' when HT=TRUE. Options are "Simple","Hajek","Deville2","Deville3","Brewer1","Rosen", 
#' and "FixedPoint". Defaults to "Simple", which is taken from the R \pkg{SAE} package
#' and assumes that units are sampled independently and that the population size equals the sum
#' of the sampling weights. Other options are taken from the "class 2" options in the 
#' \pkg{UPSvarApprox} package and documented there. For the mean, the head
#' count ratio and the poverty gap, the formula is applied to the household
#' variable centered on the domain mean, so it estimates the variance of a
#' domain mean or rate. It treats households as sampled independently and does
#' not account for clustering.
#' @param cluster a character string with the name of the variable that
#' identifies the primary sampling units (PSUs) in the sample data. When it is
#' supplied, the variance accounts for the clustering of households within
#' PSUs. Defaults to \code{NULL}.
#' @param strata a character string with the name of the variable that
#' identifies the sampling strata. It is used only by the linearized variance
#' and the cluster bootstrap. A stratum may hold a single PSU within a domain.
#' See Details. Defaults to \code{NULL}.
#' @param var_method a character string that selects the variance estimator.
#' \code{"linearized"} uses the linearized (ultimate cluster) variance for the
#' mean, the head count ratio and the poverty gap, and the cluster bootstrap for
#' the other indicators. \code{"cluster_bootstrap"} uses the cluster bootstrap
#' for all indicators. \code{"bootstrap"} uses the household level bootstrap
#' selected by \code{boot_type}, which ignores clustering. \code{"HT"} uses the
#' Horvitz-Thompson approximation selected by \code{HTmethod}. Defaults to
#' \code{NULL}. In this case, \code{"linearized"} is used when \code{cluster}
#' is supplied. Otherwise \code{"bootstrap"} is used with a warning that
#' clustering is ignored. See Details.
#' @param single_psu a character string that sets the treatment of domains, or
#' domain by stratum cells, with a single PSU under the linearized variance and
#' the cluster bootstrap. With \code{"smooth"}, the variance is the household
#' level variance plus a pooled between PSU variance. See Details. With
#' \code{"na"}, the variance is \code{NA}. Defaults to \code{"smooth"}.
#' @param deff_group a character vector with the names of one or more
#' variables, such as zone and region, within which the between PSU variance is
#' pooled for the smoothing of single PSU cells. Give them from the finest to
#' the coarsest level. Each variable must be constant within each domain. When
#' \code{strata} is given, the pool is formed by \code{deff_group} and stratum
#' label, such as urban and rural. If the pool at one level is too small or
#' not positive, the next coarser level is used, then the stratum label alone,
#' and finally all cells. Defaults to \code{NULL}. In this case, the pool
#' covers all cells of the same stratum label.
#' @param smooth_min_psu the smallest number of PSUs, in the cells with two
#' or more PSUs, that a pool must hold to be used for smoothing. Defaults to
#' 20. Smaller values overstate the variance. See Details.
#' @param lin_correction a character string that sets the linearized variance
#' that is reported for domains with two or more PSUs. \code{"cr2"} uses the
#' bias reduced (CR2) variance with the working model set by
#' \code{cr2_model}. \code{"standard"} uses the factor m / (m - 1), as in the
#' \pkg{survey} package. See Details. Defaults to \code{"cr2"}.
#' @param smooth_correction a character string that sets the same choice for
#' the linearized variances that are pooled to smooth single PSU cells.
#' Defaults to \code{"cr2"}.
#' @param cr2_model a character string with the working model of the CR2
#' variance. \code{"equal"} assumes that all PSU means in a cell have the same
#' variance. This gives the weight corrected variance described in Details.
#' \code{"inverse_share"} assumes that the variance of a PSU mean is
#' proportional to one over its share of the cell weight, as for PSUs whose
#' size drives their weight. Defaults to \code{"equal"}.
#' @param stratum_share a character string with the name of a variable that
#' holds the known population share of each stratum in the weight of its
#' domain. It must be constant within each domain by stratum cell, and the
#' shares of a domain should sum to one. It requires \code{strata}. Defaults
#' to \code{NULL}. In this case, the shares are estimated from the sample
#' weights.
#' @param center a data frame with model estimates used to center the variance
#' of cells in which every household has the same value, such as a head count
#' ratio of zero. It has a column \code{Domain}, the column named by
#' \code{strata} when strata are given, and one or more of the columns
#' \code{Mean}, \code{Head_Count} and \code{Poverty_Gap}. Defaults to
#' \code{NULL}. In this case, such cells get a variance of zero with a
#' warning.
#' @param fpc a character string with the name of a numeric variable in
#' \code{smp_data} for the finite population correction of the linearized
#' variance. It holds, for each household, either the number of PSUs in the
#' population of its domain by stratum cell, or the share of those PSUs that
#' were sampled. Values above one are read as numbers of PSUs, and values of at
#' most one as shares. It must be constant within each cell and requires
#' \code{cluster}. Defaults to \code{NULL}, in which case PSUs are treated as
#' drawn with replacement. See Details.
#' @param na.rm if \code{TRUE}, observations with \code{NA} values are deleted
#' from the sample data. Defaults to \code{FALSE}.
#' @return An object of class "direct", "emdi" that provides direct estimators
#' for regional disaggregated indicators and optionally corresponding variance
#' estimates. Several generic functions have methods for the
#' returned object. For a full list and descriptions of the components of objects
#' of class "emdi", see \code{\link{povmapObject}}. The object also holds
#' \code{var_method}, the variance method that was used, and \code{deff}, a
#' data frame with the pooled between PSU variance \code{between_var}, the
#' level of \code{deff_group} it was pooled at, the number of PSUs in the
#' pool, and the design effects \code{deff} and \code{deff1}, by group of the
#' finest level of \code{deff_group}, stratum label and indicator, when single
#' PSU cells were smoothed. \code{variance_info} is a data frame with one row
#' per indicator. It counts the domain by stratum cells, the single PSU cells,
#' the smoothed cells (single PSU cells and centered cells) whose between
#' PSU variance was pooled above their \code{deff_group}
#' (\code{single_cells_national_B}), the smoothed cells whose between PSU
#' variance was set to zero, the cells in which every
#' household has the same value and how many of them were centered on
#' \code{center}, and the cells in which the CR2 variance could not be
#' computed (\code{cr2_fallback}). \code{cr2_fallback} lists the
#' indicators and domains of those cells. Each nonzero count also gives a
#' warning.
#' @details The set of predefined indicators includes the mean, median, four
#' further quantiles (10\%, 25\%, 75\% and 90\%), head count ratio, poverty gap,
#' Gini coefficient and the quintile share ratio.
#'
#' The linearized variance treats each domain as a separate population. The
#' threshold is treated as fixed. PSUs are treated as sampled with
#' replacement within strata. This is the ultimate cluster approximation. No
#' finite population correction is applied unless \code{fpc} is given. Where
#' a large share of the PSUs of an area is sampled, the variance is then
#' overstated. In a
#' simulation for Malawi, the overstatement was about 10 to 30 percent for
#' areas with many PSUs.
#'
#' Without strata, a domain is one cell. With strata, each domain by stratum
#' cell h gets its own variance \eqn{V_{dh}} of its weighted mean, and
#' \deqn{V_d = \sum_h S_h^2 V_{dh},} where \eqn{S_h} is the share of the
#' cell in the weight of the domain. \eqn{S_h} is estimated from the sample
#' weights, or taken from \code{stratum_share} when the population shares are
#' known. The variation of estimated shares is ignored. Strata are never
#' collapsed, and a cell may hold a single PSU.
#'
#' Let a cell have m PSUs, with \eqn{a_c} the share of PSU c in the weight of
#' the cell, \eqn{\bar y_c} the weighted PSU mean and \eqn{\bar y} the
#' weighted cell mean. With \code{lin_correction = "standard"}, each household
#' gets \eqn{z_i = w_i (y_i - \bar y_d) / W_d}, the PSU totals \eqn{t_c} of
#' \eqn{z_i} are compared with their stratum mean, and the variance is
#' \eqn{m_h / (m_h - 1) \sum_c (t_c - \bar t_h)^2}. For a domain whose
#' strata all have two or more PSUs this gives the same result as
#' \code{survey::svyby} with \code{svymean} when PSUs and strata are nested
#' within domains. It matches \code{survey::svyby} only when no model
#' estimate is supplied in \code{center}. The factor is exact only when all PSUs carry the same
#' share of the weight. Otherwise the estimator is biased downward, because a
#' PSU with a large share pulls the mean toward itself.
#'
#' With \code{lin_correction = "cr2"}, the bias reduced linearization (CR2)
#' of Bell and McCaffrey (2002) removes this bias under a working model for
#' the variances of the PSU means. With \code{cr2_model = "equal"}, all PSU
#' means have the same variance \eqn{\sigma^2}. Its unbiased estimate is
#' \deqn{\hat\sigma^2 = \sum_c a_c (\bar y_c - \bar y)^2 / (1 - \sum_c
#' a_c^2),} and the variance of the cell mean is
#' \eqn{\hat\sigma^2 \sum_c a_c^2}. This is the weight corrected variance.
#' With equal shares it equals the standard variance. With
#' \code{cr2_model = "inverse_share"}, the variance of PSU mean c is
#' proportional to \eqn{1 / a_c}, and each squared PSU deviation
#' \eqn{a_c^2 (\bar y_c - \bar y)^2} is scaled by \eqn{1 / (1 - a_c)}.
#' Both forms exist whenever the cell has two or more PSUs, including
#' cells with two PSUs. If a cell cannot be computed, the standard factor is
#' used, the cell is counted in \code{variance_info} and a warning is given.
#' In simulations with unequal PSU sizes and weights, the standard estimator
#' was 10 to 13 percent too low. The CR2 variance with \code{"equal"} was
#' within 3 percent of the true variance, and with \code{"inverse_share"}
#' about 5 percent too low.
#'
#' A cell in which every household has the same value, such as a head count
#' ratio of zero, has a linearized variance of zero. If \code{center} gives a
#' model estimate \eqn{\tilde y} for the cell, the cell is treated like a
#' single PSU cell, whatever its number of PSUs. Its variance is
#' \eqn{V_{hh} + B \sum_c a_c^2}, where \eqn{V_{hh}} is the household level
#' variance with households centered on \eqn{\tilde y} and B is the pooled
#' between PSU variance described below. With one PSU, \eqn{\sum_c a_c^2 = 1}.
#' Supplying \code{center} therefore changes the variance of one status cells
#' under every choice of \code{lin_correction} and \code{cr2_model}. With
#' \code{"standard"}, a domain with a centered cell uses the sum over its
#' cells, so it no longer matches \code{survey::svyby}. Without
#' \code{center}, nothing is centered and \code{"standard"} matches
#' \code{survey::svyby} exactly. One status cells are left out of the pools
#' used for smoothing, centered or not.
#'
#' The cluster bootstrap resamples PSUs within each domain, and within strata
#' where given. It uses the rescaled bootstrap of Rao and Wu (1988). In a cell
#' with m PSUs, m - 1 PSUs are drawn with replacement and the weights are scaled
#' by m / (m - 1). This makes the bootstrap variance of a mean agree with the
#' linearized variance on average. A threshold function is evaluated again in
#' each replicate. When \code{boot_type = "calibrate"}, each replicate is
#' calibrated to \code{totals}.
#'
#' A cell with a single PSU has no estimate of the between PSU variance. With
#' \code{single_psu = "smooth"}, its variance is its household level variance
#' plus a pooled between PSU variance. The rest of this paragraph describes
#' domains. With strata, it applies in the same way to domain by stratum
#' cells, and the pools are formed within stratum labels. The household level variance is
#' \eqn{V_{hh} = n / (n - 1) \sum_i z_i^2}, with \eqn{z_i} as above. In a
#' domain with one PSU it reflects only the variation within that PSU. The
#' within PSU variance \eqn{W_d} is computed in the same way, but each
#' household is centered on the mean of its own PSU, and the factor is
#' \eqn{n / (n - m)}. In a domain with two or more PSUs, \eqn{U_d - W_d} then
#' estimates the between PSU variance per household times
#' \eqn{\sum_c a_c^2}, where \eqn{U_d} is the linearized variance with
#' \code{smooth_correction}, which is the weight corrected variance by
#' default. Within each group r of \code{deff_group}, the
#' pooled between PSU variance is
#' \eqn{B_r = \sum_d (U_d - W_d) / \sum_d \sum_c a_c^2}, over the domains
#' with two or more PSUs. A single PSU domain has a share of one, so its
#' variance is \eqn{V_{hh} + B_r}. This does not depend on the size of its
#' PSU. A pool is used only if its domains hold at least
#' \code{smooth_min_psu} PSUs and \eqn{B_r} is positive. Otherwise the next
#' coarser level of \code{deff_group} is used, and finally all domains. If
#' the value over all domains is not positive, it is set to zero with a
#' warning, and single PSU domains get only \eqn{V_{hh}}. Because only
#' positive values of \eqn{B_r} are kept, small pools overstate the
#' variance. In a simulation for Malawi, the ratio of the estimated to the
#' true variance of single PSU areas was about 1.35 with
#' \code{smooth_min_psu = 2} and 1.15 with the default of 20. Even the
#' pooled value thus runs about 15 percent high for single PSU areas. The
#' numbers of
#' cells pooled above their group and of cells with a zero value are
#' returned in \code{variance_info}, with a warning. The level used is
#' returned in \code{deff}. The design effects
#' \eqn{deff_r = \sum_d U_d / \sum_d V_{hh,d}} and
#' \eqn{deff1_r = \sum_d U_d / \sum_d W_d} are reported for information. For
#' the mean and rates the variances are computed analytically. For other
#' indicators \eqn{U_d} comes from the cluster bootstrap, and \eqn{V_{hh}} and
#' \eqn{W_d} come from household bootstraps within the domain and within the
#' PSU. Indicators that use the cluster bootstrap still collapse the strata
#' of a domain that has a stratum with a single PSU.
#'
#' In summary, the pooled between PSU variance and centering follow these
#' rules. Without \code{deff_group}, B is pooled nationally within each
#' stratum label, such as urban or rural. With \code{deff_group}, a pool
#' with fewer than \code{smooth_min_psu} PSUs or a non-positive B falls back
#' to the next coarser level, then to the national value for its stratum
#' label, then to all cells, and finally to zero. One status cells are left
#' out of the pools. Centering requires a model estimate in \code{center}.
#' Without one, a domain whose cells are all one status gets a variance of
#' zero, and \code{direct()} warns. \code{lin_correction = "standard"}
#' matches \code{survey::svyby} only when no model estimate is supplied. All
#' linearized variances treat PSUs as drawn with replacement, so they
#' overstate the variance where a large share of the PSUs of a domain is
#' sampled, unless \code{fpc} is given.
#'
#' With \code{fpc}, the linearized variance of the mean, the head count ratio and
#' the poverty gap uses the two stage estimator. Let f be the share of the PSUs
#' of a cell that were sampled. A cell with two or more PSUs gets
#' \eqn{(1 - f) V + f W}, where V is its variance with PSUs drawn with
#' replacement and W its within PSU variance described above (Cochran, 1977,
#' section 11.8). A single PSU cell, or a centered cell, gets
#' \eqn{V_{hh} + (1 - f) B \sum_c a_c^2}. With f = 1, every PSU of the cell
#' was sampled, and only the variance from sampling households within PSUs
#' remains. If a cell has one household per PSU, W cannot be estimated and is
#' set to zero. The pooled between PSU variance B is formed from the variances
#' without the correction. With \code{lin_correction = "standard"} and
#' \code{fpc}, every domain uses the cell level variance. Other indicators ignore
#' \code{fpc}, with a message, and \code{var_method = "cluster_bootstrap"} ignores it
#' with a warning. In a simulation with equal sized PSUs and 12 sampled households per
#' PSU, the variance without the correction was 1.06 to 2.8 times the true
#' variance as f rose from 0.1 to 1, and with it 0.98 to 1.13 times.
#'
#' The variance of a domain with two or three PSUs rests on one or two degrees
#' of freedom. It is unbiased on average across domains but too noisy to use
#' domain by domain. Do not use such variances directly as sampling variances,
#' for example in a Fay-Herriot model. Smooth them first, for example with a
#' generalized variance function or by pooling a design effect across domains.
#' The same applies to the smoothed variances of single PSU domains, which
#' carry the noise of the household level variance.
#'
#' The household level bootstrap (\code{var_method = "bootstrap"}) resamples
#' households from the whole sample and ignores both clustering and strata. With
#' clustered samples it understates the variance, often by a factor close to the
#' design effect.
#' @references
#' Cochran, W. G. (1977). Sampling Techniques, 3rd edition. Wiley,
#' New York. \cr \cr
#' Bell, R. M. and McCaffrey, D. F. (2002). Bias Reduction in Standard Errors
#' for Linear Regression with Multi-Stage Samples. Survey Methodology, 28(2),
#' 169-181. \cr \cr
#' Rao, J. N. K. and Wu, C. F. J. (1988). Resampling Inference with Complex
#' Survey Data. Journal of the American Statistical Association, 83(401),
#' 231-241. \cr \cr
#' Alfons, A. and Templ, M. (2013). Estimation of Social Exclusion Indicators
#' from Complex Surveys: The \R Package \pkg{laeken}. Journal of
#' Statistical Software, 54(15), 1-25.  \cr \cr
#' Social Protection Committee (2001). Report on Indicators in the Field of
#' Poverty and Social Exclusions, Technical Report, European Union.
#' @seealso \code{\link{povmapObject}}, \code{\link[nlme]{lme}},
#' \code{\link{estimators.povmap}}, \code{\link{povmap_summaries}}
#' @examples
#' \donttest{
#' # Loading sample data
#' data("eusilcA_smp")
#'
#' # Example 1: With weights and naive bootstrap
#' emdi_direct <- direct(y = "eqIncome", smp_data = eusilcA_smp,
#' smp_domains = "district", weights = "weight", threshold = 11064.82, var = TRUE,
#' boot_type = "naive", B = 50, seed = 123, X_calib = NULL, totals = NULL,
#' na.rm = TRUE)
#'
#' # Example 2: With function as threshold
#' emdi_direct <- direct(y = "eqIncome", smp_data = eusilcA_smp,
#' smp_domains = "district", weights = "weight", threshold =
#' function(y, weights){0.6 * wtd.quantile(y, weights, 0.5)}, na.rm = TRUE)
#'
#' # Example 3: With custom indicators
#' emdi_direct <- direct(y = "eqIncome", smp_data = eusilcA_smp,
#' smp_domains = "district", weights = "weight", threshold = 10859.24,
#' var = TRUE, boot_type = "naive", B = 50, seed = 123, X_calib = NULL,
#' totals = NULL, custom_indicator = list(my_max = function(y, weights,
#' threshold){max(y)}, my_min = function(y, weights, threshold){min(y)}),
#' na.rm = TRUE)
#'
#' # Example 4: Clustered sample with the linearized variance. The data have no
#' # PSU variable, so groups of households are used as PSUs for illustration.
#' eusilcA_smp$psu <- ave(seq_len(nrow(eusilcA_smp)), eusilcA_smp$district,
#' FUN = function(i) ceiling(seq_along(i) / 5))
#' eusilcA_smp$psu <- paste(eusilcA_smp$district, eusilcA_smp$psu)
#' emdi_direct <- direct(y = "eqIncome", smp_data = eusilcA_smp,
#' smp_domains = "state", weights = "weight", threshold = 11064.82,
#' var = TRUE, cluster = "psu", B = 20, na.rm = TRUE)
#' }
#' @export
#' @importFrom boot boot
#' @importFrom MASS ginv
#' @importFrom stats aggregate runif weighted.mean
#' @importFrom UPSvarApprox approx_var_est 


direct <- function(y,
                   smp_data,
                   smp_domains,
                   weights = NULL,
                   design = NULL,
                   threshold = NULL,
                   var = FALSE,
                   boot_type = "naive",
                   B = 50,
                   seed = 123,
                   X_calib = NULL,
                   totals = NULL,
                   custom_indicator = NULL,
                   na.rm = FALSE,
                   HT = FALSE,
                   HTmethod = "Simple",
                   cluster = NULL,
                   strata = NULL,
                   var_method = NULL,
                   single_psu = "smooth",
                   deff_group = NULL,
                   lin_correction = "cr2",
                   smooth_correction = "cr2",
                   cr2_model = "equal",
                   smooth_min_psu = 20,
                   stratum_share = NULL,
                   center = NULL,
                   fpc = NULL){

  smp_data <- as.data.frame(smp_data)

  if (is.null(strata) && !is.null(design)) {
    strata <- design
  }
  if (identical(var_method, "HT")) {
    HT <- TRUE
  }

  direct_check(y = y, smp_data = smp_data, smp_domains = smp_domains,
               weights = weights, design = design, threshold = threshold,
               var = var, boot_type = boot_type,
               B = B, seed = seed, X_calib = X_calib, totals = totals,
               na.rm = na.rm, custom_indicator = custom_indicator,HT=HT,
               cluster = cluster, strata = strata, var_method = var_method,
               single_psu = single_psu, deff_group = deff_group,
               lin_correction = lin_correction,
               smooth_correction = smooth_correction,
               cr2_model = cr2_model,
               smooth_min_psu = smooth_min_psu,
               stratum_share = stratum_share, center = center, fpc = fpc)

  var_method <- dir_resolve_var_method(var = var, var_method = var_method,
                                       HT = HT, cluster = cluster)

  # Save call ------------------------------------------------------------------
  call <- match.call()

  # Data manipulation and notational framework ---------------------------------

  # The function framework_dir can be found in script framework_direct.R
  framework <- framework_dir(y = y,
                             smp_data = smp_data,
                             smp_domains = smp_domains,
                             weights = weights,
                             threshold = threshold,
                             custom_indicator = custom_indicator,
                             na.rm = na.rm)

  result_point <- mapply( FUN = point_estim_direct,
                          direct_estimator =  framework$indicator_list,
                          indicator_name =  framework$indicator_names,
                          MoreArgs = list(
                            framework = framework,
                            boot_type = boot_type,
                            B = B,
                            seed = seed,
                            X_calib = X_calib,
                            totals = totals
                          ),
                          SIMPLIFY = F
  )

  warnlist <- character()
  deff_info <- NULL
  cr2_fallback <- character(0)
  variance_info <- NULL
  if (var_method %in% c("linearized", "cluster_bootstrap")) {
    res <- direct_cluster_wrapper(framework = framework,
                                  result_point = result_point,
                                  cluster = cluster, strata = strata,
                                  var_method = var_method,
                                  single_psu = single_psu,
                                  deff_group = deff_group,
                                  lin_correction = lin_correction,
                                  smooth_correction = smooth_correction,
                                  cr2_model = cr2_model,
                                  smooth_min_psu = smooth_min_psu,
                                  stratum_share = stratum_share,
                                  center = center, fpc = fpc,
                                  boot_type = boot_type, B = B, seed = seed,
                                  X_calib = X_calib, totals = totals)
    deff_info <- res$deff
    cr2_fallback <- res$cr2_fallback
    variance_info <- res$info
    res <- res$res
  } else if (var == TRUE) {
    envir <- environment()
    res <- mapply(FUN = direct_variance,
                  direct_estimator =  framework$indicator_list,
                  indicator_name =  framework$indicator_names,
                  indicator = result_point,
                  MoreArgs = list(
                    y = framework$y,
                    weights = framework$weights,
                    smp_data = framework$smp_data,
                    smp_domains = framework$smp_domains_vec,
                    design = design,
                    HT = HT,
                    HTmethod = HTmethod, 
                    bootType = boot_type,
                    B = B,
                    seed = seed,
                    X_calib = X_calib,
                    totals = totals,
                    threshold = framework$threshold,
                    envir = envir
                  ),
                  SIMPLIFY = F
    )
    if (length(warnlist) > 0) {
      warning(paste0("For the following domains at least one bootstrap failed ",
                     ", this may be due to a very small sample size. For these domains ",
                     "the variance estimation is based on a reduced number of ",
                     "bootstrap iteration. To see the number of successful" ,
                     " bootstrap iterations for each domain and indicator, have a look at",
                     " the value successful_bootstraps in the returned object."))
    }
  } else {
    res <- result_point
  }
  ####### Putting together the emdi object


  ind <- cbind(res[[1]]$valueByDomain$Domain,
               as.data.frame(lapply(res, function(erg){erg$valueByDomain[,2]}))
  )
  if (!var) {
    MSE <- NULL
    colnames(ind) <- c("Domain", framework$indicator_names)
  } else {
    MSE <- cbind(res[[1]]$varByDomain$Domain,
                 as.data.frame(lapply(res, function(erg){erg$varByDomain[,2]}))
    )
    colnames(MSE) <- colnames(ind) <- c("Domain", framework$indicator_names)
  }
  if (var && var_method == "linearized") {
    dir_warn_zero_variance(MSE, center)
  }

  if (var_method %in% c("linearized", "cluster_bootstrap")) {
    sucInd <- vapply(res, function(erg) {as.numeric(erg$n_success)},
                     numeric(length(levels(framework$smp_domains_vec))))
    sucInd <- matrix(sucInd,
                     nrow = length(levels(framework$smp_domains_vec)),
                     dimnames = list(levels(framework$smp_domains_vec),
                                     framework$indicator_names))
  } else if (length(warnlist) > 0) {
    failed_BS <- do.call(rbind, lapply(strsplit(warnlist, split = ":_:"), t))
    colnames(failed_BS) <- c("Domain", "Indicator")
    failed_BS <- as.data.frame(failed_BS)
    failed_BS$Domain <- factor(failed_BS$Domain,
                               levels = levels(framework$smp_domains_vec))
    failed_BS$Indicator <- factor(failed_BS$Indicator,
                                  levels = framework$indicator_names)
    sucInd <- B - table(failed_BS$Domain, failed_BS$Indicator)
  }
  else {
    failed_BS <- matrix(data = 0,
                        nrow = length(levels(framework$smp_domains_vec)),
                        ncol = length(framework$indicator_names),
                        dimnames = list(levels(framework$smp_domains_vec),
                                        framework$indicator_names)
    )
    sucInd <- B - failed_BS

  }

  direct_out <- list(
    ind = ind,
    MSE = MSE,
    framework = framework[c("N_dom_smp",
                            "N_smp",
                            "smp_domains",
                            "smp_data",
                            "smp_domains_vec")],
    call = call,
    successful_bootstraps = sucInd,
    var_method = var_method,
    deff = deff_info,
    cr2_fallback = cr2_fallback,
    variance_info = variance_info
  )

  class(direct_out) <- c( "direct", "povmap")
  return(direct_out)
}













# Prepares the design information and the bootstrap multipliers once, and
# applies direct_variance_cluster() to every indicator.
direct_cluster_wrapper <- function(framework, result_point, cluster, strata,
                                   var_method, single_psu, deff_group,
                                   lin_correction = "cr2",
                                   smooth_correction = "cr2",
                                   cr2_model = "equal",
                                   smooth_min_psu = 20,
                                   stratum_share = NULL, center = NULL,
                                   fpc = NULL,
                                   boot_type, B, seed, X_calib, totals) {
  smp <- framework$smp_data
  domain <- framework$smp_domains_vec
  cluster_vec <- smp[[cluster]]
  strata_vec <- if (is.null(strata)) NULL else smp[[strata]]
  if (anyNA(cluster_vec) || (!is.null(strata_vec) && anyNA(strata_vec))) {
    stop(strwrap(prefix = " ", initial = "",
                 "The cluster and strata variables must not contain missing
                 values in the observations used for estimation."))
  }
  cells <- dir_design_cells(domain = domain, cluster = cluster_vec,
                            strata = strata_vec)
  dom_levels <- levels(domain)
  if (is.null(deff_group)) {
    group <- data.frame(group = rep("all", length(dom_levels)))
  } else {
    group <- data.frame(lapply(stats::setNames(deff_group, deff_group),
                               function(v) {
      g <- tapply(as.character(smp[[v]]), domain, function(x) unique(x))
      if (any(lengths(g) != 1)) {
        stop(strwrap(prefix = " ", initial = "",
                     paste0("deff_group variable ", v, " must be constant
                            within each domain.")))
      }
      unname(unlist(g[dom_levels]))
    }), stringsAsFactors = FALSE, check.names = FALSE)
  }


  share_vec <- NULL
  if (!is.null(stratum_share)) {
    share_vec <- as.numeric(smp[[stratum_share]])
    ok <- tapply(share_vec, cells$cell_full,
                 function(v) length(unique(v)) == 1 && !anyNA(v))
    if (!all(ok)) {
      stop(strwrap(prefix = " ", initial = "",
                   "stratum_share must be constant and not missing within
                   each stratum of each domain."))
    }
    tot <- tapply(share_vec[!duplicated(cells$cell_full)],
                  as.character(domain)[!duplicated(cells$cell_full)], sum)
    if (any(abs(tot - 1) > 1e-6)) {
      warning(strwrap(prefix = " ", initial = "",
                      paste0("The known stratum shares do not sum to one over
                             the sampled strata in ", sum(abs(tot - 1) > 1e-6),
                             " domain(s). They are used as given.")),
              call. = FALSE)
    }
  }

  fpc_vec <- NULL
  if (!is.null(fpc)) {
    fpc_vec <- dir_fpc_fraction(smp[[fpc]], cells)
    lin_ind <- vapply(framework$indicator_names, function(nm) {
      !is.null(dir_linear_variable(nm, 1, 0))
    }, logical(1))
    if (var_method != "linearized") {
      warning(strwrap(prefix = " ", initial = "",
                      "The finite population correction (fpc) is applied only
                      to the linearized variance. It is ignored with
                      var_method = 'cluster_bootstrap'."), call. = FALSE)
    } else if (!all(lin_ind)) {
      message(strwrap(prefix = " ", initial = "",
                      "The finite population correction (fpc) is applied to the
                      variances of the mean, the head count ratio and the
                      poverty gap. The variances of the other indicators do
                      not use it."))
    }
  }

  center_list <- NULL
  if (!is.null(center)) {
    center <- as.data.frame(center)
    if (!"Domain" %in% names(center)) {
      stop("center must be a data frame with a column Domain.")
    }
    key_smp <- as.character(domain)
    key_ctr <- as.character(center$Domain)
    if (!is.null(strata) && strata %in% names(center)) {
      key_smp <- paste(key_smp, as.character(smp[[strata]]), sep = ":_:")
      key_ctr <- paste(key_ctr, as.character(center[[strata]]), sep = ":_:")
    }
    if (anyDuplicated(key_ctr)) {
      stop(strwrap(prefix = " ", initial = "",
                   "center must have one row per domain, or per domain and
                   stratum when it has a column named as the strata
                   variable."))
    }
    ind_cols <- intersect(names(center),
                          c("Mean", "Head_Count", "Poverty_Gap"))
    center_list <- lapply(stats::setNames(ind_cols, ind_cols), function(nm) {
      as.numeric(center[[nm]])[match(key_smp, key_ctr)]
    })
  }

  n_psu <- cells$n_psu_dom[dom_levels]
  if (any(n_psu < 2)) {
    if (single_psu == "smooth") {
      message(strwrap(prefix = " ", initial = "",
                      paste0(sum(n_psu < 2), " domain(s) have a single PSU.
                      Their variance is the household level variance plus a
                      pooled between PSU variance.")))
    } else {
      message(strwrap(prefix = " ", initial = "",
                      paste0(sum(n_psu < 2), " domain(s) have a single PSU.
                      Their variance is set to NA.")))
    }
  }

  calibrate <- boot_type == "calibrate" && !is.null(framework$weights)
  if (calibrate) {
    X_calib <- as.matrix(X_calib)
    if (is.null(totals)) {
      totals <- apply(X_calib, 2, function(i) sum(i * framework$weights_vec))
    }
  } else {
    X_calib <- NULL
    totals <- NULL
  }

  needs_boot <- var_method == "cluster_bootstrap" ||
    any(vapply(framework$indicator_names, function(nm) {
      is.null(dir_linear_variable(nm, 1, 0))
    }, logical(1)))
  multipliers <- list(psu = NULL, household = NULL, within_psu = NULL)
  if (needs_boot) {
    if (!is.null(seed)) {
      set.seed(seed)
    }
    psu_ids <- unique(cells$psu)
    psu_cell <- cells$cell[match(psu_ids, cells$psu)]
    mult_psu <- dir_rescaled_multipliers(psu_cell, B)
    multipliers$psu <- mult_psu[match(cells$psu, psu_ids), , drop = FALSE]
    if (any(n_psu < 2) && single_psu == "smooth") {
      multipliers$household <- dir_rescaled_multipliers(as.character(domain),
                                                        B)
      multipliers$within_psu <- dir_rescaled_multipliers(cells$psu, B)
    }
  }

  res <- mapply(FUN = direct_variance_cluster,
                direct_estimator = framework$indicator_list,
                indicator_name = framework$indicator_names,
                indicator = unname(result_point),
                MoreArgs = list(y_vec = framework$y_vec,
                                weights_vec = framework$weights_vec,
                                domain = domain,
                                design_cells = cells,
                                var_method = var_method,
                                single_psu = single_psu,
                                deff_group = group,
                                threshold = framework$threshold,
                                multipliers = multipliers,
                                X_calib = X_calib,
                                totals = totals,
                                B = B,
                                lin_correction = lin_correction,
               smooth_correction = smooth_correction,
                                cr2_model = cr2_model,
                                smooth_min_psu = smooth_min_psu,
                                stratum_share = share_vec,
                                center = center_list,
                                fpc = fpc_vec),
                SIMPLIFY = FALSE)
  names(res) <- framework$indicator_names

  deff <- do.call(rbind, lapply(res, function(erg) erg$deff))
  if (!is.null(deff)) {
    rownames(deff) <- NULL
  }
  cr2_fallback <- unique(unlist(lapply(res, function(erg) erg$cr2_fallback)))
  if (length(cr2_fallback) > 0) {
    warning(strwrap(prefix = " ", initial = "",
                    paste0("The CR2 factor could not be formed in ",
                           length(cr2_fallback), " domain(s). The standard
                           factor m / (m - 1) was used there. The domains are
                           listed in the element cr2_fallback of the returned
                           object.")), call. = FALSE)
  }
  info <- do.call(rbind, lapply(res, function(erg) erg$counts))
  if (!is.null(info)) {
    rownames(info) <- NULL
    worst <- function(col) max(info[[col]])
    if (worst("single_cells_national_B") > 0) {
      warning(strwrap(prefix = " ", initial = "",
                      paste0("Up to ", worst("single_cells_national_B"),
                             " smoothed cell(s) per indicator used a
                             between PSU variance pooled above their
                             deff_group. See variance_info and deff.")),
              call. = FALSE)
    }
    if (worst("single_cells_zero_B") > 0) {
      warning(strwrap(prefix = " ", initial = "",
                      paste0("Up to ", worst("single_cells_zero_B"),
                             " smoothed cell(s) per indicator got a pooled
                             between PSU variance of zero. See
                             variance_info.")), call. = FALSE)
    }
    not_centered <- info$one_status_cells - info$one_status_centered
    if (max(not_centered) > 0) {
      warning(strwrap(prefix = " ", initial = "",
                      paste0("Up to ", max(not_centered), " cell(s) per
                             indicator have the same value for every
                             household and no model estimate in center. Their
                             variance is zero. See variance_info.")),
              call. = FALSE)
    }
  }
  list(res = res, deff = deff, cr2_fallback = cr2_fallback, info = info)
}

# Warns when a domain has a linearized variance of exactly zero for the mean,
# the head count ratio or the poverty gap, and no model estimate for that
# domain and indicator was supplied in center.
dir_warn_zero_variance <- function(MSE, center) {
  msgs <- character(0)
  for (nm in intersect(colnames(MSE),
                       c("Mean", "Head_Count", "Poverty_Gap"))) {
    v <- MSE[[nm]]
    zero <- is.finite(v) & v == 0
    if (!any(zero)) next
    has_center <- rep(FALSE, length(v))
    if (!is.null(center) && nm %in% names(center)) {
      ok <- as.character(center$Domain[is.finite(center[[nm]])])
      has_center <- as.character(MSE$Domain) %in% ok
    }
    bad <- zero & !has_center
    if (any(bad)) {
      dom <- as.character(MSE$Domain[bad])
      msgs <- c(msgs, paste0(nm, ": ", sum(bad), " domain(s) (",
                             paste(utils::head(dom, 5), collapse = ", "),
                             if (length(dom) > 5) ", ..." else "", ")"))
    }
  }
  if (length(msgs) > 0) {
    warning(paste0("Some domains have a variance of zero and no model ",
                   "estimate in center. ", paste(msgs, collapse = "; "),
                   ". A zero arises when every household in a domain has the same ",
                   "value, or when all its PSU means are equal. Supply center ",
                   "to give one status domains a variance."),
            call. = FALSE)
  }
  invisible(NULL)
}
