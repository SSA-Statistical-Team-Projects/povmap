# Compiled indicators for ebp's Monte Carlo populations (src/ebp_indicators.cpp).
#
# monte_carlo() computes the indicators of every domain for each of the L
# populations. The R functions of framework$indicator_list sort each domain
# about four times per population, and that loop was about 95% of the time of
# an ebp() call with MSE. ebp_indicators_cpp() computes the standard
# indicators of all domains in one pass, sorting each domain once, and gives
# the same numbers to the last bit. options(povmap.mc_compiled = FALSE)
# restores the R functions.

.mc_ind_names <- c("Mean", "Head_Count", "Poverty_Gap", "Poverty_Severity", "Gini", "Quintile_Share",
                   "Minimum", "Maximum", "Quantile_5", "Quantile_10", "Quantile_25", "Median",
                   "Quantile_75", "Quantile_90", "Quantile_95")
.mc_fun_names <- c("Mean", "Head_Count", "Poverty_Gap", "Poverty_Severity", "Gini", "Quintile_Share",
                   "Minimum", "Maximum", "Quantiles")

# Set up once per monte_carlo() call. NULL when the compiled path does not
# apply: custom indicators, a threshold that is not one number, or an empty
# domain (a factor level without population rows). mc_f, mc_pw, mc_pw_split:
# the domain factor and the population weights, whole and split by domain.
.mc_compiled_setup <- function(framework, mc_f, mc_pw, mc_pw_split) {
  if (identical(getOption("povmap.mc_compiled"), FALSE)) return(NULL)
  fl <- framework$indicator_list
  if (!length(fl) || is.null(names(fl)) || !all(names(fl) %in% .mc_fun_names) || anyDuplicated(names(fl)))
    return(NULL)
  cols <- match(framework$indicator_names, .mc_ind_names)
  if (anyNA(cols)) return(NULL)
  thr <- framework$threshold
  if (!is.numeric(thr) || length(thr) != 1L) return(NULL)
  fi <- as.integer(mc_f)
  counts <- tabulate(fi, nlevels(mc_f))
  if (any(counts == 0L) || length(mc_pw) != length(fi) || !is.numeric(mc_pw)) return(NULL)
  list(start = c(0L, cumsum(counts)),
       rows = order(fi, method = "radix") - 1L,
       w = as.double(mc_pw),
       unit = vapply(mc_pw_split, function(w) length(unique(w)) == 1 & 1 %in% unique(w), logical(1)),
       cols = cols, threshold = as.double(thr))
}

# The indicators of one population as monte_carlo() stores them (domains in
# rows, in the order of the factor levels, indicators in columns), or NULL for
# a population with missing values, which the R functions handle.
.mc_compiled_ind <- function(y, K) {
  if (!is.double(y) || anyNA(y)) return(NULL)
  ebp_indicators_cpp(y, K$start, K$rows, K$w, K$threshold, K$unit)[, K$cols, drop = FALSE]
}
