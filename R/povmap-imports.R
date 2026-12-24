# Package-level imports. Functions are imported one by one, so that
# whole-package imports do not mask each other.
#' @importFrom dplyr %>% across everything group_by inner_join left_join
#' @importFrom dplyr summarise summarize
#' @importFrom rlang %||%
#' @importFrom stats lm.wfit mad rbinom reformulate setNames uniroot
#' @importFrom utils setTxtProgressBar txtProgressBar
NULL

# Names used through non-standard evaluation (data.table, ggplot2, foreach)
# or bound in closure environments built with list2env() in megb.
utils::globalVariables(c(
  # data.table and ggplot2 columns
  "Domain.V1", "pop_weights.V1", "Direct", "Predicted", "area.p",
  # foreach iterator
  "j",
  # megb closure environments
  ".sigma2", ".transf", ".ls_lam",
  ".bm", ".fixed_bm", ".bm_level", ".bm_w_var", ".fwk", ".fixed", ".bm_type",
  ".bm_cache", ".corr_bt", ".add_bm",
  ".cov_names", ".dom_name", ".pop_data", ".gradient_params", ".formula_re",
  ".max_iterations", ".error_tolerance", ".gbm_engine", ".smp_weights_vec",
  ".cv_folds", ".early_stopping", ".cv_nfold", ".fold_pred", ".smp_data", ".Y",
  ".predict_sampled", ".predict_unsampled", ".corrected_bt", ".pw_pop",
  ".cell_orig", ".pw", ".benchmark_fn", ".em_stop", ".em_combine",
  ".rep_seeds", ".estim_f", ".boots_sample"
))
