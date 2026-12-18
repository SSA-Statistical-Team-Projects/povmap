# bootstrap_method = "mdn": the residual bootstrap of Merfeld, Dang and Newhouse (2025), as in the replication script
# xgbootstrap_weightedbs.R of the REStat package (commit 39374ac). It differs from xgb()'s own residual bootstrap in
# where the residuals come from, how they are drawn and how the interval is formed:
#   - the area residual of a sampled domain is its direct estimate (survey-weighted mean of the transformed outcome)
#     minus the population-weighted mean of the predictions over ALL its census cells, not the mean residual of the
#     sampled cells, which the boosters fit closely;
#   - the sub-area residual is the sub-area's direct estimate minus its prediction, not demeaned within the domain;
#   - both pools are drawn with probability proportional to the draw weights (design weight times sampled households
#     in the paper) and centred on their draw-probability-weighted mean;
#   - there is no refit: each replicate adds a sub-area draw to every census cell and an area draw to every domain;
#   - transformation "no": the percentile interval of the replicates; "arcsin": the replicates are back-transformed
#     cell by cell and aggregated, and their percentile interval is shifted by the point estimate minus their mean.
# The point estimate is the population-weighted mean of the (back-transformed, clamped) cell predictions, as in the
# paper, with no smearing.

.xgb_check_mdn <- function(bootstrap_type, benchmark, configs, transformation, interval_scale, boot_estimates,
                           area_pool, sub_pool, area_deflate, sub_deflate, pool_tune, explicit_pools) {
  bad <- function(...) stop("bootstrap_method = \"mdn\" ", ..., call. = FALSE)
  if (bootstrap_type != "residual") bad("is a residual bootstrap: use bootstrap_type = \"residual\".")
  if (!is.null(benchmark)) bad("has no benchmarking. Leave benchmark NULL.")
  if (!is.null(configs)) bad("fits a single configuration. Leave configs NULL.")
  if (!transformation %in% c("no", "arcsin")) bad("is implemented for transformation \"no\" and \"arcsin\", as in the paper.")
  if (interval_scale != "natural") bad("forms its own interval. Leave interval_scale at \"natural\".")
  if (isTRUE(boot_estimates)) bad("uses the paper's point estimate. Leave boot_estimates FALSE.")
  if ((explicit_pools[["area_pool"]] && area_pool != "in_sample") || (explicit_pools[["sub_pool"]] && sub_pool != "in_sample") ||
      isTRUE(area_deflate) || isTRUE(sub_deflate) || !is.null(pool_tune))
    bad("builds its own residual pools. Leave area_pool, sub_pool, area_deflate, sub_deflate and pool_tune unset.")
  invisible(TRUE)
}

# pop: one row per census cell with the cell's sub-area, domain, population weight and prediction hat_t (model scale).
# smp: one row per sample row with sub-area, domain, transformed outcome y_t, survey weight w and draw weight dw,
#   and optionally adw, the domain's own area draw weight (constant within domain), used in place of summed dw.
# Returns the domain table (Domain, Mean, Mean_agg, Var, Lower, Upper) in the order of `domains_out`, and the replicates.
.xgb_mdn_bootstrap <- function(pop, smp, transformation, B, conf_level, weighted_draws, domains_out) {
  clamp <- function(z) if (transformation == "arcsin") pmin(pmax(z, 0), asin(1)) else z
  back <- function(z) if (transformation == "arcsin") sin(clamp(z))^2 else z
  hat <- clamp(pop$hat_t)
  dom_pop <- as.character(pop$domain); w_pop <- pop$w
  wmean <- function(x, g, w) { s <- rowsum(x * w, g, reorder = FALSE); n <- rowsum(w, g, reorder = FALSE)
                               stats::setNames(as.numeric(s / n), rownames(s)) }
  area_hat <- wmean(hat, dom_pop, w_pop)

  ## sub-area and area direct estimates (survey-weighted, model scale)
  keep <- as.character(smp$sub) %in% as.character(pop$sub)
  if (!all(keep)) {
    warning(sprintf("bootstrap_method = \"mdn\": %d sample row(s) whose sub-area is not in pop_data are left out of the residual pools.",
                    sum(!keep)), call. = FALSE)
    smp <- smp[keep, , drop = FALSE]
  }
  sub_chr <- as.character(smp$sub)
  sub_direct <- wmean(smp$y_t, sub_chr, smp$w)
  sub_dom <- as.character(smp$domain)[match(names(sub_direct), sub_chr)]
  sub_hat <- hat[match(names(sub_direct), as.character(pop$sub))]
  r_sub <- as.numeric(sub_direct - sub_hat)
  area_direct <- wmean(smp$y_t, as.character(smp$domain), smp$w)
  r_area <- as.numeric(area_direct - area_hat[names(area_direct)])

  ## draw probabilities: summed draw weights of the sub-area and of the domain, or equal
  if (weighted_draws) {
    p_sub <- as.numeric(rowsum(smp$dw, sub_chr, reorder = FALSE)[names(sub_direct), 1])
    p_area <- if (is.null(smp$adw)) as.numeric(rowsum(smp$dw, as.character(smp$domain), reorder = FALSE)[names(area_direct), 1])
              else as.numeric(smp$adw[match(names(area_direct), as.character(smp$domain))])
  } else {
    p_sub <- rep(1, length(r_sub)); p_area <- rep(1, length(r_area))
  }
  p_sub <- p_sub / sum(p_sub); p_area <- p_area / sum(p_area)
  r_sub <- r_sub - sum(p_sub * r_sub)
  r_area <- r_area - sum(p_area * r_area)

  doms <- names(area_hat)
  cell_dom <- match(dom_pop, doms)
  n_cell <- length(hat); n_dom <- length(doms)
  rep_mat <- matrix(NA_real_, B, n_dom, dimnames = list(NULL, doms))
  for (j in seq_len(B)) {
    s <- hat + r_sub[sample.int(length(r_sub), n_cell, replace = TRUE, prob = p_sub)]
    ad <- r_area[sample.int(length(r_area), n_dom, replace = TRUE, prob = p_area)]
    rep_mat[j, ] <- if (transformation == "arcsin") wmean(back(s + ad[cell_dom]), dom_pop, w_pop)[doms]
                    else wmean(s, dom_pop, w_pop)[doms] + ad
  }

  point <- if (transformation == "arcsin") wmean(back(hat), dom_pop, w_pop)[doms] else area_hat[doms]
  a <- (1 - conf_level) / 2
  q <- apply(rep_mat, 2, stats::quantile, probs = c(a, 1 - a), names = FALSE)
  shift <- if (transformation == "arcsin") point - colMeans(rep_mat) else 0
  lower <- q[1, ] + shift; upper <- q[2, ] + shift
  if (transformation == "arcsin") { lower <- pmax(lower, 0); upper <- pmin(upper, 1) }
  out <- data.frame(Domain = doms, Mean = as.numeric(point), Mean_agg = as.numeric(back(area_hat[doms])),
                    Var = as.numeric(apply(rep_mat, 2, stats::var)), Lower = as.numeric(lower), Upper = as.numeric(upper),
                    stringsAsFactors = FALSE)
  idx <- match(as.character(domains_out), out$Domain)
  list(table = out[idx, , drop = FALSE], replicates = rep_mat[, idx, drop = FALSE],
       pools = list(sub = data.frame(sub_domain = names(sub_direct), domain = sub_dom, resid = r_sub, prob = p_sub),
                    area = data.frame(domain = names(area_direct), resid = r_area, prob = p_area)))
}
