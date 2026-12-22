// The standard ebp indicators of every domain of one Monte Carlo population,
// in one pass. ebp_indicators_cpp() gives the same numbers, to the last bit,
// as the R functions of framework_ebp()'s indicator_list applied to each
// domain (monte_carlo() in point_estimation.R):
// - Each domain is sorted once (a stable sort, as order()), instead of about
//   four times in the R functions.
// - Sums are accumulated in long double in the same order as R's sum(),
//   cumsum() and mean(), and every other operation is the same double
//   operation as in the R code, in the same order.
// - Fused multiply-add contraction is off for this file, so that a compiler
//   targeting FMA instructions cannot merge a multiply and an add that R
//   rounds separately.
#if defined(__clang__)
#pragma clang fp contract(off)
#elif defined(__GNUC__)
#pragma GCC optimize ("fp-contract=off")
#endif
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <vector>
using namespace Rcpp;
typedef long double LD;

namespace {

// mean(c(a, b)) as R computes it (summary.c).
double r_mean2(double a, double b) {
  LD s = (LD)a + (LD)b;
  s /= 2.0L;
  if (std::isfinite((double)s)) {
    LD t = 0.0L;
    t += ((LD)a - s);
    t += ((LD)b - s);
    s += t / 2.0L;
  }
  return (double)s;
}

}  // namespace

// y: the population vector. start: D + 1 offsets into rows. rows: 0-based row
// numbers grouped by domain, in their original order within each domain (no
// domain may be empty). w: population weights. unit_weights: per domain,
// whether its weights are all 1 (the Quantiles function then uses
// quantile(type 7), otherwise wtd.quantile()).
// Columns: Mean, Head_Count, Poverty_Gap, Poverty_Severity, Gini,
// Quintile_Share, Minimum, Maximum, Quantile_5, _10, _25, Median, _75, _90, _95.
// [[Rcpp::export]]
NumericMatrix ebp_indicators_cpp(NumericVector y, IntegerVector start, IntegerVector rows,
                                 NumericVector w, double threshold, LogicalVector unit_weights) {
  const int D = start.size() - 1;
  NumericMatrix out(D, 15);
  const double probs[7] = {0.05, 0.10, 0.25, 0.5, 0.75, 0.9, 0.95};
  std::vector<double> yy, ww, ys, wsrt, rw;
  std::vector<int> ord;
  for (int d = 0; d < D; ++d) {
    const int a = start[d], n = start[d + 1] - a;
    yy.resize(n); ww.resize(n);
    for (int i = 0; i < n; ++i) { yy[i] = y[rows[a + i]]; ww[i] = w[rows[a + i]]; }

    // Mean and Head_Count: weighted.mean(x, w) = sum((x * w)[w != 0]) / sum(w).
    // Poverty_Gap and Poverty_Severity: sums over y < threshold, over sum(w).
    LD sw = 0, sxw = 0, shc = 0, spg = 0, sps = 0;
    for (int i = 0; i < n; ++i) {
      sw += ww[i];
      if (ww[i] != 0) {
        sxw += yy[i] * ww[i];
        shc += (double)(yy[i] < threshold) * ww[i];
      }
      if (yy[i] < threshold) {
        const double g = 1 - (yy[i] / threshold);
        spg += g * ww[i];
        sps += (g * g) * ww[i];
      }
    }
    const double SW = (double)sw;
    out(d, 0) = (double)sxw / SW;
    out(d, 1) = (double)shc / SW;
    out(d, 2) = (double)spg / SW;
    out(d, 3) = (double)sps / SW;

    // One stable sort of the domain, as order(y) and sort(y).
    ord.resize(n);
    for (int i = 0; i < n; ++i) ord[i] = i;
    std::stable_sort(ord.begin(), ord.end(), [&](int i, int j) { return yy[i] < yy[j]; });
    ys.resize(n); wsrt.resize(n);
    for (int i = 0; i < n; ++i) { ys[i] = yy[ord[i]]; wsrt[i] = ww[ord[i]]; }

    // Gini: auc = sum((cumsum(c(0, (y * w)[1:(n - 1)])) + (y * w) / 2) * w).
    {
      LD auc = 0, syw = 0;
      if (n == 1) {
        // (y * w)[1:0] is (y * w)[1], so the cumsum has two elements and
        // (y * w) / 2 and w are recycled.
        const double yw = ys[0] * wsrt[0];
        auc += (0 + (yw / 2)) * wsrt[0];
        auc += (yw + (yw / 2)) * wsrt[0];
        syw += yw;
      } else {
        LD cs = 0;
        for (int i = 0; i < n; ++i) {
          const double c = (double)cs;
          const double yw = ys[i] * wsrt[i];
          auc += (c + (yw / 2)) * wsrt[i];
          cs += yw;
          syw += yw;
        }
      }
      const double A = ((double)auc / SW) / (double)syw;
      out(d, 4) = 1 - (2 * A);
    }

    // wtd.quantile(): rw = cumsum(w) / sum(w), first rw >= p, the mean of
    // two values on a tie. A domain whose weights sum to 0 or less has none.
    const bool has_w = SW > 0;
    rw.resize(n);
    {
      LD cs = 0;
      for (int i = 0; i < n; ++i) { cs += wsrt[i]; rw[i] = (double)cs / SW; }
    }
    auto wq = [&](double p) -> double {
      if (!has_w) return NA_REAL;
      int sel = -1;
      for (int i = 0; i < n; ++i) if (rw[i] >= p) { sel = i; break; }
      if (sel < 0) return NA_REAL;
      if (rw[sel] == p) return sel + 1 < n ? r_mean2(ys[sel], ys[sel + 1]) : NA_REAL;
      return ys[sel];
    };

    // Quintile_Share.
    {
      const double q1 = wq(0.2), q4 = wq(0.8);
      if (ISNAN(q1) || ISNAN(q4)) {
        out(d, 5) = NA_REAL;
      } else {
        LD s4 = 0, w4 = 0, s1 = 0, w1 = 0;
        for (int i = 0; i < n; ++i) {
          if (yy[i] > q4) { s4 += ww[i] * yy[i]; w4 += ww[i]; }
          if (yy[i] <= q1) { s1 += ww[i] * yy[i]; w1 += ww[i]; }
        }
        out(d, 5) = ((double)s4 / (double)w4) / ((double)s1 / (double)w1);
      }
    }

    // Minimum and Maximum.
    out(d, 6) = ys[0];
    out(d, 7) = ys[n - 1];

    // Quantiles: quantile(type 7) with unit weights, else wtd.quantile().
    for (int k = 0; k < 7; ++k) {
      const double p = probs[k];
      if (unit_weights[d]) {
        const double index = 1 + std::max(n - 1, 0) * p;
        const double lo = std::floor(index), hi = std::ceil(index);
        double qs = ys[(int)lo - 1];
        const double xh = ys[(int)hi - 1];
        if (index > lo && xh != qs) {
          const double h = index - lo;
          qs = (1 - h) * qs + h * xh;
        }
        out(d, 8 + k) = qs;
      } else {
        out(d, 8 + k) = wq(p);
      }
    }
  }
  return out;
}
