// Sums of the columns of X within groups, as tapply(X[, j], g, sum) computes
// them: a long double sum over each group's rows in their original order.
// Used by the EA-term log-likelihood (.megb_ea_loglik), which optim() calls
// many times per fit. g: 1-based group of each row, every group non-empty.
#include <Rcpp.h>
#include <vector>
using namespace Rcpp;

// [[Rcpp::export]]
NumericMatrix group_sums_cpp(NumericMatrix X, IntegerVector g, int n_groups) {
  const int n = X.nrow(), k = X.ncol();
  if (g.size() != n) stop("group_sums_cpp: g must have one value per row of X.");
  std::vector<long double> acc((size_t)n_groups * k, 0.0L);
  for (int j = 0; j < k; ++j) {
    const double* x = &X(0, j);
    long double* a = &acc[(size_t)j * n_groups];
    for (int i = 0; i < n; ++i) a[g[i] - 1] += x[i];
  }
  NumericMatrix out(n_groups, k);
  for (size_t t = 0; t < acc.size(); ++t) out[t] = (double)acc[t];
  return out;
}
