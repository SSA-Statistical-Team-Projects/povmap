// The OpenMP thread count that parallel regions without their own num_threads
// clause use in this process. xgboost copies a booster (XGDuplicate) with that
// default, all cores, even when the booster's nthread is 1, and the idle
// threads keep spinning. The thread count does not change any result.
#include <Rcpp.h>
#ifdef _OPENMP
#include <omp.h>
#endif

// Sets the default to n (when n >= 1) and returns the previous default, or 0
// without OpenMP.
// [[Rcpp::export]]
int omp_default_threads_cpp(int n) {
#ifdef _OPENMP
  const int old = omp_get_max_threads();
  if (n >= 1) omp_set_num_threads(n);
  return old;
#else
  (void)n;
  return 0;
#endif
}
