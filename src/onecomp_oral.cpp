#include <Rcpp.h>
#include <cmath>
#ifdef _OPENMP
#include <omp.h>
#endif
using namespace Rcpp;

// [[Rcpp::export]]
NumericMatrix Cpp_onecomp_oral(NumericVector cl, NumericVector v,
                               NumericVector ka, NumericVector ti,
                               Rcpp::Nullable<NumericVector> dose_    = R_NilValue,
                               Rcpp::Nullable<NumericVector> t_start_ = R_NilValue,
                               int n_cores = 1) {
  int n_ind  = cl.size();
  int n_time = ti.size();
  NumericMatrix out(n_ind, n_time);

  // --- Unit bolus path (original behaviour) ---
  if (dose_.isNull()) {
#ifdef _OPENMP
    omp_set_num_threads(n_cores);
#pragma omp parallel for if(n_cores > 1) schedule(static)
#endif
    for (int iter = 0; iter < n_ind; ++iter) {
      double k  = cl[iter] / v[iter];
      double F  = ka[iter] / (ka[iter] - k) / v[iter];
      for (int i = 0; i < n_time; ++i) {
        out(iter, i) = F * (exp(-k * ti[i]) - exp(-ka[iter] * ti[i]));
      }
    }
    return out;
  }

  // --- Multi-dose path ---
  NumericVector dose = dose_.get();
  NumericVector t_start;

  if (t_start_.isNotNull()) {
    t_start = t_start_.get();
  } else {
    t_start = NumericVector(dose.size(), 0.0);
  }

  int n_dose = dose.size();

#ifdef _OPENMP
  omp_set_num_threads(n_cores);
#pragma omp parallel for if(n_cores > 1) schedule(static)
#endif
  for (int iter = 0; iter < n_ind; ++iter) {
    double k  = cl[iter] / v[iter];
    double F  = ka[iter] / (ka[iter] - k) / v[iter];

    for (int i = 0; i < n_time; ++i) {
      double conc = 0.0;

      for (int d = 0; d < n_dose; ++d) {
        double t_el = ti[i] - t_start[d];
        if (t_el > 0.0) {
          conc += dose[d] * F * (exp(-k * t_el) - exp(-ka[iter] * t_el));
        }
      }

      out(iter, i) = conc;
    }
  }
  return out;
}
