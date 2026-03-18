#include <Rcpp.h>
#include <cmath>
#ifdef _OPENMP
#include <omp.h>
#endif
using namespace Rcpp;

// [[Rcpp::export]]
NumericMatrix Cpp_onecomp_iv(NumericVector cl, NumericVector v,
                             NumericVector ti,
                             Rcpp::Nullable<NumericVector> dose_    = R_NilValue,
                             Rcpp::Nullable<NumericVector> t_start_ = R_NilValue,
                             Rcpp::Nullable<NumericVector> t_inf_   = R_NilValue,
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
      double C0 = 1.0 / v[iter];
      for (int i = 0; i < n_time; ++i) {
        out(iter, i) = C0 * exp(-k * ti[i]);
      }
    }
    return out;
  }

  // --- Multi-dose path ---
  NumericVector dose = dose_.get();
  NumericVector t_start, t_inf;

  if (t_start_.isNotNull()) {
    t_start = t_start_.get();
  } else {
    t_start = NumericVector(dose.size(), 0.0);
  }
  if (t_inf_.isNotNull()) {
    t_inf = t_inf_.get();
  } else {
    t_inf = NumericVector(dose.size(), 0.0);
  }

  int n_dose = dose.size();

#ifdef _OPENMP
  omp_set_num_threads(n_cores);
#pragma omp parallel for if(n_cores > 1) schedule(static)
#endif
  for (int iter = 0; iter < n_ind; ++iter) {
    double k  = cl[iter] / v[iter];
    double Cv = 1.0 / v[iter];

    for (int i = 0; i < n_time; ++i) {
      double conc = 0.0;

      for (int d = 0; d < n_dose; ++d) {
        if (t_inf[d] <= 0.0) {
          double t_el = ti[i] - t_start[d];
          if (t_el >= 0.0) {
            conc += dose[d] * Cv * exp(-k * t_el);
          }
        } else {
          double rate  = dose[d] / t_inf[d];
          double t_on  = ti[i] - t_start[d];
          double t_off = ti[i] - t_start[d] - t_inf[d];
          if (t_on > 0.0) {
            conc += rate * Cv / k * (1.0 - exp(-k * t_on));
          }
          if (t_off > 0.0) {
            conc -= rate * Cv / k * (1.0 - exp(-k * t_off));
          }
        }
      }

      out(iter, i) = conc;
    }
  }
  return out;
}
