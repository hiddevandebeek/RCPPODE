#include <Rcpp.h>
#include <cmath>
#ifdef _OPENMP
#include <omp.h>
#endif
using namespace Rcpp;

// [[Rcpp::export]]
NumericMatrix Cpp_twocomp_iv(NumericVector cl, NumericVector v1,
                             NumericVector v2, NumericVector q,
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
      double k   = cl[iter] / v1[iter];
      double k12 = q[iter]  / v1[iter];
      double k21 = q[iter]  / v2[iter];
      double sum_rates = k + k12 + k21;
      double sqrt_disc = sqrt(sum_rates * sum_rates - 4.0 * k * k21);
      double alpha = 0.5 * (sum_rates + sqrt_disc);
      double beta  = 0.5 * (sum_rates - sqrt_disc);
      double A = (alpha - k21) / (alpha - beta) / v1[iter];
      double B = (k21 - beta)  / (alpha - beta) / v1[iter];
      for (int i = 0; i < n_time; ++i) {
        out(iter, i) = A * exp(-alpha * ti[i]) + B * exp(-beta * ti[i]);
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
    double k   = cl[iter] / v1[iter];
    double k12 = q[iter]  / v1[iter];
    double k21 = q[iter]  / v2[iter];
    double sum_rates = k + k12 + k21;
    double sqrt_disc = sqrt(sum_rates * sum_rates - 4.0 * k * k21);
    double alpha = 0.5 * (sum_rates + sqrt_disc);
    double beta  = 0.5 * (sum_rates - sqrt_disc);
    double A = (alpha - k21) / (alpha - beta) / v1[iter];
    double B = (k21 - beta)  / (alpha - beta) / v1[iter];

    for (int i = 0; i < n_time; ++i) {
      double conc = 0.0;

      for (int d = 0; d < n_dose; ++d) {
        if (t_inf[d] <= 0.0) {
          double t_el = ti[i] - t_start[d];
          if (t_el >= 0.0) {
            conc += dose[d] * (A * exp(-alpha * t_el) + B * exp(-beta * t_el));
          }
        } else {
          double rate  = dose[d] / t_inf[d];
          double t_on  = ti[i] - t_start[d];
          double t_off = ti[i] - t_start[d] - t_inf[d];
          if (t_on > 0.0) {
            conc += rate * (A / alpha * (1.0 - exp(-alpha * t_on)) +
              B / beta  * (1.0 - exp(-beta  * t_on)));
          }
          if (t_off > 0.0) {
            conc -= rate * (A / alpha * (1.0 - exp(-alpha * t_off)) +
              B / beta  * (1.0 - exp(-beta  * t_off)));
          }
        }
      }

      out(iter, i) = conc;
    }
  }
  return out;
}
