#include <Rcpp.h>
#include <cmath>
using namespace Rcpp;

// [[Rcpp::export]]
NumericMatrix Cpp_onecomp_iv(NumericVector cl, NumericVector v,
                             NumericVector ti) {
  int n_ind  = cl.size();
  int n_time = ti.size();
  NumericMatrix out(n_ind, n_time);
  for (int iter = 0; iter < n_ind; ++iter) {
    double k   = cl[iter] / v[iter];
    double C0  = 1.0 / v[iter];
    for (int i = 0; i < n_time; ++i) {
      out(iter, i) = C0 * exp(-k * ti[i]);
    }
  }
  return out;
}
