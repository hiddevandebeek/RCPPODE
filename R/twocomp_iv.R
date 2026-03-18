#' Two-compartment IV model
#'
#' Analytical solution for a two-compartment model with linear elimination
#' following IV administration. Supports unit bolus (for use with ADMR) or
#' multi-dose infusion regimens. Optionally parallelised over individuals
#' using OpenMP.
#'
#' @param cl Numeric vector of clearance values (one per individual).
#' @param v1 Numeric vector of central volume values.
#' @param v2 Numeric vector of peripheral volume values.
#' @param q Numeric vector of intercompartmental clearance values.
#' @param ti Numeric vector of observation times.
#' @param dose Optional numeric vector of dose amounts. If NULL (default),
#'   returns the unit impulse response (single dose = 1 at t = 0).
#' @param t_start Optional numeric vector of dose start times. Defaults to 0
#'   for each dose.
#' @param t_inf Optional numeric vector of infusion durations. Defaults to 0
#'   (bolus) for each dose.
#' @param n_cores Number of OpenMP threads. Defaults to 1 (single-threaded).
#'   Ignored on systems without OpenMP support.
#'
#' @return A numeric matrix with dimensions (n_individuals x n_times).
#'
#' @details
#' When called without \code{dose}, the function returns the unit impulse
#' response suitable for convolution in ADMR:
#' \preformatted{
#'   Cpp_twocomp_iv(theta_i[,1], theta_i[,2], theta_i[,3], theta_i[,4], time) * dose
#' }
#'
#' When called with \code{dose}, \code{t_start}, and \code{t_inf}, it computes
#' the full concentration-time profile using superposition.
#'
#' The outer loop over individuals is parallelised with OpenMP when
#' \code{n_cores > 1}. This is most beneficial when the number of individuals
#' is large (e.g. > 1000).
#'
#' @examples
#' # Unit bolus for ADMR
#' conc <- Cpp_twocomp_iv(cl = 5, v1 = 10, v2 = 15, q = 3,
#'                         ti = seq(0.01, 24, 0.1)) * 1000
#'
#' # Multi-dose infusion
#' conc <- Cpp_twocomp_iv(cl = 5, v1 = 10, v2 = 15, q = 3,
#'                         ti = seq(0.01, 24, 0.1),
#'                         dose = c(1000, 1000, 1000),
#'                         t_start = c(0, 8, 16),
#'                         t_inf = c(0.5, 0.5, 0.5))
#'
#' # Parallel execution
#' conc <- Cpp_twocomp_iv(cl = rep(5, 1000), v1 = rep(10, 1000),
#'                         v2 = rep(15, 1000), q = rep(3, 1000),
#'                         ti = seq(0.01, 24, 0.1), n_cores = 4)
#'
#' @export
#' @name Cpp_twocomp_iv
NULL
