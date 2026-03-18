#' One-compartment IV model
#'
#' Analytical solution for a one-compartment model with linear elimination
#' following IV administration. Supports unit bolus (for use with ADMR) or
#' multi-dose infusion regimens. Optionally parallelised over individuals
#' using OpenMP.
#'
#' @param cl Numeric vector of clearance values (one per individual).
#' @param v Numeric vector of volume of distribution values.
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
#'   Cpp_onecomp_iv(theta_i[,1], theta_i[,2], time) * dose
#' }
#'
#' When called with \code{dose}, \code{t_start}, and \code{t_inf}, it computes
#' the full concentration-time profile using superposition. Each infusion is
#' modelled as a constant-rate input that is analytically switched off at
#' \code{t_start + t_inf}. When \code{t_inf = 0}, doses are treated as
#' instantaneous boluses.
#'
#' The outer loop over individuals is parallelised with OpenMP when
#' \code{n_cores > 1}. This is most beneficial when the number of individuals
#' is large (e.g. > 1000).
#'
#' @examples
#' # Unit bolus for ADMR
#' conc <- Cpp_onecomp_iv(cl = 2, v = 20, ti = seq(0.01, 24, 0.1)) * 500
#'
#' # Multi-dose infusion
#' conc <- Cpp_onecomp_iv(cl = 2, v = 20, ti = seq(0.01, 24, 0.1),
#'                         dose = c(500, 500), t_start = c(0, 12),
#'                         t_inf = c(1, 1))
#'
#' # Parallel execution
#' conc <- Cpp_onecomp_iv(cl = rep(2, 1000), v = rep(20, 1000),
#'                         ti = seq(0.01, 24, 0.1), n_cores = 4)
#'
#' @export
#' @name Cpp_onecomp_iv
NULL
