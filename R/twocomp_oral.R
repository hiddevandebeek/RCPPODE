#' Two-compartment oral model
#'
#' Analytical solution for a two-compartment model with first-order absorption
#' and linear elimination following oral administration. Supports unit bolus
#' (for use with ADMR) or multi-dose regimens. Optionally parallelised over
#' individuals using OpenMP.
#'
#' @param cl Numeric vector of clearance values (one per individual).
#' @param v1 Numeric vector of central volume values.
#' @param v2 Numeric vector of peripheral volume values.
#' @param q Numeric vector of intercompartmental clearance values.
#' @param ka Numeric vector of absorption rate constants.
#' @param ti Numeric vector of observation times.
#' @param dose Optional numeric vector of dose amounts. If NULL (default),
#'   returns the unit impulse response (single dose = 1 at t = 0).
#' @param t_start Optional numeric vector of dose start times. Defaults to 0
#'   for each dose.
#' @param n_cores Number of OpenMP threads. Defaults to 1 (single-threaded).
#'   Ignored on systems without OpenMP support.
#'
#' @return A numeric matrix with dimensions (n_individuals x n_times).
#'
#' @details
#' When called without \code{dose}, the function returns the unit impulse
#' response suitable for convolution in ADMR:
#' \preformatted{
#'   Cpp_twocomp_oral(theta_i[,1], theta_i[,2], theta_i[,3],
#'                    theta_i[,4], theta_i[,5], time) * dose
#' }
#'
#' When called with \code{dose} and \code{t_start}, it computes the full
#' concentration-time profile using superposition. Note that \code{t_inf} is
#' not applicable for oral dosing as absorption is governed by \code{ka}.
#'
#' The outer loop over individuals is parallelised with OpenMP when
#' \code{n_cores > 1}.
#'
#' @examples
#' # Unit bolus for ADMR
#' conc <- Cpp_twocomp_oral(cl = 5, v1 = 10, v2 = 15, q = 3, ka = 1.5,
#'                           ti = seq(0.01, 24, 0.1)) * 1000
#'
#' # Multi-dose oral
#' conc <- Cpp_twocomp_oral(cl = 5, v1 = 10, v2 = 15, q = 3, ka = 1.5,
#'                           ti = seq(0.01, 48, 0.1),
#'                           dose = c(500, 500, 500),
#'                           t_start = c(0, 12, 24))
#'
#' # Parallel execution
#' conc <- Cpp_twocomp_oral(cl = rep(5, 1000), v1 = rep(10, 1000),
#'                           v2 = rep(15, 1000), q = rep(3, 1000),
#'                           ka = rep(1.5, 1000),
#'                           ti = seq(0.01, 24, 0.1), n_cores = 4)
#'
#' @export
#' @name Cpp_twocomp_oral
NULL
