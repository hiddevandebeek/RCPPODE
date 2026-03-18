skip_if_not_installed("rxode2")
library(rxode2)

rxModel <- function() {
  model({
    cp = linCmt(cl, v1, v2, q)
  })
}
rxModel <- rxode2(rxModel)
rxModel <- rxModel$simulationModel

ti      <- seq(0.01, 48, by = 0.1)
cl <- 5; v1 <- 10; v2 <- 15; q <- 3
theta_i <- data.frame(cl = cl, v1 = v1, v2 = v2, q = q)

test_that("twocomp bolus matches rxode2", {
  out_rcpp <- as.vector(Cpp_twocomp_iv(cl, v1, v2, q, ti)) * 1000

  ev <- eventTable(amount.units = "mg", time.units = "hours")
  ev$add.dosing(dose = 1000, start.time = 0)
  ev$add.sampling(ti)
  out_rx <- rxSolve(rxModel, theta_i, ev, cores = 1)$cp

  expect_equal(out_rcpp, out_rx, tolerance = 1e-6)
})

test_that("twocomp multi-bolus matches rxode2", {
  doses   <- c(1000, 1000, 1000)
  t_start <- c(0, 8, 16)

  out_rcpp <- as.vector(Cpp_twocomp_iv(cl, v1, v2, q, ti,
                                       dose = doses, t_start = t_start))

  ev <- eventTable(amount.units = "mg", time.units = "hours")
  for (d in seq_along(doses)) ev$add.dosing(dose = doses[d], start.time = t_start[d])
  ev$add.sampling(ti)
  out_rx <- rxSolve(rxModel, theta_i, ev, cores = 1)$cp

  expect_equal(out_rcpp, out_rx, tolerance = 1e-6)
})

test_that("twocomp multi-infusion matches rxode2", {
  doses   <- c(1000, 1000, 1000)
  t_start <- c(0, 8, 16)
  t_inf   <- c(0.5, 0.5, 0.5)

  out_rcpp <- as.vector(Cpp_twocomp_iv(cl, v1, v2, q, ti,
                                       dose = doses, t_start = t_start,
                                       t_inf = t_inf))

  ev <- eventTable(amount.units = "mg", time.units = "hours")
  for (d in seq_along(doses)) {
    ev$add.dosing(dose = doses[d], start.time = t_start[d], dur = t_inf[d])
  }
  ev$add.sampling(ti)
  out_rx <- rxSolve(rxModel, theta_i, ev, cores = 1)$cp

  expect_equal(out_rcpp, out_rx, tolerance = 1e-6)
})

test_that("twocomp multi-individual infusion matches rxode2", {
  set.seed(42)
  n <- 50
  etas <- MASS::mvrnorm(n, c(0,0,0,0), diag(c(0.09, 0.09, 0.09, 0.09)))
  cls <- 5  * exp(etas[,1]); v1s <- 10 * exp(etas[,2])
  v2s <- 15 * exp(etas[,3]); qs  <- 3  * exp(etas[,4])

  doses <- c(1000, 1000, 1000)
  t_start <- c(0, 8, 16)
  t_inf <- c(0.5, 0.5, 0.5)

  out_rcpp <- Cpp_twocomp_iv(cls, v1s, v2s, qs, ti,
                             dose = doses, t_start = t_start, t_inf = t_inf)

  ev <- eventTable(amount.units = "mg", time.units = "hours")
  for (d in seq_along(doses)) {
    ev$add.dosing(dose = doses[d], start.time = t_start[d], dur = t_inf[d])
  }
  ev$add.sampling(ti)
  theta_all <- data.frame(cl = cls, v1 = v1s, v2 = v2s, q = qs)
  out_rx <- rxSolve(rxModel, theta_all, ev, cores = 1)
  conc_rx <- matrix(out_rx$cp, nrow = n, ncol = length(ti), byrow = TRUE)

  expect_equal(as.vector(out_rcpp), as.vector(conc_rx), tolerance = 1e-6)
})
