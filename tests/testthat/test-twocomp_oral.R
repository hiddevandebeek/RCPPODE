# --- Helpers ---
ti <- seq(0.01, 48, by = 0.1)

twocomp_oral_manual <- function(cl, v1, v2, q, ka, dose, ti) {
  k   <- cl / v1
  k12 <- q / v1
  k21 <- q / v2
  sr  <- k + k12 + k21
  sd  <- sqrt(sr^2 - 4 * k * k21)
  alpha <- 0.5 * (sr + sd)
  beta  <- 0.5 * (sr - sd)
  A <- (alpha - k21) / ((alpha - beta) * (ka - alpha)) * ka / v1
  B <- (beta  - k21) / ((beta - alpha) * (ka - beta))  * ka / v1
  dose * (A * exp(-alpha * ti) + B * exp(-beta * ti) - (A + B) * exp(-ka * ti))
}

# --- Unit bolus ---
test_that("twocomp_oral unit bolus matches manual calculation", {
  cl <- 5; v1 <- 10; v2 <- 15; q <- 3; ka <- 1.5
  out <- as.vector(Cpp_twocomp_oral(cl, v1, v2, q, ka, ti))
  expected <- twocomp_oral_manual(cl, v1, v2, q, ka, dose = 1, ti)
  expect_equal(out, expected)
})

test_that("twocomp_oral unit bolus scaled by dose matches dose argument", {
  cl <- 5; v1 <- 10; v2 <- 15; q <- 3; ka <- 1.5; dose <- 500
  out_old <- as.vector(Cpp_twocomp_oral(cl, v1, v2, q, ka, ti)) * dose
  out_new <- as.vector(Cpp_twocomp_oral(cl, v1, v2, q, ka, ti, dose = dose))
  expect_equal(out_old, out_new)
})

# --- Multi-dose ---
test_that("twocomp_oral multi-dose equals sum of shifted single doses", {
  cl <- 5; v1 <- 10; v2 <- 15; q <- 3; ka <- 1.5
  doses   <- c(500, 500, 500)
  t_start <- c(0, 12, 24)

  out <- as.vector(Cpp_twocomp_oral(cl, v1, v2, q, ka, ti,
                                    dose = doses, t_start = t_start))

  manual <- numeric(length(ti))
  for (d in seq_along(doses)) {
    t_el <- ti - t_start[d]
    idx  <- t_el > 0
    manual[idx] <- manual[idx] +
      twocomp_oral_manual(cl, v1, v2, q, ka, doses[d], t_el[idx])
  }
  expect_equal(out, manual)
})

# --- Concentration starts at zero ---
test_that("twocomp_oral concentration is zero at t=0", {
  out <- as.vector(Cpp_twocomp_oral(5, 10, 15, 3, 1.5, c(1e-10)))
  expect_equal(out, 0, tolerance = 1e-6)
})

test_that("twocomp_oral concentration is zero before dose", {
  out <- as.vector(Cpp_twocomp_oral(5, 10, 15, 3, 1.5, c(0.1, 0.5),
                                    dose = 1000, t_start = 1.0))
  expect_equal(out, c(0, 0))
})

# --- Tmax occurs after t=0 (absorption phase) ---
test_that("twocomp_oral peak concentration occurs after t=0", {
  ti_fine <- seq(0.01, 24, by = 0.01)
  out <- as.vector(Cpp_twocomp_oral(5, 10, 15, 3, 1.5, ti_fine, dose = 1000))
  tmax_idx <- which.max(out)
  expect_true(tmax_idx > 1)
})

# --- Mass balance: AUC = dose / cl ---
test_that("twocomp_oral AUC equals dose / cl", {
  cl <- 5; v1 <- 10; v2 <- 15; q <- 3; ka <- 1.5; dose <- 1000
  ti_long <- seq(0.001, 200, by = 0.001)
  out <- as.vector(Cpp_twocomp_oral(cl, v1, v2, q, ka, ti_long, dose = dose))
  auc <- pracma::trapz(ti_long, out)
  expect_equal(auc, dose / cl, tolerance = 0.01)
})

# --- Multiple individuals ---
test_that("twocomp_oral handles multiple individuals correctly", {
  cls <- c(3, 5, 8)
  v1s <- c(8, 10, 15)
  v2s <- c(10, 15, 20)
  qs  <- c(2, 3, 5)
  kas <- c(1.0, 1.5, 2.0)

  out <- Cpp_twocomp_oral(cls, v1s, v2s, qs, kas, ti)

  expect_equal(nrow(out), 3)
  expect_equal(ncol(out), length(ti))

  for (j in 1:3) {
    expected <- twocomp_oral_manual(cls[j], v1s[j], v2s[j], qs[j], kas[j], 1, ti)
    expect_equal(as.vector(out[j, ]), expected)
  }
})

# --- OpenMP ---
test_that("twocomp_oral parallel gives same result as single-threaded", {
  cls <- rep(5, 100)
  v1s <- rep(10, 100)
  v2s <- rep(15, 100)
  qs  <- rep(3, 100)
  kas <- rep(1.5, 100)

  out1 <- Cpp_twocomp_oral(cls, v1s, v2s, qs, kas, ti, n_cores = 1)
  out2 <- Cpp_twocomp_oral(cls, v1s, v2s, qs, kas, ti, n_cores = 2)
  expect_equal(out1, out2)

  out1m <- Cpp_twocomp_oral(cls, v1s, v2s, qs, kas, ti,
                            dose = c(500, 500), t_start = c(0, 12), n_cores = 1)
  out2m <- Cpp_twocomp_oral(cls, v1s, v2s, qs, kas, ti,
                            dose = c(500, 500), t_start = c(0, 12), n_cores = 2)
  expect_equal(out1m, out2m)
})

# --- Single individual ---
test_that("twocomp_oral single individual works", {
  out <- Cpp_twocomp_oral(5, 10, 15, 3, 1.5, ti)
  expect_equal(nrow(out), 1)
  expect_equal(ncol(out), length(ti))
})

# --- High ka approaches IV bolus ---
test_that("twocomp_oral with very high ka approaches IV bolus", {
  cl <- 5; v1 <- 10; v2 <- 15; q <- 3; dose <- 1000
  ka_high <- 1000

  ti_late <- seq(1, 24, by = 0.1)
  out_oral <- as.vector(Cpp_twocomp_oral(cl, v1, v2, q, ka_high, ti_late,
                                         dose = dose))
  out_iv   <- as.vector(Cpp_twocomp_iv(cl, v1, v2, q, ti_late,
                                       dose = dose))
  expect_equal(out_oral, out_iv, tolerance = 0.01)
})
