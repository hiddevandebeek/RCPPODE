# --- Helpers ---
ti <- seq(0.01, 48, by = 0.1)

onecomp_oral_manual <- function(cl, v, ka, dose, ti) {
  k <- cl / v
  F <- ka / (ka - k) / v
  dose * F * (exp(-k * ti) - exp(-ka * ti))
}

# --- Unit bolus ---
test_that("onecomp_oral unit bolus matches manual calculation", {
  cl <- 2; v <- 20; ka <- 1.5
  out <- as.vector(Cpp_onecomp_oral(cl, v, ka, ti))
  expected <- onecomp_oral_manual(cl, v, ka, dose = 1, ti)
  expect_equal(out, expected)
})

test_that("onecomp_oral unit bolus scaled by dose matches dose argument", {
  cl <- 2; v <- 20; ka <- 1.5; dose <- 500
  out_old <- as.vector(Cpp_onecomp_oral(cl, v, ka, ti)) * dose
  out_new <- as.vector(Cpp_onecomp_oral(cl, v, ka, ti, dose = dose))
  expect_equal(out_old, out_new)
})

# --- Multi-dose ---
test_that("onecomp_oral multi-dose equals sum of shifted single doses", {
  cl <- 2; v <- 20; ka <- 1.5
  doses   <- c(500, 500)
  t_start <- c(0, 12)

  out <- as.vector(Cpp_onecomp_oral(cl, v, ka, ti,
                                    dose = doses, t_start = t_start))

  manual <- numeric(length(ti))
  for (d in seq_along(doses)) {
    t_el <- ti - t_start[d]
    idx  <- t_el > 0
    manual[idx] <- manual[idx] +
      onecomp_oral_manual(cl, v, ka, doses[d], t_el[idx])
  }
  expect_equal(out, manual)
})

# --- Concentration starts at zero ---
test_that("onecomp_oral concentration is zero at t~0", {
  out <- as.vector(Cpp_onecomp_oral(2, 20, 1.5, c(1e-10)))
  expect_equal(out, 0, tolerance = 1e-6)
})

test_that("onecomp_oral concentration is zero before dose", {
  out <- as.vector(Cpp_onecomp_oral(2, 20, 1.5, c(0.1, 0.5),
                                    dose = 500, t_start = 1.0))
  expect_equal(out, c(0, 0))
})

# --- Tmax occurs after t=0 ---
test_that("onecomp_oral peak occurs after t=0", {
  ti_fine <- seq(0.01, 24, by = 0.01)
  out <- as.vector(Cpp_onecomp_oral(2, 20, 1.5, ti_fine, dose = 500))
  expect_true(which.max(out) > 1)
})

# --- Tmax matches analytical ---
test_that("onecomp_oral tmax matches analytical tmax", {
  cl <- 2; v <- 20; ka <- 1.5
  k <- cl / v
  tmax_analytical <- log(ka / k) / (ka - k)

  ti_fine <- seq(0.001, 24, by = 0.001)
  out <- as.vector(Cpp_onecomp_oral(cl, v, ka, ti_fine, dose = 500))
  tmax_numerical <- ti_fine[which.max(out)]

  expect_equal(tmax_numerical, tmax_analytical, tolerance = 0.01)
})

# --- Mass balance: AUC = dose / cl ---
test_that("onecomp_oral AUC equals dose / cl", {
  cl <- 2; v <- 20; ka <- 1.5; dose <- 500
  ti_long <- seq(0.001, 200, by = 0.001)
  out <- as.vector(Cpp_onecomp_oral(cl, v, ka, ti_long, dose = dose))
  auc <- pracma::trapz(ti_long, out)
  expect_equal(auc, dose / cl, tolerance = 0.01)
})

# --- Multiple individuals ---
test_that("onecomp_oral handles multiple individuals correctly", {
  cls <- c(1, 2, 4)
  vs  <- c(10, 20, 40)
  kas <- c(1.0, 1.5, 2.0)

  out <- Cpp_onecomp_oral(cls, vs, kas, ti)

  expect_equal(nrow(out), 3)
  expect_equal(ncol(out), length(ti))

  for (j in 1:3) {
    expected <- onecomp_oral_manual(cls[j], vs[j], kas[j], 1, ti)
    expect_equal(as.vector(out[j, ]), expected)
  }
})

# --- OpenMP ---
test_that("onecomp_oral parallel gives same result as single-threaded", {
  cls <- rep(2, 100)
  vs  <- rep(20, 100)
  kas <- rep(1.5, 100)

  out1 <- Cpp_onecomp_oral(cls, vs, kas, ti, n_cores = 1)
  out2 <- Cpp_onecomp_oral(cls, vs, kas, ti, n_cores = 2)
  expect_equal(out1, out2)

  out1m <- Cpp_onecomp_oral(cls, vs, kas, ti,
                            dose = c(500, 500), t_start = c(0, 12), n_cores = 1)
  out2m <- Cpp_onecomp_oral(cls, vs, kas, ti,
                            dose = c(500, 500), t_start = c(0, 12), n_cores = 2)
  expect_equal(out1m, out2m)
})

# --- Single individual ---
test_that("onecomp_oral single individual works", {
  out <- Cpp_onecomp_oral(2, 20, 1.5, ti)
  expect_equal(nrow(out), 1)
  expect_equal(ncol(out), length(ti))
})

# --- High ka approaches IV bolus ---
test_that("onecomp_oral with very high ka approaches IV bolus", {
  cl <- 2; v <- 20; dose <- 500; ka_high <- 1000
  ti_late <- seq(1, 24, by = 0.1)
  out_oral <- as.vector(Cpp_onecomp_oral(cl, v, ka_high, ti_late, dose = dose))
  out_iv   <- as.vector(Cpp_onecomp_iv(cl, v, ti_late, dose = dose))
  expect_equal(out_oral, out_iv, tolerance = 0.01)
})
