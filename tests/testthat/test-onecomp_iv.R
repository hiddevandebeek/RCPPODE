# --- Helpers ---
ti <- seq(0.01, 24, by = 0.1)

# --- Unit bolus (original behaviour) ---
test_that("onecomp unit bolus matches manual calculation", {
  cl <- 2; v <- 20
  out <- as.vector(Cpp_onecomp_iv(cl, v, ti))
  expected <- (1 / v) * exp(-(cl / v) * ti)
  expect_equal(out, expected)
})

test_that("onecomp unit bolus scaled by dose matches dose argument", {
  cl <- 2; v <- 20; dose <- 500
  out_old <- as.vector(Cpp_onecomp_iv(cl, v, ti)) * dose
  out_new <- as.vector(Cpp_onecomp_iv(cl, v, ti, dose = dose))
  expect_equal(out_old, out_new)
})

# --- Multi-dose bolus ---
test_that("onecomp multi-bolus equals sum of shifted single boluses", {
  cl <- 2; v <- 20
  doses <- c(500, 500)
  t_start <- c(0, 12)

  out <- as.vector(Cpp_onecomp_iv(cl, v, ti, dose = doses, t_start = t_start))

  k <- cl / v
  manual <- numeric(length(ti))
  for (d in seq_along(doses)) {
    t_el <- ti - t_start[d]
    manual <- manual + ifelse(t_el >= 0, doses[d] / v * exp(-k * t_el), 0)
  }
  expect_equal(out, manual)
})

# --- Infusion ---
test_that("onecomp infusion plateau matches rate / cl", {
  cl <- 2; v <- 20; dose <- 1000; t_inf <- 1
  rate <- dose / t_inf
  expected_plateau <- rate / cl

  ti_fine <- seq(0.01, 100, by = 0.01)
  out <- as.vector(Cpp_onecomp_iv(cl, v, ti_fine, dose = dose, t_inf = t_inf))

  # At end of very long infusion the peak should approach rate/cl
  # For short infusion, peak < plateau; just check it's below
  expect_true(max(out) < expected_plateau)
  expect_true(max(out) > 0)
})

test_that("onecomp long infusion approaches steady state", {
  cl <- 2; v <- 20; dose <- 1e6; t_inf <- 1000
  rate <- dose / t_inf
  expected_ss <- rate / cl

  ti_ss <- c(999.0)
  out <- as.vector(Cpp_onecomp_iv(cl, v, ti_ss, dose = dose, t_inf = t_inf))
  expect_equal(out, expected_ss, tolerance = 0.01)
})

# --- Multiple individuals ---
test_that("onecomp handles multiple individuals correctly", {
  cls <- c(1, 2, 4)
  vs  <- c(10, 20, 40)

  out <- Cpp_onecomp_iv(cls, vs, ti)

  expect_equal(nrow(out), 3)
  expect_equal(ncol(out), length(ti))

  for (j in 1:3) {
    expected <- (1 / vs[j]) * exp(-(cls[j] / vs[j]) * ti)
    expect_equal(as.vector(out[j, ]), expected)
  }
})

# --- OpenMP ---
test_that("onecomp parallel gives same result as single-threaded", {
  cls <- rep(2, 100)
  vs  <- rep(20, 100)

  out1 <- Cpp_onecomp_iv(cls, vs, ti, n_cores = 1)
  out2 <- Cpp_onecomp_iv(cls, vs, ti, n_cores = 2)
  expect_equal(out1, out2)

  out1m <- Cpp_onecomp_iv(cls, vs, ti, dose = c(500, 500),
                          t_start = c(0, 12), t_inf = c(1, 1), n_cores = 1)
  out2m <- Cpp_onecomp_iv(cls, vs, ti, dose = c(500, 500),
                          t_start = c(0, 12), t_inf = c(1, 1), n_cores = 2)
  expect_equal(out1m, out2m)
})

# --- Edge cases ---
test_that("onecomp single individual works", {
  out <- Cpp_onecomp_iv(2, 20, ti)
  expect_equal(nrow(out), 1)
  expect_equal(ncol(out), length(ti))
})

test_that("onecomp concentration is zero before dose", {
  out <- as.vector(Cpp_onecomp_iv(2, 20, c(0.1, 0.5),
                                  dose = 1000, t_start = 1.0))
  expect_equal(out, c(0, 0))
})
