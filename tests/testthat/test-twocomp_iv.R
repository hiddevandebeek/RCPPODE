# --- Helpers ---
ti <- seq(0.01, 24, by = 0.1)

twocomp_manual_bolus <- function(cl, v1, v2, q, dose, ti) {
  k   <- cl / v1
  k12 <- q / v1
  k21 <- q / v2
  sr  <- k + k12 + k21
  sd  <- sqrt(sr^2 - 4 * k * k21)
  alpha <- 0.5 * (sr + sd)
  beta  <- 0.5 * (sr - sd)
  A <- (alpha - k21) / (alpha - beta) / v1
  B <- (k21 - beta)  / (alpha - beta) / v1
  dose * (A * exp(-alpha * ti) + B * exp(-beta * ti))
}

# --- Unit bolus ---
test_that("twocomp unit bolus matches manual calculation", {
  cl <- 5; v1 <- 10; v2 <- 15; q <- 3
  out <- as.vector(Cpp_twocomp_iv(cl, v1, v2, q, ti))
  expected <- twocomp_manual_bolus(cl, v1, v2, q, dose = 1, ti)
  expect_equal(out, expected)
})

test_that("twocomp unit bolus scaled by dose matches dose argument", {
  cl <- 5; v1 <- 10; v2 <- 15; q <- 3; dose <- 1000
  out_old <- as.vector(Cpp_twocomp_iv(cl, v1, v2, q, ti)) * dose
  out_new <- as.vector(Cpp_twocomp_iv(cl, v1, v2, q, ti, dose = dose))
  expect_equal(out_old, out_new)
})

# --- Multi-dose bolus ---
test_that("twocomp multi-bolus equals sum of shifted single boluses", {
  cl <- 5; v1 <- 10; v2 <- 15; q <- 3
  doses <- c(1000, 1000, 1000)
  t_start <- c(0, 8, 16)

  out <- as.vector(Cpp_twocomp_iv(cl, v1, v2, q, ti,
                                  dose = doses, t_start = t_start))

  manual <- numeric(length(ti))
  for (d in seq_along(doses)) {
    t_el <- ti - t_start[d]
    idx <- t_el >= 0
    manual[idx] <- manual[idx] +
      twocomp_manual_bolus(cl, v1, v2, q, doses[d], t_el[idx])
  }
  expect_equal(out, manual)
})

# --- Infusion ---
test_that("twocomp long infusion approaches steady state", {
  cl <- 5; v1 <- 10; v2 <- 15; q <- 3
  dose <- 1e6; t_inf <- 1000
  rate <- dose / t_inf
  expected_ss <- rate / cl

  ti_ss <- c(999.0)
  out <- as.vector(Cpp_twocomp_iv(cl, v1, v2, q, ti_ss,
                                  dose = dose, t_inf = t_inf))
  expect_equal(out, expected_ss, tolerance = 0.01)
})

test_that("twocomp infusion with t_inf=0 equals bolus", {
  cl <- 5; v1 <- 10; v2 <- 15; q <- 3; dose <- 1000

  out_bolus <- as.vector(Cpp_twocomp_iv(cl, v1, v2, q, ti, dose = dose))
  out_inf0  <- as.vector(Cpp_twocomp_iv(cl, v1, v2, q, ti,
                                        dose = dose, t_inf = 0))
  expect_equal(out_bolus, out_inf0)
})

# --- Mass balance ---
test_that("twocomp AUC equals dose / cl (bolus)", {
  cl <- 5; v1 <- 10; v2 <- 15; q <- 3; dose <- 1000
  ti_long <- seq(0.001, 200, by = 0.001)
  out <- as.vector(Cpp_twocomp_iv(cl, v1, v2, q, ti_long, dose = dose))
  auc <- pracma::trapz(ti_long, out)
  expect_equal(auc, dose / cl, tolerance = 0.01)
})

# --- Multiple individuals ---
test_that("twocomp handles multiple individuals correctly", {
  cls <- c(3, 5, 8)
  v1s <- c(8, 10, 15)
  v2s <- c(10, 15, 20)
  qs  <- c(2, 3, 5)

  out <- Cpp_twocomp_iv(cls, v1s, v2s, qs, ti)

  expect_equal(nrow(out), 3)
  expect_equal(ncol(out), length(ti))

  for (j in 1:3) {
    expected <- twocomp_manual_bolus(cls[j], v1s[j], v2s[j], qs[j], 1, ti)
    expect_equal(as.vector(out[j, ]), expected)
  }
})

# --- OpenMP ---
test_that("twocomp parallel gives same result as single-threaded", {
  cls <- rep(5, 100)
  v1s <- rep(10, 100)
  v2s <- rep(15, 100)
  qs  <- rep(3, 100)

  out1 <- Cpp_twocomp_iv(cls, v1s, v2s, qs, ti, n_cores = 1)
  out2 <- Cpp_twocomp_iv(cls, v1s, v2s, qs, ti, n_cores = 2)
  expect_equal(out1, out2)

  out1m <- Cpp_twocomp_iv(cls, v1s, v2s, qs, ti,
                          dose = c(1000, 1000), t_start = c(0, 8),
                          t_inf = c(0.5, 0.5), n_cores = 1)
  out2m <- Cpp_twocomp_iv(cls, v1s, v2s, qs, ti,
                          dose = c(1000, 1000), t_start = c(0, 8),
                          t_inf = c(0.5, 0.5), n_cores = 2)
  expect_equal(out1m, out2m)
})

# --- Edge cases ---
test_that("twocomp single individual works", {
  out <- Cpp_twocomp_iv(5, 10, 15, 3, ti)
  expect_equal(nrow(out), 1)
  expect_equal(ncol(out), length(ti))
})

test_that("twocomp concentration is zero before dose", {
  out <- as.vector(Cpp_twocomp_iv(5, 10, 15, 3, c(0.1, 0.5),
                                  dose = 1000, t_start = 1.0))
  expect_equal(out, c(0, 0))
})

test_that("twocomp collapses to onecomp when q=0 and v2 large", {
  cl <- 5; v1 <- 10; v2 <- 1e12; q <- 1e-12; dose <- 1000
  out_2c <- as.vector(Cpp_twocomp_iv(cl, v1, v2, q, ti, dose = dose))
  out_1c <- as.vector(Cpp_onecomp_iv(cl, v1, ti, dose = dose))
  expect_equal(out_2c, out_1c, tolerance = 1e-4)
})
