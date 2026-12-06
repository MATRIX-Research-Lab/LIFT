test_that("Newton-Raphson iterates to convergence", {
  df <- simulate_patient_day(n_rows = 20000, seed = 1L, verbose = FALSE)
  fac_day <- process(data = df, verbose = FALSE)
  d <- LIFT:::.pois_prepare(fac_day, "facility", "date", "n_cases",
                            "exposure", "modifier", 4L)$data
  x <- as.matrix(d[, paste0("x_lag", 0:3)])
  z <- as.matrix(d[, paste0("z_lag", 0:3)])
  X <- cbind(x, z, x * z)
  y <- d$outcome
  g <- d$.stratum
  Y_tot <- as.vector(rowsum(y, g))

  one_step <- LIFT:::.cp_newton(X, g, y, Y_tot, maxit = 1L)
  fit      <- LIFT:::.cp_newton(X, g, y, Y_tot, maxit = 100L)
  refit    <- LIFT:::.cp_newton(X, g, y, Y_tot, maxit = 200L)
  expect_true(fit$converged)
  expect_false(isTRUE(all.equal(fit$theta, one_step$theta)))
  expect_equal(fit$theta, refit$theta, tolerance = 1e-6)
})
