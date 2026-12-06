test_that("simulate, process and analyze run end to end", {
  df <- simulate_patient_day(n_rows = 20000, seed = 1L, verbose = FALSE)
  fac_day <- process(data = df, verbose = FALSE)
  expect_true(all(c("facility", "date", "n_cases", "exposure", "modifier") %in%
                    colnames(fac_day)))

  res <- analyze(fac_day, n_lags = 4L, spline_df = 3L, verbose = FALSE)
  for (key in c("p_recommended", "p_cauchy_sw", "p_wald_sw")) {
    expect_gte(res[[key]], 0)
    expect_lte(res[[key]], 1)
  }
  expect_named(res$coef_table,
               c("lag", "beta_exposure", "beta_modifier", "gamma", "se_gamma"))
  expect_true(is.finite(res$cum_gamma))
})
