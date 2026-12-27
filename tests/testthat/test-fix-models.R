test_that("Fix 1: Acerbi-Szekely Z2 ES backtest has correct sign and calibration", {
  set.seed(2026)
  n <- 20000L
  alpha <- 0.05
  y <- stats::rnorm(n, mean = 0, sd = 1)
  var_exact <- rep(stats::qnorm(alpha), n)
  es_exact <- rep(-stats::dnorm(stats::qnorm(alpha)) / alpha, n)

  res <- markovswitch:::es_backtest(y, var_exact, es_exact, rep(1, n), alpha)
  expect_true(is.finite(res$acerbi_szekely_z2))
  expect_lt(abs(res$acerbi_szekely_z2), 0.15)

  # Zero violations -> Z2 == 1
  res_zero <- markovswitch:::es_backtest(rep(5, 100), rep(-2, 100), rep(-3, 100), rep(1, 100), alpha)
  expect_equal(res_zero$acerbi_szekely_z2, 1)

  # Severely underestimated ES (losses much worse than ES) -> Z2 < 0
  res_bad <- markovswitch:::es_backtest(y * 3, var_exact, es_exact, rep(1, n), alpha)
  expect_lt(res_bad$acerbi_szekely_z2, -1)
})

test_that("Fix 2: ms_backtest handles NA in TVTP covariates without row shift or look-ahead leakage", {
  set.seed(101)
  n <- 80L
  z <- stats::rnorm(n)
  y <- stats::rnorm(n, mean = ifelse(seq_len(n) > 40L, 0.5, -0.5), sd = 0.8)
  df1 <- data.frame(y = y, z = z)
  # Inject NAs in training window and in OOS window
  df1$z[10L] <- NA_real_
  df1$z[65L] <- NA_real_

  bt1 <- suppressWarnings(ms_backtest(
    y ~ 1,
    data = df1,
    tvtp = ~ z,
    k = 2L,
    init_window = 60L,
    refit_every = 10L,
    benchmark = TRUE
  ))

  expect_s3_class(bt1, "ms_backtest")
  expect_equal(nrow(bt1$forecasts), 20L)
  # Row 5 of OOS corresponds to t = 65 where z is NA
  expect_true(is.na(bt1$forecasts$pred_mean[5L]))
  # Subsequent valid OOS rows remain finite (p_prev not poisoned by NA)
  expect_true(all(is.finite(bt1$forecasts$pred_mean[6:20])))
  expect_true(is.finite(bt1$metrics$bench_rmse))
  expect_true(is.finite(bt1$metrics$bench_mae))

  # No look-ahead leakage: perturbing future z at t = 78 must not change forecast at t = 62 (OOS row 2)
  df2 <- df1
  df2$z[78L] <- 50.0
  bt2 <- suppressWarnings(ms_backtest(
    y ~ 1,
    data = df2,
    tvtp = ~ z,
    k = 2L,
    init_window = 60L,
    refit_every = 10L,
    benchmark = FALSE
  ))
  expect_equal(bt1$forecasts$pred_mean[1:4], bt2$forecasts$pred_mean[1:4], tolerance = 1e-8)
})

test_that("Fix 3: ms_irf Krinsky-Robb bootstrap works on univariate MS-AR with const_coeff", {
  data(gnp_hamilton)
  g <- diff(gnp_hamilton) / gnp_hamilton[-length(gnp_hamilton)] * 100
  fit <- suppressWarnings(ms_var_fit(
    g,
    n_lag = 1L,
    k = 2L,
    switching = "intercept",
    const_coeff = list(sigma = c(NA_real_, 1.0))
  ))

  irf_b <- ms_irf(fit, n_ahead = 4L, ortho = TRUE, n_boot = 20L, seed = 42L)
  expect_s3_class(irf_b, "ms_irf")
  expect_false(is.null(irf_b$lower))
  expect_false(is.null(irf_b$upper))
  expect_true(all(is.finite(irf_b$lower)))
  expect_true(all(is.finite(irf_b$upper)))
  expect_true(all(irf_b$lower <= irf_b$upper + 1e-12))
})

test_that("Fix 4: ms_irf uses true innovation variance for non-Normal 1-s.d. shocks", {
  # Univariate Student-t MS-AR
  data(gnp_hamilton)
  g <- diff(gnp_hamilton) / gnp_hamilton[-length(gnp_hamilton)]
  fit_t <- suppressWarnings(ms_var_fit(g, n_lag = 1L, k = 2L, dist = "t", switching = "intercept"))
  irf_t <- ms_irf(fit_t, n_ahead = 3L, ortho = TRUE)
  expected_sd <- sqrt(markovswitch:::regime_innovation_var(fit_t@Coeff, "t"))
  for (j in 1:2) {
    expect_equal(as.numeric(irf_t$irf[1L, 1L, 1L, j]), expected_sd[j], tolerance = 1e-10)
  }

  # Univariate GED MS-AR
  fit_ged <- suppressWarnings(ms_var_fit(g, n_lag = 1L, k = 2L, dist = "GED", switching = "intercept"))
  irf_ged <- ms_irf(fit_ged, n_ahead = 2L, ortho = TRUE)
  expected_sd_ged <- sqrt(markovswitch:::regime_innovation_var(fit_ged@Coeff, "GED"))
  for (j in 1:2) {
    expect_equal(as.numeric(irf_ged$irf[1L, 1L, 1L, j]), expected_sd_ged[j], tolerance = 1e-10)
  }

  # Multivariate Student-t MS-VAR
  data(us_macro)
  Y <- cbind(
    gdp_growth = diff(log(us_macro$gdp)) * 100,
    du = diff(us_macro$unrate)
  )
  fit_mvt <- suppressWarnings(ms_var_fit(Y[1:100, ], n_lag = 1L, k = 2L, dist = "t", diag_cov = FALSE))
  irf_mvt <- ms_irf(fit_mvt, n_ahead = 2L, ortho = TRUE, identification = "cholesky")
  for (j in 1:2) {
    B0 <- irf_mvt$irf[1L, , , j]
    v_j <- as.numeric(fit_mvt@Coeff$v)[j]
    scale_j <- if (is.finite(v_j) && v_j > 2) v_j / (v_j - 2) else 1
    expect_equal(unname(B0 %*% t(B0)), unname(fit_mvt@Coeff$covMat[[j]] * scale_j), tolerance = 1e-10)
  }
})

test_that("Fix 5: msm_last_expanded_prob places init_prob at current period t", {
  data(gnp_hamilton)
  g <- diff(gnp_hamilton) / gnp_hamilton[-length(gnp_hamilton)] * 100
  fit_msm <- suppressWarnings(ms_var_fit(g, n_lag = 2L, k = 2L, type = "MSM"))
  P <- fit_msm@Coeff$P

  fc1 <- ms_forecast(fit_msm, n_ahead = 3L, init_prob = c(1, 0))
  expect_equal(as.numeric(fc1$stateProb[1L, ]), as.numeric(P %*% c(1, 0)), tolerance = 1e-12)
  expect_equal(as.numeric(fc1$stateProb[2L, ]), as.numeric(P %*% fc1$stateProb[1L, ]), tolerance = 1e-12)

  fc2 <- ms_forecast(fit_msm, n_ahead = 2L, init_prob = c(0, 1))
  expect_equal(as.numeric(fc2$stateProb[1L, ]), as.numeric(P %*% c(0, 1)), tolerance = 1e-12)
})

test_that("Fix 6: dynamic univariate MS-AR ms_forecast supports tvtp_newdata, quantiles, and var_level", {
  set.seed(202)
  n <- 120L
  z <- stats::rnorm(n)
  y <- as.numeric(stats::arima.sim(list(ar = 0.4), n = n)) + ifelse(z > 0, 0.5, -0.5)
  Z <- cbind(1, z)
  fit_tvtp <- suppressWarnings(ms_var_fit(y, n_lag = 1L, k = 2L, tvtp_indep = Z, switching = "intercept"))

  # tvtp_newdata changes dynamic stateProb in analytic and simulate modes
  z_hi <- matrix(c(1, 5, 1, 5, 1, 5), nrow = 3L, ncol = 2L, byrow = TRUE)
  z_lo <- matrix(c(1, -5, 1, -5, 1, -5), nrow = 3L, ncol = 2L, byrow = TRUE)
  fc_hi <- ms_forecast(fit_tvtp, n_ahead = 3L, tvtp_newdata = z_hi, init_prob = c(0.5, 0.5))
  fc_lo <- ms_forecast(fit_tvtp, n_ahead = 3L, tvtp_newdata = z_lo, init_prob = c(0.5, 0.5))
  expect_false(isTRUE(all.equal(fc_hi$stateProb, fc_lo$stateProb)))

  # 1-step analytic quantiles & VaR/ES work without warning
  fc_1 <- ms_forecast(fit_tvtp, n_ahead = 1L, tvtp_newdata = z_hi[1L, , drop = FALSE],
                      quantiles = c(0.05, 0.5, 0.95), var_level = 0.05)
  expect_equal(dim(fc_1$quantiles), c(1L, 3L))
  expect_equal(dim(fc_1$VaR), c(1L, 1L))
  expect_equal(dim(fc_1$ES), c(1L, 1L))
  expect_lte(fc_1$ES[1L, 1L], fc_1$VaR[1L, 1L] + 1e-10)

  # Multi-step analytic warns on quantiles/var_level
  expect_warning(
    ms_forecast(fit_tvtp, n_ahead = 3L, quantiles = c(0.05, 0.95), var_level = 0.05),
    "method = 'simulate'"
  )

  # Multi-step simulate computes quantiles, VaR, ES
  set.seed(7)
  fc_sim <- ms_forecast(fit_tvtp, n_ahead = 3L, tvtp_newdata = z_hi, method = "simulate",
                        n_sim = 400L, quantiles = c(0.05, 0.5, 0.95), var_level = 0.05)
  expect_equal(dim(fc_sim$quantiles), c(3L, 3L))
  expect_equal(dim(fc_sim$VaR), c(3L, 1L))
  expect_equal(dim(fc_sim$ES), c(3L, 1L))
  expect_true(all(fc_sim$ES <= fc_sim$VaR + 1e-10))
})

test_that("Fix 7: ms_forecast forwards init_prob for MS_MV_Model (dynamic and exogenous)", {
  data(us_macro)
  Y <- cbind(
    gdp_growth = diff(log(us_macro$gdp)) * 100,
    du = diff(us_macro$unrate)
  )
  fit_mv <- suppressWarnings(ms_var_fit(Y[1:100, ], n_lag = 1L, k = 2L, diag_cov = TRUE))
  P <- fit_mv@Coeff$P

  # Dynamic MS-VAR analytic
  fc1 <- ms_forecast(fit_mv, n_ahead = 2L, init_prob = c(1, 0))
  fc2 <- ms_forecast(fit_mv, n_ahead = 2L, init_prob = c(0, 1))
  expect_equal(as.numeric(fc1$stateProb[1L, ]), as.numeric(P %*% c(1, 0)), tolerance = 1e-12)
  expect_equal(as.numeric(fc2$stateProb[1L, ]), as.numeric(P %*% c(0, 1)), tolerance = 1e-12)
  expect_false(isTRUE(all.equal(fc1$condMean, fc2$condMean)))

  # Exogenous newdata
  x_ex <- fit_mv@indep[[1L]][nrow(fit_mv@indep[[1L]]), , drop = FALSE]
  fc_ex1 <- ms_forecast(fit_mv, newdata = x_ex, n_ahead = 1L, init_prob = c(1, 0))
  expect_equal(as.numeric(fc_ex1$stateProb[1L, ]), as.numeric(P %*% c(1, 0)), tolerance = 1e-12)
})

test_that("Fix 8: ms_simulate and ms_simulate_mv support dist = 't' and coeff$v", {
  set.seed(303)
  P <- matrix(c(0.9, 0.1, 0.1, 0.9), 2L, 2L)
  S <- list(c(1), c(1))
  cov_list <- list(diag(2), diag(2))
  coeff_t <- list(
    P = P,
    S = S,
    nS_param = list(matrix(numeric(0), 0, 1), matrix(numeric(0), 0, 1)),
    S_param = list(matrix(c(0, 0), 1, 2), matrix(c(0, 0), 1, 2)),
    covMat = cov_list,
    v = c(4, 4)
  )

  sim_t <- ms_simulate(nr = 5000L, coeff = coeff_t, k = 2L, dist = "t")
  expect_true(S7::S7_inherits(sim_t, MS_MV_Simul))
  # For MVT with df = 4 and scale I_2, theoretical variance per coord is v/(v-2) = 2.0
  emp_var <- apply(sim_t@dep, 2L, stats::var)
  expect_gt(mean(emp_var), 1.55)
  expect_lt(mean(emp_var), 2.55)

  # Missing v with dist = "t" errors
  coeff_no_v <- coeff_t
  coeff_no_v$v <- NULL
  expect_error(ms_simulate(nr = 50L, coeff = coeff_no_v, k = 2L, dist = "t"), "coeff\\$v")

  # Fitted MS_MV_Model with dist = "t" simulates cleanly
  data(us_macro)
  Y <- cbind(
    gdp_growth = diff(log(us_macro$gdp)) * 100,
    du = diff(us_macro$unrate)
  )
  fit_mvt <- suppressWarnings(ms_var_fit(Y[1:80, ], n_lag = 1L, k = 2L, dist = "t", diag_cov = TRUE))
  sim_from_fit <- ms_simulate(nr = 100L, coeff = fit_mvt)
  expect_true(S7::S7_inherits(sim_from_fit, MS_MV_Simul))
  expect_equal(nrow(sim_from_fit@dep), 100L)
})

test_that("Fix 9: ms_score aligns crps_t length with log_ft when dep has NAs", {
  data(dep)
  data(indep)
  df <- data.frame(y = as.numeric(dep), x1 = indep[, 2L], x2 = indep[, 3L])
  fit <- ms_fit(y ~ x1 + x2, data = df[1:180, ], switching = ~ 1, k = 2L)

  df_new <- df[181:205, ]
  df_new$y[c(3L, 12L)] <- NA_real_
  sc <- ms_score(fit, newdata = df_new)

  expect_equal(length(sc$crps_t), nrow(df_new))
  expect_equal(length(sc$log_ft), nrow(df_new))
  expect_equal(which(is.na(sc$crps_t)), c(3L, 12L))
  expect_equal(sc$n_obs, nrow(df_new) - 2L)
  expect_true(is.finite(sc$crps))
  expect_equal(sc$crps, mean(sc$crps_t, na.rm = TRUE), tolerance = 1e-12)
})

test_that("Fix 10: low-severity edge cases (plot.ms_fevd, ms_simulate n_S==0/sigma, ms_var_fit, mv newdata)", {
  # 10a: plot.ms_fevd when n_ahead = 1
  data(us_macro)
  Y <- cbind(
    gdp_growth = diff(log(us_macro$gdp)) * 100,
    du = diff(us_macro$unrate)
  )
  fit_mv <- suppressWarnings(ms_var_fit(Y[1:100, ], n_lag = 1L, k = 2L, diag_cov = FALSE))
  fv1 <- ms_fevd(fit_mv, n_ahead = 1L)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_no_error(plot(fv1))

  # 10b: ms_simulate when n_S == 0 and S_param omitted + sigma validation
  P <- matrix(c(0.85, 0.15, 0.10, 0.90), 2L, 2L)
  sim_ns <- ms_simulate(
    nr = 60L,
    coeff = list(P = P, S = c(0, 0), nS_param = c(0.5, -0.2), sigma = c(0.5, 1.5)),
    k = 2L
  )
  expect_true(S7::S7_inherits(sim_ns, MS_Simul))
  expect_equal(nrow(sim_ns@dep), 60L)
  expect_error(
    ms_simulate(nr = 50L, coeff = list(P = P, S = c(1), S_param = c(0, 1)), k = 2L),
    "sigma"
  )

  # 10c: ms_var_fit min nr check for n_lag >= 4 & warnings for ignored MSM / MS-VAR options
  expect_error(ms_var_fit(rnorm(7), n_lag = 4L, k = 2L), "need at least 8")
  data(gnp_hamilton)
  g <- diff(gnp_hamilton) / gnp_hamilton[-length(gnp_hamilton)] * 100
  expect_warning(
    ms_var_fit(g[1:80], n_lag = 1L, k = 2L, type = "MSM", switching = "intercept"),
    "switching"
  )
  expect_warning(
    ms_var_fit(g[1:80], n_lag = 1L, k = 2L, type = "MSM", intercept = FALSE),
    "intercept"
  )
  expect_warning(
    ms_var_fit(g[1:80], n_lag = 1L, k = 2L, type = "MSM", optimizer = "EM"),
    "BFGS"
  )
  expect_warning(
    ms_var_fit(Y[1:80, ], n_lag = 1L, k = 2L, switching_sigma = FALSE),
    "switching_sigma"
  )

  # 10d: exogenous ms_forecast_mv 1D vector newdata & ncol validation
  x_vec <- as.numeric(fit_mv@indep[[1L]][nrow(fit_mv@indep[[1L]]), ])
  fc_vec <- ms_forecast(fit_mv, newdata = x_vec, n_ahead = 1L)
  expect_equal(dim(fc_vec$condMean), c(1L, 2L))
  expect_error(
    ms_forecast(fit_mv, newdata = matrix(1, nrow = 1L, ncol = 1L), n_ahead = 1L),
    "must match"
  )
})
