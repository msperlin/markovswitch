test_that("ALD log-density in C matches exact check-loss formula and handles NA", {
  y <- c(-2.0, -0.5, 0.0, 1.2, NA_real_, 3.5)
  cm <- matrix(c(0.2, 0.2, 0.2, 0.2, 0.2, 0.2,
                 -1.0, -1.0, -1.0, -1.0, -1.0, -1.0), nrow = 6, ncol = 2)
  sig <- c(0.8, 1.5)
  tau <- 0.25

  ll_c <- markovswitch:::univariate_log_densities_cpp(
    dep = y, cond_mean = cm, sigma = sig, dist_param = c(tau, tau), dist = "ALD"
  )

  for (j in 1:2) {
    u <- y - cm[, j]
    rho <- ifelse(u >= 0, tau * u, (tau - 1) * u)
    ll_r <- log(tau * (1 - tau)) - log(sig[j]) - rho / sig[j]
    expect_equal(ll_c[!is.na(y), j], ll_r[!is.na(y)], tolerance = 1e-12)
    expect_true(is.na(ll_c[5L, j]))
  }
})

test_that("ms_simulate supports ALD and ms_qr_fit recovers quantiles", {
  set.seed(2026)
  P <- matrix(c(0.95, 0.05, 0.10, 0.90), nrow = 2, ncol = 2)
  tau_true <- 0.20
  coeff <- list(
    P = P, S = 1,
    nS_param = matrix(numeric(0), nrow = 0, ncol = 1),
    S_param = matrix(c(2.0, -2.0), nrow = 1, ncol = 2),
    sigma = matrix(c(0.4, 0.8), nrow = 1, ncol = 2),
    tau = tau_true
  )
  sim <- ms_simulate(nr = 400, coeff = coeff, k = 2, dist = "ALD")
  expect_true(S7::S7_inherits(sim, MS_Simul))
  expect_equal(sim@distrib, "ALD")

  df <- data.frame(y = as.numeric(sim@dep))
  fit <- ms_qr_fit(y ~ 1, data = df, tau = tau_true, k = 2, sort_regimes = "sigma")
  expect_true(S7::S7_inherits(fit, MS_Model))
  expect_equal(fit@distrib, "ALD")
  expect_equal(fit@sizeModel$tau, tau_true)
  expect_true(is.finite(fit@LL))
  expect_equal(fit@convergence, 0)
  expect_output(print(fit), "Quantile Regression")
  expect_output(print(summary(fit)), "Quantile Regression")

  # Multiple quantiles -> ms_qr_list with monotonic quantiles
  data(sp500_monthly)
  sub_sp <- sp500_monthly[1:180, ]
  qr_list <- ms_qr_fit(ret ~ 1, data = sub_sp, tau = c(0.10, 0.50, 0.90), k = 2, sort_regimes = "sigma")
  expect_s3_class(qr_list, "ms_qr_list")
  expect_length(qr_list, 3L)
  expect_output(print(qr_list), "ms_qr_list")
  q_means <- vapply(qr_list, function(m) mean(m@condMean), numeric(1))
  expect_true(q_means[1] < q_means[2] && q_means[2] < q_means[3])
})

test_that("GAS filter reduces identically to static Hamilton filter when A = 0, B = 0", {
  set.seed(101)
  nr <- 120
  k <- 2L
  ll_mat <- matrix(rnorm(nr * k, mean = -1.5, sd = 0.7), nrow = nr, ncol = k)
  P <- matrix(c(0.92, 0.08, 0.15, 0.85), nrow = 2, ncol = 2)
  omega <- c(log(P[1, 1] / P[2, 1]), log(P[1, 2] / P[2, 2]))

  f_static <- markovswitch:::hamilton_filter_cpp(ll_mat, P, init_prob = "ergodic")
  f_gas <- markovswitch:::hamilton_filter_gas_cpp(
    ll_mat, omega = omega, A = c(0, 0), B = c(0, 0), init_prob = "ergodic"
  )

  expect_equal(f_gas$ll, f_static$ll, tolerance = 1e-12)
  expect_equal(f_gas$filt_prob, f_static$filt_prob, tolerance = 1e-12)
  expect_equal(f_gas$pred_prob, f_static$pred_prob, tolerance = 1e-12)
})

test_that("ms_gas_fit estimates score-driven TVTP cleanly on S&P 500 data", {
  data(sp500_monthly)
  sub_sp <- sp500_monthly[1:200, ]
  set.seed(2026)
  fit_gas <- ms_gas_fit(ret ~ 1, data = sub_sp, k = 2, sort_regimes = "sigma")
  expect_true(S7::S7_inherits(fit_gas, MS_Model))
  expect_true(isTRUE(fit_gas@sizeModel$has_gas))
  expect_true(is.finite(fit_gas@LL))
  expect_equal(dim(fit_gas@Coeff$P_t), c(2L, 2L, nrow(sub_sp)))
  # Columns of P_t must sum to 1 at every t
  col_sums <- apply(fit_gas@Coeff$P_t, c(2L, 3L), sum)
  expect_true(all(abs(col_sums - 1) < 1e-10))
  expect_true(all(abs(fit_gas@Coeff$gas$B) < 1))
  expect_output(print(fit_gas), "Score-Driven")
  expect_output(print(summary(fit_gas)), "GAS")
})

test_that("Endogenous KPS filter reduces identically to exogenous Hamilton filter when rho = 0", {
  set.seed(202)
  nr <- 150
  y <- rnorm(nr, mean = 0.2, sd = 1.1)
  cm <- cbind(rep(0.8, nr), rep(-0.7, nr))
  sig <- c(0.6, 1.4)
  c_th <- c(qnorm(0.93), qnorm(0.12))
  P <- matrix(c(pnorm(c_th[1]), 1 - pnorm(c_th[1]), pnorm(c_th[2]), 1 - pnorm(c_th[2])), 2, 2)

  ll_mat <- markovswitch:::univariate_log_densities_cpp(y, cm, sig, c(0, 0), "Normal")
  f_exog <- markovswitch:::hamilton_filter_cpp(ll_mat, P, init_prob = "ergodic")
  f_endog <- markovswitch:::hamilton_filter_endog_cpp(
    y, cm, sig, c_th, rho = c(0, 0), init_prob = "ergodic"
  )

  expect_equal(f_endog$ll, f_exog$ll, tolerance = 1e-11)
  expect_equal(f_endog$filt_prob, f_exog$filt_prob, tolerance = 1e-11)
})

test_that("ms_endog_fit recovers endogeneity correlation rho on simulated KPS data", {
  set.seed(42)
  P <- matrix(c(0.94, 0.06, 0.12, 0.88), nrow = 2)
  sim <- ms_simulate_endog(500, mu = c(1.2, -1.2), sigma = c(0.5, 1.2), P = P, rho = -0.75)
  expect_true(S7::S7_inherits(sim, MS_Simul))

  df <- data.frame(y = as.numeric(sim@dep))
  fit_exog <- ms_fit(y ~ 1, data = df, k = 2, sort_regimes = "sigma")
  fit_endog <- ms_endog_fit(y ~ 1, data = df, n_starts = 2, sort_regimes = "sigma")

  expect_true(S7::S7_inherits(fit_endog, MS_Model))
  expect_true(isTRUE(fit_endog@sizeModel$is_endogenous))
  expect_true(fit_endog@LL >= fit_exog@LL - 1e-3)
  expect_true(fit_endog@Coeff$rho < -0.3)
  expect_output(print(fit_endog), "Endogenous")
  expect_output(print(summary(fit_endog)), "Endogeneity")

  # switching_rho = TRUE
  fit_sw <- ms_endog_fit(y ~ 1, data = df, switching_rho = TRUE, sort_regimes = "sigma")
  expect_length(fit_sw@Coeff$rho, 2L)
})

test_that("DDMS filter and smoother reduce identically to homogeneous MS when gamma1 = 0", {
  set.seed(303)
  nr <- 120
  k <- 2L
  D_max <- 15L
  ll_mat <- matrix(rnorm(nr * k, mean = -1.2, sd = 0.8), nrow = nr, ncol = k)
  g0 <- c(qlogis(0.92), qlogis(0.85))
  g1 <- c(0, 0)
  p_stay <- markovswitch:::ddms_build_pstay(g0, g1, D_max)
  exit_w <- markovswitch:::ddms_build_exit_w(numeric(0), k)
  erg <- markovswitch:::ddms_ergodic_init(p_stay, exit_w)

  P <- matrix(c(0.92, 0.08, 0.15, 0.85), nrow = 2, ncol = 2)
  f_hom <- markovswitch:::hamilton_filter_cpp(ll_mat, P, init_prob = "ergodic")
  s_hom <- markovswitch:::kim_smoother_cpp(f_hom$filt_prob, f_hom$pred_prob, P)

  f_dd <- markovswitch:::hamilton_filter_ddms_cpp(
    ll_mat, p_stay, exit_w, erg$init_exp, compute_smooth = TRUE
  )

  expect_equal(f_dd$ll, f_hom$ll, tolerance = 1e-11)
  expect_equal(f_dd$filt_prob, f_hom$filt_prob, tolerance = 1e-11)
  expect_equal(f_dd$smooth_prob, s_hom, tolerance = 1e-11)
  expect_equal(erg$exp_dur, 1 / (1 - diag(P)), tolerance = 1e-8)
})

test_that("ms_ddms_fit recovers duration dependence on simulated DDMS data", {
  set.seed(1234)
  sim <- ms_simulate_ddms(
    nr = 500, mu = c(1.5, -1.5), sigma = c(0.5, 1.0),
    gamma0 = c(3.2, 2.5), gamma1 = c(-0.30, -0.35), max_dur = 15L
  )
  expect_true(S7::S7_inherits(sim, MS_Simul))

  df <- data.frame(y = as.numeric(sim@dep))
  fit_dd <- ms_ddms_fit(y ~ 1, data = df, k = 2, max_dur = 15L, sort_regimes = "sigma")
  expect_true(S7::S7_inherits(fit_dd, MS_Model))
  expect_true(isTRUE(fit_dd@sizeModel$is_ddms))
  expect_true(is.finite(fit_dd@LL))
  expect_true(all(fit_dd@Coeff$ddms$gamma1 < 0))
  expect_equal(dim(fit_dd@Coeff$ddms$p_stay), c(15L, 2L))
  expect_output(print(fit_dd), "Duration-Dependent")
  expect_output(print(summary(fit_dd)), "Duration-Dependence")
})
