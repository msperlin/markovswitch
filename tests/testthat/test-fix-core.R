# Regression tests for core C and estimation engine bug fixes

test_that("EM returns exact post-M-step log-likelihood when maxit is reached and handles maxit = 0", {
  set.seed(101)
  n <- 120L
  X <- cbind(1, rnorm(n))
  y <- c(rnorm(60, mean = -1, sd = 0.5), rnorm(60, mean = 2, sd = 1.2))
  S <- c(1, 0)

  # Non-converged EM (maxit = 2): fit@LL must match true LL at fit@paramVec
  fit_em <- suppressWarnings(
    ms_fit_matrix(y, X, S = S, k = 2L, dist = "Normal", optimizer = "EM",
                  control = list(maxit = 2L))
  )
  true_ll <- ms_loglik(
    fit_em@paramVec, dep = y,
    indep_S = X[, 1L, drop = FALSE], indep_nS = X[, 2L, drop = FALSE],
    k = 2L, S = S, dist = "Normal", type = "optim"
  )
  expect_equal(fit_em@LL, true_ll, tolerance = 1e-10)

  # maxit = 0 should not crash with 'iter not found' and should return exact initial LL
  fit_em0 <- suppressWarnings(
    ms_fit_matrix(y, X, S = S, k = 2L, dist = "Normal", optimizer = "EM",
                  control = list(maxit = 0L))
  )
  true_ll0 <- ms_loglik(
    fit_em0@paramVec, dep = y,
    indep_S = X[, 1L, drop = FALSE], indep_nS = X[, 2L, drop = FALSE],
    k = 2L, S = S, dist = "Normal", type = "optim"
  )
  expect_equal(fit_em0@LL, true_ll0, tolerance = 1e-10)

  # Multivariate EM: maxit = 2 and maxit = 0
  Y_mv <- cbind(y, c(rnorm(60, 1, 0.5), rnorm(60, -1, 1.0)))
  X_mv <- list(matrix(1, n, 1L), matrix(1, n, 1L))
  S_mv <- list(1L, 1L)
  em_mv2 <- em_multivariate_normal(
    dep = Y_mv, indep_S_list = X_mv, indep_nS_list = list(matrix(0, n, 0L), matrix(0, n, 0L)),
    k = 2L, nEq = 2L, n_S = c(1L, 1L), n_nS = c(0L, 0L),
    theta0 = c(-0.5, 0.5, 0.5, -0.5, log(1), log(1), log(1), log(1), 1.5, -1.5),
    diag_cov = TRUE, maxit = 2L
  )
  true_mv_ll <- mv_loglik_core(
    em_mv2$par, dep = Y_mv,
    indep_S_list = X_mv, indep_nS_list = list(matrix(0, n, 0L), matrix(0, n, 0L)),
    k = 2L, nEq = 2L, n_S = c(1L, 1L), n_nS = c(0L, 0L),
    diag_cov = TRUE, dist = "Normal", type = "optim"
  )
  expect_equal(em_mv2$ll, true_mv_ll, tolerance = 1e-10)

  em_mv0 <- em_multivariate_normal(
    dep = Y_mv, indep_S_list = X_mv, indep_nS_list = list(matrix(0, n, 0L), matrix(0, n, 0L)),
    k = 2L, nEq = 2L, n_S = c(1L, 1L), n_nS = c(0L, 0L),
    theta0 = c(-0.5, 0.5, 0.5, -0.5, log(1), log(1), log(1), log(1), 1.5, -1.5),
    diag_cov = TRUE, maxit = 0L
  )
  expect_identical(em_mv0$iter, 0L)
  expect_true(is.finite(em_mv0$ll))
})

test_that("ms_filter handles separate tvtp_newdata, validates dims/finiteness, and subsets time_index", {
  set.seed(202)
  n <- 140L
  df <- data.frame(
    y = c(rnorm(70, -1, 0.6), rnorm(70, 1.5, 0.8)),
    x1 = rnorm(n),
    z1 = rnorm(n)
  )
  fit_tvtp <- suppressWarnings(
    ms_fit(y ~ x1, data = df[1:100, ], switching = ~ 1, tvtp = ~ z1, k = 2L,
           control = list(maxit = 100L))
  )

  # Separate tvtp_newdata as data.frame (newdata omits z1)
  nd_no_z <- df[101:140, c("y", "x1")]
  z_df <- df[101:140, "z1", drop = FALSE]
  res_sep_df <- ms_filter(fit_tvtp, newdata = nd_no_z, tvtp_newdata = z_df)
  res_combined <- ms_filter(fit_tvtp, newdata = df[101:140, ])
  expect_equal(res_sep_df$LL, res_combined$LL, tolerance = 1e-12)
  expect_equal(res_sep_df$filtProb, res_combined$filtProb, tolerance = 1e-12)

  # Separate tvtp_newdata as matrix
  z_mat <- cbind(1, df$z1[101:140])
  res_sep_mat <- ms_filter(fit_tvtp, newdata = nd_no_z, tvtp_newdata = z_mat)
  expect_equal(res_sep_mat$LL, res_combined$LL, tolerance = 1e-12)

  # Validation of Z_new dims and finiteness
  expect_error(ms_filter(fit_tvtp, newdata = nd_no_z, tvtp_newdata = z_mat[1:10, , drop = FALSE]), "nrow")
  expect_error(ms_filter(fit_tvtp, newdata = nd_no_z, tvtp_newdata = z_mat[, 1L, drop = FALSE]), "ncol")
  z_bad <- z_mat
  z_bad[1L, 2L] <- Inf
  expect_error(ms_filter(fit_tvtp, newdata = nd_no_z, tvtp_newdata = z_bad), "infinite")

  # time_index subsetted when predictor NA drops rows
  nd_na <- df[101:120, ]
  nd_na$x1[c(3L, 7L)] <- NA
  ti <- seq.Date(as.Date("2020-01-01"), by = "day", length.out = 20L)
  res_ti <- ms_filter(fit_tvtp, newdata = nd_na, time_index = ti)
  expect_length(res_ti$time_index, 18L)
  expect_equal(res_ti$time_index, ti[-c(3L, 7L)])
})

test_that("skewed Student-t has no discontinuity at v = 1.05 and exact analytical gradients", {
  set.seed(303)
  y <- c(-1.2, 0.4, 2.1, -0.3, 0.8, -0.7, 1.5, -1.8)
  cm <- matrix(0, nrow = length(y), ncol = 2L)

  # Continuous across v = 1.05 in C log-density
  ll_lo <- univariate_log_densities_cpp(y, cm, c(1, 1), c(1.04999, 5), "st", skew = c(1.4, 0.8))
  ll_hi <- univariate_log_densities_cpp(y, cm, c(1, 1), c(1.05001, 5), "st", skew = c(1.4, 0.8))
  expect_lt(max(abs(ll_lo - ll_hi)), 1e-2)

  # unpack_free_unconstrained enforces smooth lower bound v > 1.05 for st
  spec <- build_param_spec(k = 2L, n_S = 1L, n_nS = 0L, dist = "st")
  raw_p <- c(1.0, 1.5, -0.5, 0.5, 1.08, 6.0, 1.3, 0.75, 0.85, 0.15)
  th <- pack_free_unconstrained(raw_p, spec)
  raw_rt <- unpack_free_unconstrained(th, spec)
  expect_equal(raw_rt, raw_p, tolerance = 1e-10)

  # Analytical gradient matches central finite differences near boundary (v = 1.08) and interior (v = 6)
  X_S <- matrix(1, nrow = length(y), ncol = 1L)
  X_nS <- matrix(0, nrow = length(y), ncol = 0L)
  ll_fn <- function(t) {
    rp <- unpack_free_unconstrained(t, spec)
    ms_loglik(rp, dep = y, indep_S = X_S, indep_nS = X_nS, k = 2L, S = 1L, dist = "st", type = "optim")
  }
  g_ana <- univariate_grad_unc(th, dep = y, indep_S = X_S, indep_nS = X_nS, spec = spec)
  eps <- 1e-6
  g_num <- vapply(seq_along(th), function(i) {
    tp <- th; tm <- th
    tp[i] <- tp[i] + eps; tm[i] <- tm[i] - eps
    (ll_fn(tp) - ll_fn(tm)) / (2 * eps)
  }, numeric(1))
  rel_err <- max(abs(g_ana - g_num)) / max(1, max(abs(g_num)))
  expect_lt(rel_err, 1e-6)
})

test_that("sGED and GED do not overflow for large K and analytical gradients stay exact", {
  set.seed(404)
  y <- rnorm(12)
  cm <- matrix(0, nrow = length(y), ncol = 2L)

  # Direct C call with extreme K = 200 returns finite fallback instead of -Inf/NaN
  ll_ext <- univariate_log_densities_cpp(y, cm, c(1, 1), c(200, 0.5), "sGED", skew = c(1.3, 0.8))
  expect_true(all(is.finite(ll_ext)))

  # Unconstrained unpack clamps K <= 50 so M1/M2 never overflow
  spec <- build_param_spec(k = 2L, n_S = 1L, n_nS = 0L, dist = "sGED")
  raw_p <- c(1.0, 1.5, -0.3, 0.4, 0.6, 1.2, 1.3, 0.75, 0.85, 0.15)
  th <- pack_free_unconstrained(raw_p, spec)
  th_huge_K <- th
  th_huge_K[5L] <- 20
  raw_huge <- unpack_free_unconstrained(th_huge_K, spec)
  coeff_huge <- unpack_raw_params(raw_huge, 2L, 1L, 0L, "sGED")
  expect_lte(max(coeff_huge$K), 50)
  expect_true(all(is.finite(regime_innovation_var(coeff_huge, "sGED"))))
  expect_true(all(is.finite(regime_innovation_var(coeff_huge, "GED"))))

  # Analytical gradient matches central finite differences for sGED
  X_S <- matrix(1, nrow = length(y), ncol = 1L)
  X_nS <- matrix(0, nrow = length(y), ncol = 0L)
  ll_fn <- function(t) {
    rp <- unpack_free_unconstrained(t, spec)
    ms_loglik(rp, dep = y, indep_S = X_S, indep_nS = X_nS, k = 2L, S = 1L, dist = "sGED", type = "optim")
  }
  g_ana <- univariate_grad_unc(th, dep = y, indep_S = X_S, indep_nS = X_nS, spec = spec)
  eps <- 1e-6
  g_num <- vapply(seq_along(th), function(i) {
    tp <- th; tm <- th
    tp[i] <- tp[i] + eps; tm[i] <- tm[i] - eps
    (ll_fn(tp) - ll_fn(tm)) / (2 * eps)
  }, numeric(1))
  rel_err <- max(abs(g_ana - g_num)) / max(1, max(abs(g_num)))
  expect_lt(rel_err, 1e-6)
})

test_that("dot formulas work in ms_fit and ms_filter and one-sided formulas abort cleanly", {
  set.seed(505)
  n <- 120L
  df <- data.frame(
    y = c(rnorm(60, -1, 0.5), rnorm(60, 1.5, 0.8)),
    x1 = rnorm(n),
    x2 = rnorm(n)
  )

  fit_dot <- suppressWarnings(
    ms_fit(y ~ ., data = df[1:90, ], switching = ~ 1, k = 2L, control = list(maxit = 100L))
  )
  expect_true(S7::S7_inherits(fit_dot, MS_Model))
  expect_identical(fit_dot@sizeModel$nIndep, 3L)

  flt_dot <- ms_filter(fit_dot, newdata = df[91:120, ])
  expect_s3_class(flt_dot, "ms_filter")
  expect_true(is.finite(flt_dot$LL))

  # One-sided formula cleanly rejected
  expect_error(ms_fit(~ x1 + x2, data = df, k = 2L), "two-sided")
  expect_error(ms_fit(y ~ x1, data = df, tvtp = y ~ x2, k = 2L), "one-sided")
})

test_that("const_coeff$P normalizes near-1 columns and rejects NaN/Inf in const_coeff", {
  # k = 3 with column sum = 1.00008 (within 1e-4) should normalize and NOT produce negative P[3, 1]
  P_const <- matrix(NA_real_, 3L, 3L)
  P_const[, 1L] <- c(0.50004, 0.50004, 0)
  spec <- build_param_spec(k = 3L, n_S = 1L, n_nS = 0L, dist = "Normal",
                           const_coeff = list(P = P_const))
  expect_equal(sum(spec$P_col_fixed[[1L]]), 1, tolerance = 1e-15)
  th0 <- rep(0, spec$n_free)
  raw_p <- unpack_free_unconstrained(th0, spec)
  coeff <- unpack_raw_params(raw_p, 3L, 1L, 0L, "Normal")
  expect_true(all(coeff$P >= 0))
  expect_equal(colSums(coeff$P), rep(1, 3L), tolerance = 1e-12)

  # Reject Inf, -Inf, NaN in const_coeff fields
  expect_error(build_param_spec(2L, 1L, 0L, "Normal", const_coeff = list(sigma = c(Inf, NA))), "infinite")
  expect_error(build_param_spec(2L, 1L, 0L, "Normal", const_coeff = list(sigma = c(NaN, NA))), "NaN")
  expect_error(build_param_spec(2L, 1L, 0L, "Normal", const_coeff = list(indep_S = matrix(c(Inf, NA), 1L, 2L))), "infinite")
  expect_error(build_param_spec(2L, 1L, 1L, "Normal", const_coeff = list(indep_nS = -Inf)), "infinite")
  expect_error(build_param_spec(2L, 1L, 0L, "t", const_coeff = list(v = c(Inf, NA))), "infinite")
  expect_error(build_param_spec(2L, 1L, 0L, "GED", const_coeff = list(K = c(100, NA))), "50")
  expect_error(build_param_spec(2L, 1L, 0L, "sNormal", const_coeff = list(skew = c(NaN, NA))), "NaN")
  P_nan <- matrix(c(NaN, NaN, NA, NA), 2L, 2L)
  expect_error(build_param_spec(2L, 1L, 0L, "Normal", const_coeff = list(P = P_nan)), "NaN")
})

test_that("ms_fit_matrix guards NA/NaN/Inf in k, S, and n_starts cleanly", {
  y <- rnorm(30)
  X <- cbind(1, rnorm(30))

  expect_error(ms_fit_matrix(y, X, S = c(1, 0), k = NA), "finite integer")
  expect_error(ms_fit_matrix(y, X, S = c(1, 0), k = NaN), "finite integer")
  expect_error(ms_fit_matrix(y, X, S = c(1, 0), k = Inf), "finite integer")
  expect_error(ms_fit_matrix(y, X, S = c(1, 0), k = 2.5), "finite integer")

  expect_error(ms_fit_matrix(y, X, S = c(1, NA), k = 2L), "only `0` and `1`")
  expect_error(ms_fit_matrix(y, X, S = c(1, NaN), k = 2L), "only `0` and `1`")
  expect_error(ms_fit_matrix(y, X, S = c(1, Inf), k = 2L), "only `0` and `1`")

  expect_error(ms_fit_matrix(y, X, S = c(1, 0), k = 2L, n_starts = NA), "finite positive integer")
  expect_error(ms_fit_matrix(y, X, S = c(1, 0), k = 2L, n_starts = NaN), "finite positive integer")
  expect_error(ms_fit_matrix(y, X, S = c(1, 0), k = 2L, n_starts = Inf), "finite positive integer")
})

test_that("ms_filter multivariate handles data.frame newdata and validates dims/NAs", {
  set.seed(606)
  n <- 100L
  Y <- cbind(
    c(rnorm(50, -1, 0.5), rnorm(50, 1.5, 0.7)),
    c(rnorm(50, 1, 0.6), rnorm(50, -1.2, 0.5))
  )
  X <- cbind(1, rnorm(n))
  fit_mv <- suppressWarnings(
    ms_fit_mv(Y[1:80, ], list(X[1:80, ], X[1:80, ]), S = list(c(1, 0), c(1, 0)),
              k = 2L, optimizer = "EM", control = list(maxit = 50L))
  )

  # Passing a single data.frame should broadcast to both equations rather than splitting columns
  nd_df <- as.data.frame(X[81:100, ])
  res_df <- ms_filter(fit_mv, newdata = nd_df, dep = Y[81:100, ])
  res_mat <- ms_filter(fit_mv, newdata = X[81:100, ], dep = Y[81:100, ])
  expect_equal(res_df$LL, res_mat$LL, tolerance = 1e-12)

  # Dimension & NA/Inf validation
  expect_error(ms_filter(fit_mv, newdata = list(X[81:100, ]), dep = Y[81:100, ]), "length")
  expect_error(ms_filter(fit_mv, newdata = X[81:95, ], dep = Y[81:100, ]), "nrow")
  expect_error(ms_filter(fit_mv, newdata = X[81:100, 1L, drop = FALSE], dep = Y[81:100, ]), "ncol")
  Y_na <- Y[81:100, ]
  Y_na[1L, 1L] <- NA
  expect_error(ms_filter(fit_mv, newdata = X[81:100, ], dep = Y_na), "NA")
})

test_that("minor edge cases: saddle-point init, kim_smoother zero-row fallback, run_optimizer control", {
  # 1. Centered y ~ 1 with switching_sigma = FALSE should escape symmetric saddle point
  set.seed(707)
  y_raw <- c(rnorm(80, -2, 0.5), rnorm(80, 2, 0.5))
  y_centered <- y_raw - mean(y_raw)
  fit_hom <- suppressWarnings(
    ms_fit_matrix(y_centered, matrix(1, length(y_centered), 1L), S = 1L, k = 2L,
                  switching_sigma = FALSE, optimizer = "BFGS")
  )
  expect_gt(abs(diff(as.numeric(fit_hom@Coeff$indep_S))), 1.0)

  # 2. kim_smoother_cpp and kim_smoother_tvtp_cpp fallback when row_sum == 0
  filt_deg <- matrix(c(0.3, 0.7, 0.4, 0.6, 0.2, 0.8), nrow = 3L, ncol = 2L, byrow = TRUE)
  pred_zero <- matrix(0, nrow = 3L, ncol = 2L)
  P <- matrix(c(0.9, 0.1, 0.1, 0.9), nrow = 2L, ncol = 2L)
  sm_const <- kim_smoother_cpp(filt_deg, pred_zero, P)
  expect_equal(rowSums(sm_const), rep(1, 3L), tolerance = 1e-12)
  expect_equal(sm_const[1L, ], filt_deg[1L, ], tolerance = 1e-12)

  P_arr <- array(rep(P, 3L), dim = c(2L, 2L, 3L))
  sm_tvtp <- kim_smoother_tvtp_cpp(filt_deg, pred_zero, P_arr)
  expect_equal(rowSums(sm_tvtp), rep(1, 3L), tolerance = 1e-12)
  expect_equal(sm_tvtp[1L, ], filt_deg[1L, ], tolerance = 1e-12)

  # 3. run_optimizer Nelder-Mead fallback preserves user control (maxit)
  eval_count <- 0L
  fn_slow <- function(x) {
    eval_count <<- eval_count + 1L
    sum((x - 10)^2)
  }
  gr_slow <- function(x) 2 * (x - 10)
  res_opt <- run_optimizer(c(0, 0), fn = fn_slow, optimizer = "BFGS",
                           control = list(maxit = 1L), gr = gr_slow)
  # With maxit = 1, BFGS + Nelder-Mead fallback should do only a handful of evals, nowhere near 2000
  expect_lt(eval_count, 50L)
})
