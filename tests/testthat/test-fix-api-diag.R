test_that("Fix 1: regime_cdf matches numerical integration of skewed log-densities", {
  for (dist in c("sNormal", "st", "sGED")) {
    dp <- if (dist == "st") 6 else if (dist == "sGED") 0.7 else 0
    for (xi in c(0.5, 2.0)) {
      mu <- 1.2
      sigma <- 1.5
      xs <- c(-3.0, -1.0, 0.0, 1.2, 2.5, 5.0)
      cdf_vals <- regime_cdf(xs, mu, sigma, dist, dist_param = if (dp == 0) NULL else dp, skew = xi)

      # Numerical integration of the C log-density from -Inf to x
      pdf_fn <- function(v) {
        ll <- univariate_log_densities_cpp(
          dep = v,
          cond_mean = matrix(mu, nrow = length(v), ncol = 1L),
          sigma = sigma,
          dist_param = dp,
          dist = dist,
          skew = xi
        )
        exp(as.numeric(ll[, 1L]))
      }
      num_cdf <- vapply(xs, function(x_hi) {
        stats::integrate(pdf_fn, lower = -Inf, upper = x_hi, rel.tol = 1e-8)$value
      }, numeric(1))

      expect_equal(cdf_vals, num_cdf, tolerance = 1e-5,
                   info = sprintf("dist=%s, xi=%.1f", dist, xi))
    }
  }
})

test_that("Fix 2: MSM-AR methods and diagnostics use exact Hamilton (1989) expanded state model", {
  data(gnp_hamilton)
  gnp_growth <- 100 * diff(log(gnp_hamilton))
  fit_msm <- ms_var_fit(gnp_growth, n_lag = 2, k = 2, type = "MSM",
                        switching_sigma = FALSE, n_starts = 2, sort_regimes = "indep_S")

  y_mean <- mean(as.numeric(fit_msm@dep))
  f_filt <- stats::fitted(fit_msm, type = "filtered")
  f_pred <- stats::fitted(fit_msm, type = "predicted")
  f_smoo <- stats::fitted(fit_msm, type = "smoothed")

  expect_equal(length(f_pred), length(f_filt))
  expect_equal(length(f_smoo), length(f_filt))
  expect_true(abs(mean(f_pred) - y_mean) < 0.08)
  expect_true(abs(mean(f_smoo) - y_mean) < 0.08)

  r_pred <- stats::residuals(fit_msm, type = "predicted")
  r_std <- stats::residuals(fit_msm, type = "standardized")
  expect_true(abs(mean(r_pred)) < 0.08)
  expect_true(abs(mean(r_std)) < 0.08)
  expect_true(stats::sd(r_std) > 0.7 && stats::sd(r_std) < 1.3)

  # simulate() for MSM-AR should match stationary mean rather than MSI bias
  sims <- stats::simulate(fit_msm, nsim = 15, seed = 123)
  expect_equal(nrow(sims), nrow(fit_msm@dep))
  expect_equal(ncol(sims), 15L)
  expect_true(all(is.finite(as.matrix(sims))))
  expect_true(abs(mean(as.matrix(sims)) - y_mean) < 0.20)

  # ms_viterbi() on MSM-AR
  vit <- ms_viterbi(fit_msm)
  expect_equal(length(vit), nrow(fit_msm@dep))
  expect_true(all(vit %in% 1:2))
  smooth_cls <- max.col(fit_msm@smoothProb, ties.method = "first")
  expect_gt(mean(vit == smooth_cls), 0.85)

  # ms_pit() on MSM-AR
  pit <- ms_pit(fit_msm)
  expect_true(all(is.finite(pit$pit)))
  expect_true(abs(mean(pit$z)) < 0.12)

  # ms_spec_tests() on MSM-AR
  spec <- ms_spec_tests(fit_msm, lags = 2L)
  expect_s3_class(spec, "ms_spec_tests")
  expect_true(all(is.finite(spec$table$statistic)))

  # ms_lr_test() on MSM-AR (k0 = 1)
  lr <- suppressWarnings(ms_lr_test(fit_msm, n_boot = 2L, k0 = 1L, seed = 42))
  expect_s3_class(lr, "ms_lr_test")
  expect_true(is.finite(lr$statistic) && lr$statistic >= 0)
  expect_true(is.finite(lr$p_value) && lr$p_value > 0 && lr$p_value <= 1)
})

test_that("Fix 2b: simulate(MS_Model) handles leading NAs in dep for AR models", {
  data(gnp_hamilton)
  gnp_growth <- 100 * diff(log(gnp_hamilton))
  fit_ar <- ms_var_fit(gnp_growth, n_lag = 2, k = 2, type = "MSI")
  fit_ar@dep[1:2, 1L] <- NA_real_

  sim_ar <- stats::simulate(fit_ar, nsim = 2, seed = 7)
  expect_true(all(is.finite(as.matrix(sim_ar))))
})

test_that("Fix 3: ms_order_regimes permutes vcov and TVTP SEs with const_coeff", {
  data(dep)
  data(indep)
  df <- data.frame(y = as.numeric(dep[1:180]), x1 = indep[1:180, 2])
  fit <- ms_fit(
    y ~ x1, data = df, switching = ~ 1, k = 2,
    const_coeff = list(sigma = c(2.0, NA)),
    sort_regimes = FALSE
  )
  fit_ord <- ms_order_regimes(fit, order = c(2L, 1L))

  V_ord <- stats::vcov(fit_ord)
  expect_false(is.null(V_ord))
  se_vcov <- sqrt(pmax(diag(V_ord), 0))
  # Compare Coeff_Std against sqrt(diag(vcov(fit_ord)))
  expect_equal(unname(se_vcov["(Intercept) [R1]"]), as.numeric(fit_ord@Coeff_Std$indep_S[1L, 1L]), tolerance = 1e-4)
  expect_equal(unname(se_vcov["(Intercept) [R2]"]), as.numeric(fit_ord@Coeff_Std$indep_S[1L, 2L]), tolerance = 1e-4)
  expect_equal(unname(se_vcov["sigma [R1]"]), as.numeric(fit_ord@Coeff_Std$sigma[1L, 1L]), tolerance = 1e-4)
  expect_equal(unname(se_vcov["sigma [R2]"]), as.numeric(fit_ord@Coeff_Std$sigma[1L, 2L]), tolerance = 1e-4)
  expect_equal(as.numeric(fit_ord@Coeff_Std$sigma[1L, 2L]), 0)
  expect_gt(as.numeric(fit_ord@Coeff_Std$sigma[1L, 1L]), 0)

  # Also verify const_coeff + TVTP reordering updates Coeff_Std$tvtp consistently
  set.seed(11)
  df$z1 <- stats::rnorm(nrow(df))
  fit_tv <- ms_fit(
    y ~ x1, data = df, switching = ~ 1, tvtp = ~ z1, k = 2,
    const_coeff = list(sigma = c(2.0, NA)),
    sort_regimes = FALSE
  )
  fit_tv_ord <- ms_order_regimes(fit_tv, order = c(2L, 1L))
  V_tv <- stats::vcov(fit_tv_ord)
  expect_false(is.null(V_tv))
  se_tv <- sqrt(pmax(diag(V_tv), 0))
  tvtp_terms <- grep("^TVTP", names(se_tv), value = TRUE)
  se_tvtp_list <- unlist(lapply(fit_tv_ord@Coeff_Std$tvtp, as.numeric), use.names = FALSE)
  expect_equal(unname(se_tv[tvtp_terms]), se_tvtp_list, tolerance = 1e-4)
})

test_that("Fix 4: ms_select aligns complete cases across predictors and TVTP for k = 1 and k >= 2", {
  data(dep)
  data(indep)
  set.seed(21)
  df <- data.frame(
    y = as.numeric(dep[1:120]),
    x1 = indep[1:120, 2],
    z1 = stats::rnorm(120)
  )
  df$x1[c(5, 10)] <- NA_real_
  df$z1[c(20, 25, 30)] <- NA_real_

  sel <- suppressWarnings(
    ms_select(y ~ x1, data = df, switching = ~ 1, tvtp = ~ z1, k = 1:2, dist = "Normal")
  )
  expect_true(all(c(1L, 2L) %in% sel$table$k))
  expect_false(is.null(sel$fits$k1_Normal))
  expect_false(is.null(sel$fits$k2_Normal))
  expect_equal(sel$fits$k1_Normal$nobs, stats::nobs(sel$fits$k2_Normal))
  expect_equal(sel$fits$k1_Normal$nobs, 115L)
})

test_that("Fix 5: DESCRIPTION declares R >= 4.0.0 and mentions skewed distributions", {
  desc_path <- system.file("DESCRIPTION", package = "markovswitch")
  if (!nzchar(desc_path)) desc_path <- "../../DESCRIPTION"
  dcf <- read.dcf(desc_path)
  expect_match(dcf[1L, "Depends"], "R \\(>= 4\\.0\\.0\\)")
  expect_match(dcf[1L, "Description"], "sNormal")
  expect_match(dcf[1L, "Description"], "st")
  expect_match(dcf[1L, "Description"], "sGED")
})

test_that("Fix 6: simulate(MS_MV_Model) supports MS-VAR dynamics and TVTP", {
  set.seed(101)
  nr <- 120L
  y1 <- numeric(nr)
  y2 <- numeric(nr)
  for (t in 2:nr) {
    y1[t] <- 0.7 * y1[t - 1L] + stats::rnorm(1, sd = 0.5)
    y2[t] <- 0.6 * y2[t - 1L] + 0.2 * y1[t - 1L] + stats::rnorm(1, sd = 0.5)
  }
  Y <- cbind(y1 = y1, y2 = y2)
  fit_var <- ms_var_fit(Y, n_lag = 1, k = 2, switching = "intercept", diag_cov = TRUE)

  # Test MS-VAR simulation with leading NA in dep
  fit_var_na <- fit_var
  fit_var_na@dep[1L, 1L] <- NA_real_
  sims_var <- stats::simulate(fit_var_na, nsim = 3, seed = 99)
  expect_equal(length(sims_var), 3L)
  expect_equal(dim(sims_var$sim_1), dim(fit_var@dep))
  expect_true(all(is.finite(sims_var$sim_1)))

  # Verify dynamic recursion (change A_1 to strong persistence and check lag-1 autocorrelation)
  fit_strong <- fit_var
  for (eq in 1:2) {
    fit_strong@Coeff$indep_nS[[eq]][, 1L] <- if (eq == 1L) c(0.9, 0.0) else c(0.0, 0.9)
    fit_strong@Coeff$indep_S[[eq]][1L, ] <- c(0, 0)
  }
  sim_strong <- stats::simulate(fit_strong, nsim = 1, seed = 55)$sim_1
  expect_gt(stats::cor(sim_strong[-1L, 1L], sim_strong[-nrow(sim_strong), 1L]), 0.6)

  # Test TVTP in simulate(MS_MV_Model): force regime 1 in first half, regime 2 in second half via P_t
  z_tv <- cbind(1, c(rep(-5, nr / 2), rep(5, nr / 2)))
  fit_tv <- ms_fit_mv(
    dep = Y,
    indep = matrix(1, nrow = nr, ncol = 1L),
    S = 1L, k = 2, tvtp_indep = z_tv, diag_cov = TRUE
  )
  # Override Coeff to make regimes sharply separated and P_t deterministic by half
  fit_tv@Coeff$indep_S[[1L]] <- matrix(c(-10, 10), nrow = 1L)
  fit_tv@Coeff$indep_S[[2L]] <- matrix(c(-10, 10), nrow = 1L)
  fit_tv@Coeff$covMat <- list(diag(0.01, 2), diag(0.01, 2))
  P_t_det <- array(0, dim = c(2, 2, nr))
  P_t_det[1, , 1:(nr / 2)] <- 1
  P_t_det[2, , (nr / 2 + 1):nr] <- 1
  fit_tv@Coeff$P_t <- P_t_det
  fit_tv@init_prob <- c(1, 0)

  sim_tv <- stats::simulate(fit_tv, nsim = 1, seed = 12)$sim_1
  expect_lt(mean(sim_tv[1:(nr / 2), 1L]), -5)
  expect_gt(mean(sim_tv[(nr / 2 + 1):nr, 1L]), 5)
})

test_that("Fix 7: ms_lr_test supports TVTP for k0 >= 2", {
  data(dep)
  data(indep)
  set.seed(33)
  df <- data.frame(y = as.numeric(dep[1:120]), x1 = indep[1:120, 2], z1 = stats::rnorm(120))
  fit_k3 <- suppressWarnings(
    ms_fit(y ~ x1, data = df, switching = ~ 1, tvtp = ~ z1, k = 3, optimizer = "BFGS")
  )
  lr_tv <- suppressWarnings(
    ms_lr_test(fit_k3, n_boot = 2L, k0 = 2L, seed = 42, optimizer = "BFGS")
  )
  expect_s3_class(lr_tv, "ms_lr_test")
  expect_equal(lr_tv$k0, 2L)
  expect_equal(lr_tv$k, 3L)
  expect_true(is.finite(lr_tv$statistic))
})

test_that("Fix 8: ms_spec_tests retains score orthogonalization for const_coeff and calendar lags across NAs", {
  data(dep)
  data(indep)
  df <- data.frame(y = as.numeric(dep[1:180]), x1 = indep[1:180, 2])
  fit_cc <- ms_fit(
    y ~ x1, data = df, switching = ~ 1, k = 2,
    const_coeff = list(sigma = c(2.0, NA))
  )
  spec_cc <- ms_spec_tests(fit_cc, lags = 2L)
  expect_true(isTRUE(spec_cc$score_orthogonalized))
  expect_true(all(is.finite(spec_cc$table$statistic)))

  # With NAs in dep, ms_spec_tests should run cleanly without compressing calendar lags
  df_na <- df
  df_na$y[c(30, 60, 90)] <- NA_real_
  fit_na <- ms_fit(y ~ x1, data = df_na, switching = ~ 1, k = 2)
  spec_na <- ms_spec_tests(fit_na, lags = 2L)
  expect_equal(spec_na$n_obs, 177L)
  expect_true(all(is.finite(spec_na$table$statistic)))
  expect_true(all(is.finite(spec_na$table$p_value)))
})

test_that("Fix 9: nobs consistency with NAs, S7 validators, anova guards, and ms_stability TVTP warning", {
  data(dep)
  data(indep)
  df <- data.frame(y = as.numeric(dep[1:120]), x1 = indep[1:120, 2])
  df$y[c(10, 20, 30)] <- NA_real_
  fit_na <- ms_fit(y ~ x1, data = df, switching = ~ 1, k = 2)

  expect_equal(stats::nobs(fit_na), 117L)
  expect_equal(attr(stats::logLik(fit_na), "nobs"), 117L)
  expect_equal(summary(fit_na)@nobs, 117L)
  if (requireNamespace("generics", quietly = TRUE)) {
    expect_equal(generics::glance(fit_na)$nobs, 117L)
  }

  # S7 validators reject NA and non-integer k / nEq cleanly
  expect_error(
    MS_Simul(
      nr = 10, dep = matrix(0, 10, 1), indep = matrix(1, 10, 1),
      Coeff = list(), S = 1, trueStates = matrix(1, 10, 2),
      k = NA_real_, distrib = "Normal"
    ),
    "single integer >= 2"
  )
  expect_error(
    MS_Simul(
      nr = 10, dep = matrix(0, 10, 1), indep = matrix(1, 10, 1),
      Coeff = list(), S = 1, trueStates = matrix(1, 10, 2),
      k = 2.5, distrib = "Normal"
    ),
    "single integer >= 2"
  )
  expect_error(
    MS_MV_Simul(
      nr = 10, dep = matrix(0, 10, 2), indep = list(matrix(1, 10, 1), matrix(1, 10, 1)),
      Coeff = list(), S = list(1, 1), trueStates = matrix(1, 10, 2),
      k = 2, nEq = NA_real_
    ),
    "single integer >= 2"
  )
  expect_error(
    MS_MV_Simul(
      nr = 10, dep = matrix(0, 10, 2), indep = list(matrix(1, 10, 1), matrix(1, 10, 1)),
      Coeff = list(), S = list(1, 1), trueStates = matrix(1, 10, 2),
      k = 2, nEq = 2.5
    ),
    "single integer >= 2"
  )

  # anova() rejects mismatched nobs and mixed MS_Model / MS_MV_Model
  fit_short <- ms_fit(y ~ x1, data = df[1:80, ], switching = ~ 1, k = 2)
  expect_error(stats::anova(fit_na, fit_short), "same number of observations")

  Y_mv <- cbind(as.numeric(dep[1:120]), as.numeric(indep[1:120, 2]))
  fit_mv <- ms_fit_mv(dep = Y_mv, indep = matrix(1, nrow = 120, ncol = 1), S = 1L, k = 2)
  expect_error(stats::anova(fit_na, fit_mv), "same class")

  # ms_stability() warns when has_tvtp = TRUE
  data(gnp_hamilton)
  gnp_growth <- 100 * diff(log(gnp_hamilton))
  set.seed(44)
  z_tv <- cbind(1, stats::rnorm(length(gnp_growth)))
  fit_ar_tv <- ms_var_fit(gnp_growth, n_lag = 1, k = 2, tvtp_indep = z_tv)
  expect_warning(stab_tv <- ms_stability(fit_ar_tv), "TVTP")
  expect_true(isTRUE(stab_tv$has_tvtp))
})
