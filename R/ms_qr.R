# Markov-Switching Quantile Regression (MSQR) via Asymmetric Laplace Distribution (ALD)

#' Fit a Markov-Switching Quantile Regression Model (Matrix Interface)
#'
#' Estimates a univariate Markov-switching quantile regression model at quantile
#' level `tau` in `(0, 1)` by maximum likelihood using the Asymmetric Laplace
#' Distribution (ALD) check-loss likelihood and C-accelerated Hamilton filtering.
#'
#' @param dep Numeric vector or 1-column matrix of dependent observations.
#' @param indep Numeric matrix of explanatory variables (`nr x nIndep`).
#' @param S Numeric/integer indicator vector of length `ncol(indep)` with `1`
#'   for switching variables and `0` for non-switching variables.
#' @param tau Numeric scalar quantile level in `(0, 1)` (default `0.5`).
#' @param k Integer number of regimes (`>= 2`).
#' @param switching_sigma Logical; should the ALD scale parameter `sigma` switch
#'   across regimes? Default `TRUE`.
#' @param const_coeff Optional named list of fixed parameter constraints
#'   (`indep_nS`, `indep_S`, `sigma`, `P`).
#' @param tvtp_indep Optional numeric matrix (`nr x n_z`) of covariates driving
#'   Time-Varying Transition Probabilities (TVTP).
#' @param init_prob Initial state probability specification (`"ergodic"`,
#'   `"uniform"`, `"first"`, or numeric vector of length `k`).
#' @param std_method Standard error estimator: `"hessian"`, `"opg"`, or `"sandwich"`.
#' @param optimizer Optimization algorithm: `"BFGS"` (default), `"Nelder-Mead"`,
#'   or `"nlminb"`.
#' @param n_starts Integer number of optimization starting points (default `1L`).
#' @param sort_regimes Optional regime ordering (`FALSE`, `TRUE`, `"sigma"`,
#'   `"indep_S"`, or `"duration"`).
#' @param time_index Optional vector of observation timestamps.
#' @param parallel Logical; parallelize multi-start optimization on Unix?
#' @param progress Logical; show `cli` progress bar for multi-start?
#' @param control Optional list of optimizer control parameters.
#'
#' @return An S7 object of class [MS_Model] with `distrib = "ALD"`.
#' @keywords internal
ms_qr_fit_matrix <- function(dep, indep, S, tau = 0.5, k = 2L,
                             switching_sigma = TRUE,
                             const_coeff = NULL,
                             tvtp_indep = NULL,
                             init_prob = "ergodic",
                             std_method = c("hessian", "opg", "sandwich"),
                             optimizer = c("BFGS", "Nelder-Mead", "nlminb"),
                             n_starts = 1L,
                             sort_regimes = FALSE,
                             time_index = NULL,
                             parallel = FALSE,
                             progress = FALSE,
                             control = list()) {
  dep_orig <- dep
  dep <- as.matrix(dep)
  indep <- as.matrix(indep)
  std_method <- match.arg(std_method)
  optimizer <- match.arg(optimizer)

  if (!is.numeric(tau) || length(tau) != 1L || !is.finite(tau) || tau <= 0 || tau >= 1) {
    cli::cli_abort("{.arg tau} must be a single numeric value strictly between 0 and 1.")
  }
  validate_dep_numeric(dep, "dep")
  validate_finite_numeric(indep, "indep")
  if (ncol(dep) > 1L) {
    cli::cli_abort("{.arg dep} must be a vector or single-column matrix.")
  }
  if (nrow(dep) != nrow(indep)) {
    cli::cli_abort("The number of rows in {.arg dep} ({nrow(dep)}) must equal the number of rows in {.arg indep} ({nrow(indep)}).")
  }
  if (!is.numeric(k) || length(k) != 1L || !is.finite(k) || k < 2 || k != floor(k)) {
    cli::cli_abort("{.arg k} must be a finite integer >= 2.")
  }
  if (!(is.numeric(S) || is.logical(S)) || anyNA(S) || any(!is.finite(S)) || !all(S %in% c(0, 1))) {
    cli::cli_abort("{.arg S} must contain only {.code 0} and {.code 1} values.")
  }
  if (sum(S) == 0) {
    cli::cli_abort("{.arg S} must contain at least one {.val 1}.")
  }
  if (ncol(indep) != length(S)) {
    cli::cli_abort("The number of columns in {.arg indep} ({ncol(indep)}) must match the length of {.arg S} ({length(S)}).")
  }
  if (!is.numeric(n_starts) || length(n_starts) != 1L || !is.finite(n_starts) || n_starts < 1 || n_starts != floor(n_starts)) {
    cli::cli_abort("{.arg n_starts} must be a finite positive integer.")
  }

  nr <- nrow(dep)
  if (is.null(time_index)) {
    time_index <- extract_time_index(x = dep_orig, nr = nr)
  } else if (length(time_index) != nr) {
    cli::cli_abort("{.code length(time_index)} ({length(time_index)}) must equal {.code nrow(dep)} ({nr}).")
  }

  n_z <- 0L
  z_names <- NULL
  if (!is.null(tvtp_indep)) {
    tvtp_indep <- as.matrix(tvtp_indep)
    validate_finite_numeric(tvtp_indep, "tvtp_indep")
    if (nrow(tvtp_indep) != nr) {
      cli::cli_abort("{.code nrow(tvtp_indep)} ({nrow(tvtp_indep)}) must equal {.code nrow(dep)} ({nr}).")
    }
    n_z <- ncol(tvtp_indep)
    z_names <- colnames(tvtp_indep)
    if (is.null(z_names)) {
      z_names <- sprintf("z%d", seq_len(n_z))
      colnames(tvtp_indep) <- z_names
    }
  }

  k <- as.integer(k)
  n_starts <- as.integer(n_starts)
  nIndep <- ncol(indep)
  n_S <- as.integer(sum(S == 1))
  n_nS <- as.integer(nIndep - n_S)
  S_S <- which(S == 1)
  S_nS <- which(S == 0)

  indep_S <- indep[, S_S, drop = FALSE]
  indep_nS <- indep[, S_nS, drop = FALSE]

  # ALD has fixed tau (not an estimated shape parameter), so spec uses dist = "ALD"
  spec <- build_param_spec(
    k = k, n_S = n_S, n_nS = n_nS, dist = "ALD",
    switching_sigma = switching_sigma,
    switching_dist = FALSE,
    const_coeff = const_coeff,
    n_z = n_z,
    z_names = z_names
  )

  # Quantile-aware initialization
  obs_ok <- is.finite(dep[, 1L])
  dep_ok <- dep[obs_ok, 1L]
  OLS_nS <- if (n_nS > 0L) unname(stats::lm.fit(indep_nS[obs_ok, , drop = FALSE], dep_ok)$coefficients) else numeric(0)
  OLS_nS[is.na(OLS_nS)] <- 0
  fit_ols <- stats::lm.fit(indep_S[obs_ok, , drop = FALSE], dep_ok)
  OLS_S <- unname(fit_ols$coefficients)
  OLS_S[is.na(OLS_S)] <- 0
  resid_ols <- fit_ols$residuals
  q_off <- as.numeric(stats::quantile(resid_ols, probs = tau, names = FALSE))
  # Scale estimate matching ALD check loss
  rho_ols <- mean(ifelse(resid_ols - q_off >= 0, tau * (resid_ols - q_off), (tau - 1) * (resid_ols - q_off)))
  sig_base <- max(rho_ols, 1e-4)

  # Shift first switching coefficient across regimes around the sample tau-quantile
  x1_scale <- max(sqrt(mean(indep_S[obs_ok, 1L]^2)), 1e-8)
  sd_res <- max(stats::sd(resid_ols), 1e-4)
  offsets <- seq(-0.35, 0.35, length.out = k) * sd_res
  param0_S <- numeric(0)
  for (i in seq_len(k)) {
    b_i <- OLS_S
    b_i[1L] <- b_i[1L] + (q_off + offsets[i]) / x1_scale
    param0_S <- c(param0_S, b_i)
  }

  initial_pii <- 0.9
  if (n_z > 0L) {
    P0 <- matrix((1 - initial_pii) / (k - 1), nrow = k, ncol = k)
    diag(P0) <- initial_pii
    gamma0 <- numeric(0)
    for (j in seq_len(k)) {
      eta_j <- log(P0[1:(k - 1L), j] / P0[k, j])
      for (i in seq_len(k - 1L)) {
        g_ij <- rep(0, n_z)
        g_ij[1L] <- eta_j[i]
        gamma0 <- c(gamma0, g_ij)
      }
    }
    param0_trans <- gamma0
  } else {
    param0_P <- rep((1 - initial_pii) / (k - 1), k * (k - 1L))
    param0_P[seq(1L, k * (k - 1L), by = k)] <- initial_pii
    param0_trans <- param0_P
  }

  sigma0 <- if (switching_sigma) sig_base * seq(0.7, 1.4, length.out = k) else rep(sig_base, k)
  param0 <- c(sigma0, OLS_nS, param0_S, param0_trans)
  theta0 <- pack_free_unconstrained(param0, spec)

  eval_ald <- function(theta_free, type = c("optim", "filtering", "log_ft")) {
    type <- match.arg(type)
    raw_p <- unpack_free_unconstrained(theta_free, spec)
    Coeff <- unpack_raw_params(raw_p, k = k, n_S = n_S, n_nS = n_nS, dist = "ALD", n_z = n_z)
    Coeff$tau <- tau
    if (type == "optim") {
      if (any(!is.finite(raw_p)) || any(Coeff$sigma <= 0) ||
          (n_z == 0L && (any(Coeff$P < 0) || any(Coeff$P > 1)))) {
        return(-nr * 100)
      }
    }
    dens <- compute_log_densities(dep, indep_S, indep_nS, Coeff, k, "ALD")
    if (n_z > 0L) {
      P_arr <- tvtp_build_P_array(Coeff$tvtp_gamma, tvtp_indep, k)
      filt <- hamilton_filter_tvtp_cpp(dens$log_lik, P_arr, init_prob = init_prob)
      if (type == "optim") return(filt$ll)
      if (type == "log_ft") return(filt$log_ft)
      Coeff$P_t <- P_arr
      Coeff$P <- apply(P_arr, c(1L, 2L), mean)
      Coeff$tvtp <- tvtp_gamma_to_list(Coeff$tvtp_gamma, n_z, k, z_names)
      Coeff$tvtp_gamma <- NULL
    } else {
      filt <- hamilton_filter_cpp(dens$log_lik, Coeff$P, init_prob = init_prob)
      if (type == "optim") return(filt$ll)
      if (type == "log_ft") return(filt$log_ft)
    }

    var_vec <- regime_innovation_var(Coeff, "ALD")
    filt_mom <- mixture_moments(filt$filt_prob, dens$condMean, var_vec)
    pred_mom <- mixture_moments(filt$pred_prob, dens$condMean, var_vec)

    list(
      LL = filt$ll,
      log_ft = filt$log_ft,
      filtProb = filt$filt_prob,
      predProb = filt$pred_prob,
      condMean = filt_mom$mean,
      Coeff = Coeff,
      condStd = filt_mom$std,
      predMean = pred_mom$mean,
      predStd = pred_mom$std,
      stateMean = dens$condMean
    )
  }

  neg_ll_unc <- function(th) -eval_ald(th, type = "optim")

  starts_list <- vector("list", n_starts)
  starts_list[[1L]] <- theta0
  if (n_starts > 1L) {
    for (s_idx in 2:n_starts) {
      starts_list[[s_idx]] <- theta0 + stats::rnorm(length(theta0), mean = 0, sd = 0.25)
    }
  }

  candidates <- run_multistart(
    n_starts = n_starts,
    worker_fn = function(i) {
      tryCatch(
        run_optimizer(starts_list[[i]], neg_ll_unc, optimizer = optimizer, control = control),
        error = function(e) NULL
      )
    },
    parallel = parallel,
    progress = progress
  )

  best_opt <- NULL
  for (cand in candidates) {
    if (!is.null(cand) && is.finite(cand$value)) {
      if (is.null(best_opt) || cand$value < best_opt$value) {
        best_opt <- cand
      }
    }
  }
  if (is.null(best_opt)) {
    cli::cli_abort("MSQR optimization failed to produce a finite log-likelihood.")
  }
  if (!identical(as.integer(best_opt$convergence), 0L)) {
    cli::cli_warn(
      "MSQR optimization did not report full convergence ({.arg convergence} = {best_opt$convergence})."
    )
  }

  theta_hat <- best_opt$par
  param_hat <- unpack_free_unconstrained(theta_hat, spec)
  specOut <- eval_ald(theta_hat, type = "filtering")

  unc_ll_fn <- function(th) eval_ald(th, type = "optim")
  unc_log_ft_fn <- function(th) eval_ald(th, type = "log_ft")
  vcov_unc <- compute_unconstrained_vcov(
    theta_hat, unc_ll_fn, unc_log_ft_fn, std_method = std_method
  )
  display_fn <- function(th) unpack_display_params(th, spec)
  se_disp <- delta_method_se(vcov_unc, theta_hat, display_fn)
  Coeff_Std <- unpack_display_se(se_disp, spec)

  stateDur <- 1 / (1 - diag(specOut$Coeff$P))
  smoothProb <- if (n_z > 0L) {
    kim_smoother_tvtp_cpp(specOut$filtProb, specOut$predProb, specOut$Coeff$P_t)
  } else {
    kim_smoother_cpp(specOut$filtProb, specOut$predProb, specOut$Coeff$P)
  }

  sizeModel <- list(
    n_nS = n_nS,
    n_S = n_S,
    nr = nr,
    nIndep = nIndep,
    S_S = S_S,
    S_nS = S_nS,
    S = as.numeric(S),
    switching_sigma = switching_sigma,
    switching_dist = FALSE,
    has_tvtp = (n_z > 0L),
    n_z = n_z,
    is_qr = TRUE,
    tau = tau
  )

  fit_obj <- MS_Model(
    filtProb = specOut$filtProb,
    smoothProb = smoothProb,
    predProb = specOut$predProb,
    Coeff = specOut$Coeff,
    condMean = specOut$condMean,
    condStd = specOut$condStd,
    Coeff_Std = Coeff_Std,
    LL = specOut$LL,
    k = k,
    paramVec = param_hat,
    stateDur = stateDur,
    nParameter = spec$n_free,
    sizeModel = sizeModel,
    distrib = "ALD",
    dep = dep,
    indep = indep,
    vcov = vcov_unc,
    convergence = best_opt$convergence,
    std_method = std_method,
    optimizer = optimizer,
    init_prob = init_prob,
    tvtp_indep = tvtp_indep,
    time_index = time_index,
    call = match.call()
  )

  if (!identical(sort_regimes, FALSE)) {
    by_arg <- if (isTRUE(sort_regimes)) "sigma" else as.character(sort_regimes)
    fit_obj <- ms_order_regimes(fit_obj, by = by_arg)
  }

  fit_obj
}

#' Fit a Markov-Switching Quantile Regression Model (MSQR / Growth-at-Risk)
#'
#' Estimates a Markov-switching quantile regression model (Ye et al., 2016;
#' Liu and Luger, 2018; Caldara et al., 2021) using the Asymmetric Laplace
#' Distribution (ALD) likelihood. At a given quantile `tau`, the regime-dependent
#' linear predictor models the conditional `tau`-quantile of the response, making
#' this framework well suited for Growth-at-Risk (GaR) and tail-risk applications.
#'
#' @param formula A two-sided model formula of the form `y ~ x1 + x2`.
#' @param data A data frame containing the variables referenced in `formula`.
#' @param tau Numeric scalar or vector of quantile levels strictly in `(0, 1)`
#'   (default `0.5`). When `length(tau) == 1`, returns an [MS_Model] object; when
#'   `length(tau) > 1`, returns a named list of class `"ms_qr_list"` containing
#'   one [MS_Model] per quantile.
#' @param switching Optional specification of which predictors switch across
#'   regimes (`NULL` for all, a one-sided formula such as `~ 1`, or a `0`/`1`
#'   vector).
#' @param tvtp Optional one-sided formula specifying covariates for Time-Varying
#'   Transition Probabilities (TVTP).
#' @param k Integer number of regimes (`>= 2`).
#' @param switching_sigma Logical; should the ALD scale parameter `sigma` switch
#'   across regimes? Default `TRUE`.
#' @param const_coeff Optional named list of fixed parameter constraints.
#' @param init_prob Initial state probability specification (`"ergodic"`,
#'   `"uniform"`, `"first"`, or numeric vector of length `k`).
#' @param std_method Standard error estimator: `"hessian"`, `"opg"`, or `"sandwich"`.
#' @param optimizer Optimization algorithm: `"BFGS"` (default), `"Nelder-Mead"`,
#'   or `"nlminb"`.
#' @param n_starts Integer number of optimization starting points (default `1L`).
#' @param sort_regimes Optional regime ordering (`FALSE`, `TRUE`, `"sigma"`,
#'   `"indep_S"`, or `"duration"`).
#' @param time_index Optional vector of observation timestamps.
#' @param parallel Logical; parallelize multi-start optimization on Unix?
#' @param progress Logical; show `cli` progress bar for multi-start?
#' @param control Optional list of optimizer control parameters.
#'
#' @return An [MS_Model] object (when `length(tau) == 1`) or an S3 object of
#'   class `"ms_qr_list"` (when `length(tau) > 1`).
#' @seealso [ms_fit()], [ms_gas_fit()], [ms_endog_fit()], [ms_ddms_fit()]
#' @export
#' @examples
#' data(sp500_monthly)
#' fit_q05 <- ms_qr_fit(ret ~ 1, data = sp500_monthly[1:200, ], tau = 0.05, k = 2)
#' summary(fit_q05)
ms_qr_fit <- function(formula, data, tau = 0.5, switching = NULL, tvtp = NULL,
                      k = 2L,
                      switching_sigma = TRUE,
                      const_coeff = NULL,
                      init_prob = "ergodic",
                      std_method = c("hessian", "opg", "sandwich"),
                      optimizer = c("BFGS", "Nelder-Mead", "nlminb"),
                      n_starts = 1L,
                      sort_regimes = FALSE,
                      time_index = NULL,
                      parallel = FALSE,
                      progress = FALSE,
                      control = list()) {
  std_method <- match.arg(std_method)
  optimizer <- match.arg(optimizer)

  if (!inherits(formula, "formula") || length(formula) != 3L) {
    cli::cli_abort("{.arg formula} must be a two-sided R {.cls formula} object.")
  }
  if (!is.data.frame(data)) {
    cli::cli_abort("{.arg data} must be a {.cls data.frame}.")
  }
  if (!is.numeric(tau) || length(tau) < 1L || any(!is.finite(tau)) || any(tau <= 0 | tau >= 1)) {
    cli::cli_abort("{.arg tau} must contain numeric quantile levels strictly in (0, 1).")
  }
  if (!is.null(tvtp) && (!inherits(tvtp, "formula") || length(tvtp) != 2L)) {
    cli::cli_abort("{.arg tvtp} must be a one-sided R {.cls formula} object.")
  }

  tt <- stats::terms(formula, data = data)
  rhs_vars <- all.vars(stats::delete.response(tt))
  tt_tvtp <- if (!is.null(tvtp)) stats::terms(tvtp, data = data) else NULL
  tvtp_vars <- if (!is.null(tt_tvtp)) all.vars(tt_tvtp) else character(0)
  pred_vars <- unique(c(rhs_vars, tvtp_vars))
  keep_rows <- if (length(pred_vars) > 0L) {
    stats::complete.cases(data[, pred_vars, drop = FALSE])
  } else {
    rep(TRUE, nrow(data))
  }
  n_dropped <- sum(!keep_rows)
  if (n_dropped > 0L) {
    cli::cli_warn("Dropped {n_dropped} row{?s} with missing predictor or TVTP covariate values.")
  }
  data_clean <- data[keep_rows, , drop = FALSE]

  mf <- stats::model.frame(tt, data = data_clean, na.action = stats::na.pass)
  dep <- stats::model.response(mf)
  X <- stats::model.matrix(tt, data = mf)
  Z_tvtp <- if (!is.null(tt_tvtp)) stats::model.matrix(tt_tvtp, data = data_clean) else NULL

  if (is.null(time_index)) {
    time_index <- extract_time_index(data = data_clean, nr = nrow(data_clean))
  } else if (length(time_index) == nrow(data)) {
    time_index <- time_index[keep_rows]
  }

  if (is.null(switching)) {
    S <- rep(1L, ncol(X))
    sw_formula <- NULL
  } else if (inherits(switching, "formula")) {
    X_sw <- stats::model.matrix(switching, data = mf)
    S <- as.integer(colnames(X) %in% colnames(X_sw))
    if (sum(S) == 0L) {
      cli::cli_abort("None of the terms in {.arg switching} matched columns of {.code model.matrix(formula)}.")
    }
    sw_formula <- switching
  } else {
    S <- as.integer(switching)
    sw_formula <- NULL
  }

  fit_one <- function(tau_i) {
    fit <- ms_qr_fit_matrix(
      dep = dep,
      indep = X,
      S = S,
      tau = tau_i,
      k = k,
      switching_sigma = switching_sigma,
      const_coeff = const_coeff,
      tvtp_indep = Z_tvtp,
      init_prob = init_prob,
      std_method = std_method,
      optimizer = optimizer,
      n_starts = n_starts,
      sort_regimes = sort_regimes,
      time_index = time_index,
      parallel = parallel,
      progress = progress,
      control = control
    )
    fit@formula <- formula
    fit@switching_formula <- sw_formula
    fit@tvtp_formula <- tvtp
    fit@call <- match.call()
    fit
  }

  if (length(tau) == 1L) {
    return(fit_one(tau[1L]))
  }

  fits <- lapply(tau, fit_one)
  names(fits) <- sprintf("tau_%g", tau)
  structure(fits, tau = tau, class = "ms_qr_list")
}

#' @export
print.ms_qr_list <- function(x, ...) {
  taus <- attr(x, "tau")
  header <- cli::cli_fmt({
    cli::cli_h1("Markov-Switching Quantile Regression Collection ({.cls ms_qr_list})")
  })
  cli::cat_line(header)
  rows <- lapply(seq_along(x), function(i) {
    m <- x[[i]]
    data.frame(
      tau = taus[i],
      k = m@k,
      logLik = round(m@LL, 3),
      AIC = round(stats::AIC(m), 3),
      BIC = round(stats::BIC(m), 3),
      RCM = round(ms_rcm(m), 2),
      convergence = m@convergence,
      stringsAsFactors = FALSE
    )
  })
  df <- do.call(rbind, rows)
  print(df, row.names = FALSE)
  invisible(x)
}
