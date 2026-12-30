# Endogenous 2-Regime Markov Switching Model
# (Kim, Piger & Startz, 2008, Journal of Econometrics)

#' Fit an Endogenous 2-Regime Markov Switching Model (Matrix Interface)
#'
#' Estimates the 2-regime endogenous Markov switching regression model of
#' Kim, Piger, and Startz (2008), where the regression innovation
#' \eqn{\varepsilon_t} is correlated with the latent probit transition
#' innovation \eqn{\eta_t} (\eqn{\mathrm{Corr}(\varepsilon_t, \eta_t) = \rho}).
#' When \eqn{\rho = 0}, the model reduces identically to the standard exogenous
#' Hamilton Markov switching model.
#'
#' @param dep Numeric vector or 1-column matrix of dependent observations.
#' @param indep Numeric matrix of explanatory variables (`nr x nIndep`).
#' @param S Numeric/integer indicator vector (`1` = switching, `0` = non-switching).
#' @param switching_sigma Logical; should `sigma` switch across regimes?
#' @param switching_rho Logical; should the endogeneity correlation `rho` switch
#'   across regimes (`rho_1`, `rho_2`)? Default `FALSE` (common `rho`).
#' @param init_prob Initial state probability specification (`"ergodic"`,
#'   `"uniform"`, `"first"`, or numeric vector of length 2).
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
#' @return An S7 object of class [MS_Model] with `Coeff$rho`, `Coeff$c_thresh`,
#'   and `Coeff$P`.
#' @keywords internal
ms_endog_fit_matrix <- function(dep, indep, S,
                                switching_sigma = TRUE,
                                switching_rho = FALSE,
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

  validate_dep_numeric(dep, "dep")
  validate_finite_numeric(indep, "indep")
  if (ncol(dep) > 1L) cli::cli_abort("{.arg dep} must be a vector or single-column matrix.")
  if (nrow(dep) != nrow(indep)) cli::cli_abort("{.code nrow(dep)} must equal {.code nrow(indep)}.")
  if (!(is.numeric(S) || is.logical(S)) || anyNA(S) || any(!is.finite(S)) || !all(S %in% c(0, 1)) || sum(S) == 0) {
    cli::cli_abort("{.arg S} must be a 0/1 vector with at least one 1.")
  }
  if (ncol(indep) != length(S)) cli::cli_abort("{.code ncol(indep)} must match {.code length(S)}.")

  nr <- nrow(dep)
  if (is.null(time_index)) {
    time_index <- extract_time_index(x = dep_orig, nr = nr)
  } else if (length(time_index) != nr) {
    cli::cli_abort("{.code length(time_index)} ({length(time_index)}) must equal {.code nrow(dep)} ({nr}).")
  }

  k <- 2L
  n_starts <- as.integer(n_starts)
  nIndep <- ncol(indep)
  n_S <- as.integer(sum(S == 1))
  n_nS <- as.integer(nIndep - n_S)
  S_S <- which(S == 1)
  S_nS <- which(S == 0)
  indep_S <- indep[, S_S, drop = FALSE]
  indep_nS <- indep[, S_nS, drop = FALSE]

  obs_spec <- build_obs_spec(
    k = 2L, n_S = n_S, n_nS = n_nS, dist = "Normal",
    switching_sigma = switching_sigma, switching_dist = FALSE
  )
  n_obs <- obs_spec$n_free
  n_rho <- if (isTRUE(switching_rho)) 2L else 1L
  n_free <- n_obs + 2L + n_rho

  # Warm-start from exogenous 2-regime Normal fit
  exog_fit <- tryCatch(
    ms_fit_matrix(
      dep = dep, indep = indep, S = S, k = 2L, dist = "Normal",
      switching_sigma = switching_sigma, init_prob = init_prob,
      optimizer = "BFGS", n_starts = 1L
    ),
    error = function(e) NULL
  )

  if (!is.null(exog_fit) && is.finite(exog_fit@LL)) {
    theta_obs0 <- pack_free_unconstrained(exog_fit@paramVec, obs_spec)
    p11 <- min(max(exog_fit@Coeff$P[1L, 1L], 1e-4), 1 - 1e-4)
    p12 <- min(max(exog_fit@Coeff$P[1L, 2L], 1e-4), 1 - 1e-4)
    c0 <- c(stats::qnorm(p11), stats::qnorm(p12))
  } else {
    obs_ok <- is.finite(dep[, 1L])
    dep_ok <- dep[obs_ok, 1L]
    sd_dep <- max(stats::sd(dep_ok), 1e-4)
    ols_nS <- if (n_nS > 0L) unname(stats::lm.fit(indep_nS[obs_ok, , drop = FALSE], dep_ok)$coefficients) else numeric(0)
    ols_nS[is.na(ols_nS)] <- 0
    ols_S <- unname(stats::lm.fit(indep_S[obs_ok, , drop = FALSE], dep_ok)$coefficients)
    ols_S[is.na(ols_S)] <- 0
    sig0 <- if (switching_sigma) sd_dep * c(1.2, 0.8) else c(sd_dep, sd_dep)
    raw0 <- c(sig0, ols_nS, ols_S, ols_S / 2, 0.9, 0.1)
    theta_obs0 <- pack_free_unconstrained(raw0, obs_spec)
    c0 <- c(stats::qnorm(0.9), stats::qnorm(0.1))
  }

  rho_unc0 <- rep(0, n_rho)
  theta0 <- c(theta_obs0, c0, rho_unc0)

  unpack_endog <- function(th) {
    th_obs <- th[seq_len(n_obs)]
    Coeff <- unpack_obs_coeff(th_obs, obs_spec)
    c_th <- pmin(pmax(th[(n_obs + 1L):(n_obs + 2L)], -6), 6)
    rho_u <- th[(n_obs + 3L):(n_obs + 2L + n_rho)]
    rho_v <- 0.995 * tanh(pmin(pmax(rho_u, -8), 8))
    rho_full <- if (isTRUE(switching_rho)) rho_v else rep(rho_v[1L], 2L)
    p11 <- stats::pnorm(c_th[1L])
    p12 <- stats::pnorm(c_th[2L])
    Coeff$P <- matrix(c(p11, 1 - p11, p12, 1 - p12), nrow = 2L, ncol = 2L)
    Coeff$c_thresh <- c_th
    Coeff$rho <- if (isTRUE(switching_rho)) rho_v else rho_v[1L]
    list(Coeff = Coeff, c_thresh = c_th, rho_full = rho_full)
  }

  eval_endog <- function(th, type = c("optim", "filtering", "log_ft")) {
    type <- match.arg(type)
    if (any(!is.finite(th))) {
      return(if (type == "optim") -nr * 100 else NULL)
    }
    u <- unpack_endog(th)
    Coeff <- u$Coeff
    nS_part <- if (n_nS > 0L) as.numeric(indep_nS %*% Coeff$indep_nS) else rep(0, nr)
    condMean <- indep_S %*% Coeff$indep_S + nS_part

    filt <- hamilton_filter_endog_cpp(
      dep = as.numeric(dep),
      cond_mean = condMean,
      sigma = as.numeric(Coeff$sigma),
      c_thresh = u$c_thresh,
      rho = u$rho_full,
      init_prob = init_prob
    )
    if (type == "optim") return(filt$ll)
    if (type == "log_ft") return(filt$log_ft)

    var_vec <- as.numeric(Coeff$sigma)^2
    filt_mom <- mixture_moments(filt$filt_prob, condMean, var_vec)
    pred_mom <- mixture_moments(filt$pred_prob, condMean, var_vec)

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
      stateMean = condMean
    )
  }

  neg_ll_unc <- function(th) -eval_endog(th, type = "optim")

  starts_list <- vector("list", n_starts)
  starts_list[[1L]] <- theta0
  if (n_starts > 1L) {
    for (s_idx in 2:n_starts) {
      st <- theta0 + stats::rnorm(n_free, mean = 0, sd = 0.25)
      # Explore both positive and negative rho starts
      st[(n_obs + 3L):n_free] <- stats::runif(n_rho, -0.6, 0.6)
      starts_list[[s_idx]] <- st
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
      if (is.null(best_opt) || cand$value < best_opt$value) best_opt <- cand
    }
  }
  if (is.null(best_opt)) {
    cli::cli_abort("Endogenous MS optimization failed to produce a finite log-likelihood.")
  }
  if (!identical(as.integer(best_opt$convergence), 0L)) {
    cli::cli_warn(
      "Endogenous MS optimization did not report full convergence ({.arg convergence} = {best_opt$convergence})."
    )
  }

  theta_hat <- best_opt$par
  specOut <- eval_endog(theta_hat, type = "filtering")

  unc_ll_fn <- function(th) eval_endog(th, type = "optim")
  unc_log_ft_fn <- function(th) eval_endog(th, type = "log_ft")
  vcov_unc <- compute_unconstrained_vcov(
    theta_hat, unc_ll_fn, unc_log_ft_fn, std_method = std_method
  )

  display_fn <- function(th) {
    th_obs <- th[seq_len(n_obs)]
    obs_disp <- unpack_display_params(th_obs, obs_spec)
    obs_only <- obs_disp[seq_len(length(obs_disp) - 4L)]
    u <- unpack_endog(th)
    c(obs_only, as.numeric(u$Coeff$P), u$c_thresh, as.numeric(u$Coeff$rho))
  }
  se_disp <- delta_method_se(vcov_unc, theta_hat, display_fn)
  n_obs_disp <- length(display_fn(theta_hat)) - (4L + 2L + n_rho)
  P_se_vec <- se_disp[(n_obs_disp + 1L):(n_obs_disp + 4L)]
  obs_se <- unpack_display_se(c(se_disp[seq_len(n_obs_disp)], P_se_vec), obs_spec)
  obs_se$c_thresh <- se_disp[(n_obs_disp + 5L):(n_obs_disp + 6L)]
  obs_se$rho <- se_disp[(n_obs_disp + 7L):(n_obs_disp + 6L + n_rho)]

  stateDur <- 1 / (1 - diag(specOut$Coeff$P))
  smoothProb <- kim_smoother_cpp(specOut$filtProb, specOut$predProb, specOut$Coeff$P)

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
    switching_rho = isTRUE(switching_rho),
    has_tvtp = FALSE,
    n_z = 0L,
    is_endogenous = TRUE
  )

  fit_obj <- MS_Model(
    filtProb = specOut$filtProb,
    smoothProb = smoothProb,
    predProb = specOut$predProb,
    Coeff = specOut$Coeff,
    condMean = specOut$condMean,
    condStd = specOut$condStd,
    Coeff_Std = obs_se,
    LL = specOut$LL,
    k = 2L,
    paramVec = theta_hat,
    stateDur = stateDur,
    nParameter = n_free,
    sizeModel = sizeModel,
    distrib = "Normal",
    dep = dep,
    indep = indep,
    vcov = vcov_unc,
    convergence = best_opt$convergence,
    std_method = std_method,
    optimizer = optimizer,
    init_prob = init_prob,
    time_index = time_index,
    call = match.call()
  )

  if (!identical(sort_regimes, FALSE)) {
    by_arg <- if (isTRUE(sort_regimes)) "sigma" else as.character(sort_regimes)
    fit_obj <- ms_order_regimes(fit_obj, by = by_arg)
  }

  fit_obj
}

#' Fit an Endogenous 2-Regime Markov Switching Model (Kim, Piger & Startz, 2008)
#'
#' Estimates a 2-regime endogenous Markov switching regression model where the
#' state transition innovation \eqn{\eta_t} is correlated with the regression
#' error \eqn{\varepsilon_t} (\eqn{\mathrm{Corr}(\varepsilon_t, \eta_t) = \rho}).
#' Testing \eqn{H_0: \rho = 0} directly tests the standard exogenous regime
#' switching assumption.
#'
#' @param formula A two-sided model formula of the form `y ~ x1 + x2`.
#' @param data A data frame containing the variables referenced in `formula`.
#' @param switching Optional specification of which predictors switch across
#'   regimes (`NULL` for all, a one-sided formula such as `~ 1`, or a `0`/`1`
#'   vector).
#' @param switching_sigma Logical; should `sigma` switch across regimes?
#' @param switching_rho Logical; should `rho` switch across regimes? Default
#'   `FALSE` (common `rho` across both states).
#' @param init_prob Initial state probability specification (`"ergodic"`,
#'   `"uniform"`, `"first"`, or numeric vector of length 2).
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
#' @return An S7 object of class [MS_Model] with `Coeff$rho`, `Coeff$c_thresh`,
#'   and `Coeff_Std$rho`.
#' @seealso [ms_fit()], [ms_simulate_endog()], [ms_qr_fit()], [ms_gas_fit()], [ms_ddms_fit()]
#' @export
#' @examples
#' data(sp500_monthly)
#' fit_endog <- ms_endog_fit(ret ~ 1, data = sp500_monthly[1:200, ])
#' summary(fit_endog)
ms_endog_fit <- function(formula, data, switching = NULL,
                         switching_sigma = TRUE,
                         switching_rho = FALSE,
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

  tt <- stats::terms(formula, data = data)
  rhs_vars <- all.vars(stats::delete.response(tt))
  keep_rows <- if (length(rhs_vars) > 0L) {
    stats::complete.cases(data[, rhs_vars, drop = FALSE])
  } else {
    rep(TRUE, nrow(data))
  }
  if (any(!keep_rows)) {
    cli::cli_warn("Dropped {sum(!keep_rows)} row{?s} with missing predictor values.")
  }
  data_clean <- data[keep_rows, , drop = FALSE]
  mf <- stats::model.frame(tt, data = data_clean, na.action = stats::na.pass)
  dep <- stats::model.response(mf)
  X <- stats::model.matrix(tt, data = mf)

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

  fit <- ms_endog_fit_matrix(
    dep = dep, indep = X, S = S,
    switching_sigma = switching_sigma, switching_rho = switching_rho,
    init_prob = init_prob, std_method = std_method, optimizer = optimizer,
    n_starts = n_starts, sort_regimes = sort_regimes, time_index = time_index,
    parallel = parallel, progress = progress, control = control
  )
  fit@formula <- formula
  fit@switching_formula <- sw_formula
  fit@call <- match.call()
  fit
}

#' Simulate an Endogenous 2-Regime Markov Switching Process
#'
#' Generates synthetic data from the Kim, Piger, and Startz (2008) 2-regime
#' endogenous Markov switching model with correlated observation and transition
#' innovations.
#'
#' @param nr Positive integer number of observations.
#' @param mu Numeric vector of length 2 giving regime means `(mu_1, mu_2)`.
#' @param sigma Numeric vector of length 2 giving regime standard deviations.
#' @param P `2 x 2` column-stochastic unconditional transition probability matrix.
#' @param rho Numeric scalar (or length-2 vector) correlation in `(-1, 1)` between
#'   the observation innovation and the latent probit transition innovation.
#'
#' @return An S7 object of class [MS_Simul].
#' @seealso [ms_endog_fit()], [ms_simulate()]
#' @export
#' @examples
#' set.seed(123)
#' P <- matrix(c(0.95, 0.05, 0.10, 0.90), nrow = 2)
#' sim <- ms_simulate_endog(300, mu = c(1, -1), sigma = c(0.5, 1.2), P = P, rho = -0.6)
#' print(sim)
ms_simulate_endog <- function(nr, mu = c(1, -1), sigma = c(0.5, 1.0),
                              P = matrix(c(0.95, 0.05, 0.10, 0.90), nrow = 2L),
                              rho = -0.5) {
  nr <- as.integer(nr)
  if (length(mu) != 2L || length(sigma) != 2L || any(sigma <= 0)) {
    cli::cli_abort("{.arg mu} and {.arg sigma} must have length 2 with positive {.arg sigma}.")
  }
  if (!is.matrix(P) || !identical(dim(P), c(2L, 2L))) {
    cli::cli_abort("{.arg P} must be a 2 x 2 transition matrix.")
  }
  if (length(rho) == 1L) rho <- rep(rho, 2L)
  if (length(rho) != 2L || any(abs(rho) >= 1)) {
    cli::cli_abort("{.arg rho} must be in (-1, 1) of length 1 or 2.")
  }

  c_th <- c(stats::qnorm(P[1L, 1L]), stats::qnorm(P[1L, 2L]))
  pi0 <- ergodic_probs(P)
  s_prev <- if (stats::runif(1L) < pi0[1L]) 1L else 2L

  dep <- numeric(nr)
  states <- matrix(0, nrow = nr, ncol = 2L)

  for (t in seq_len(nr)) {
    eta <- stats::rnorm(1L)
    s_cur <- if (eta < c_th[s_prev]) 1L else 2L
    r_i <- rho[s_cur]
    eps <- r_i * eta + sqrt(1 - r_i^2) * stats::rnorm(1L)
    dep[t] <- mu[s_cur] + sigma[s_cur] * eps
    states[t, s_cur] <- 1
    s_prev <- s_cur
  }

  coeff <- list(
    P = P, S = 1,
    nS_param = matrix(numeric(0), nrow = 0L, ncol = 1L),
    S_param = matrix(mu, nrow = 1L, ncol = 2L),
    sigma = matrix(sigma, nrow = 1L, ncol = 2L),
    rho = rho, c_thresh = c_th
  )

  MS_Simul(
    nr = nr,
    dep = matrix(dep, nrow = nr, ncol = 1L),
    indep = matrix(1, nrow = nr, ncol = 1L),
    Coeff = coeff,
    S = 1,
    trueStates = states,
    k = 2L,
    distrib = "Normal"
  )
}
