# Score-Driven (GAS) Time-Varying Transition Probabilities Markov Switching Model
# (Bazzi, Blasques, Koopman & Lucas, 2017, Journal of Time Series Analysis)

# Helper: build observation-part parameter spec (without transition matrix)
build_obs_spec <- function(k, n_S, n_nS, dist, switching_sigma = TRUE,
                           switching_dist = TRUE, const_coeff = NULL) {
  # Fix all columns of P to uniform dummy so build_param_spec only tracks obs params
  P_dummy <- matrix(1 / k, nrow = k, ncol = k)
  cc <- if (is.null(const_coeff)) list() else const_coeff
  cc$P <- P_dummy
  build_param_spec(
    k = k, n_S = n_S, n_nS = n_nS, dist = dist,
    switching_sigma = switching_sigma,
    switching_dist = switching_dist,
    const_coeff = cc,
    n_z = 0L
  )
}

# Helper: unpack observation-only parameters from obs_spec
unpack_obs_coeff <- function(theta_obs, obs_spec) {
  raw_p <- unpack_free_unconstrained(theta_obs, obs_spec)
  unpack_raw_params(raw_p, k = obs_spec$k, n_S = obs_spec$n_S,
                    n_nS = obs_spec$n_nS, dist = obs_spec$dist, n_z = 0L)
}

#' Fit a Score-Driven (GAS) Markov Switching Model (Matrix Interface)
#'
#' Estimates a univariate Markov switching regression model whose transition
#' probabilities evolve endogenously according to a Generalized Autoregressive
#' Score (GAS) recursion driven by the score of the predictive log-likelihood
#' (Bazzi, Blasques, Koopman, and Lucas, 2017).
#'
#' @param dep Numeric vector or 1-column matrix of dependent observations.
#' @param indep Numeric matrix of explanatory variables (`nr x nIndep`).
#' @param S Numeric/integer indicator vector (`1` = switching, `0` = non-switching).
#' @param k Integer number of regimes (`>= 2`).
#' @param dist Error distribution: `"Normal"`, `"t"`, `"GED"`, `"sNormal"`,
#'   `"st"`, or `"sGED"`.
#' @param switching_sigma Logical; should `sigma` switch across regimes?
#' @param switching_dist Logical; should tail/skewness parameters switch?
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
#' @return An S7 object of class [MS_Model] with `Coeff$gas` (`omega`, `A`, `B`,
#'   `f_t`) and `Coeff$P_t` (`k x k x nr` array of time-varying transition matrices).
#' @keywords internal
ms_gas_fit_matrix <- function(dep, indep, S, k = 2L,
                              dist = c("Normal", "t", "GED", "sNormal", "st", "sGED"),
                              switching_sigma = TRUE,
                              switching_dist = TRUE,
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
  dist <- match.arg(dist)
  std_method <- match.arg(std_method)
  optimizer <- match.arg(optimizer)

  validate_dep_numeric(dep, "dep")
  validate_finite_numeric(indep, "indep")
  if (ncol(dep) > 1L) cli::cli_abort("{.arg dep} must be a vector or single-column matrix.")
  if (nrow(dep) != nrow(indep)) cli::cli_abort("{.code nrow(dep)} must equal {.code nrow(indep)}.")
  if (!is.numeric(k) || length(k) != 1L || !is.finite(k) || k < 2 || k != floor(k)) {
    cli::cli_abort("{.arg k} must be a finite integer >= 2.")
  }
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

  k <- as.integer(k)
  n_starts <- as.integer(n_starts)
  nIndep <- ncol(indep)
  n_S <- as.integer(sum(S == 1))
  n_nS <- as.integer(nIndep - n_S)
  S_S <- which(S == 1)
  S_nS <- which(S == 0)
  indep_S <- indep[, S_S, drop = FALSE]
  indep_nS <- indep[, S_nS, drop = FALSE]
  d <- k * (k - 1L)

  obs_spec <- build_obs_spec(
    k = k, n_S = n_S, n_nS = n_nS, dist = dist,
    switching_sigma = switching_sigma, switching_dist = switching_dist
  )
  n_obs <- obs_spec$n_free
  n_free <- n_obs + 3L * d

  # Warm-start observation parameters and unconditional logits from a static MS fit
  static_fit <- tryCatch(
    ms_fit_matrix(
      dep = dep, indep = indep, S = S, k = k, dist = dist,
      switching_sigma = switching_sigma, switching_dist = switching_dist,
      init_prob = init_prob, optimizer = "BFGS", n_starts = 1L
    ),
    error = function(e) NULL
  )

  if (!is.null(static_fit) && is.finite(static_fit@LL)) {
    # Extract obs unconstrained params from static_fit
    raw_s <- static_fit@paramVec
    theta_obs0 <- pack_free_unconstrained(raw_s, obs_spec)
    P0 <- pmin(pmax(static_fit@Coeff$P, 1e-4), 1 - 1e-4)
    P0 <- sweep(P0, 2L, colSums(P0), "/")
    f_uncond0 <- numeric(d)
    pos <- 1L
    for (j in seq_len(k)) {
      f_uncond0[pos:(pos + k - 2L)] <- log(P0[1:(k - 1L), j] / P0[k, j])
      pos <- pos + k - 1L
    }
  } else {
    obs_ok <- is.finite(dep[, 1L])
    dep_ok <- dep[obs_ok, 1L]
    sd_dep <- max(stats::sd(dep_ok), 1e-4)
    ols_nS <- if (n_nS > 0L) unname(stats::lm.fit(indep_nS[obs_ok, , drop = FALSE], dep_ok)$coefficients) else numeric(0)
    ols_nS[is.na(ols_nS)] <- 0
    ols_S <- unname(stats::lm.fit(indep_S[obs_ok, , drop = FALSE], dep_ok)$coefficients)
    ols_S[is.na(ols_S)] <- 0
    p0_S <- unlist(lapply(seq_len(k), function(i) ols_S / i))
    sig0 <- if (switching_sigma) sd_dep * seq(1.2, 0.8, length.out = k) else rep(sd_dep, k)
    bdist <- base_sym_dist(dist)
    dp0 <- if (bdist == "t") rep(10, k) else if (bdist == "GED") rep(0.5, k) else numeric(0)
    sk0 <- if (is_skew_dist(dist)) rep(1, k) else numeric(0)
    P0 <- matrix(0.1 / (k - 1), nrow = k, ncol = k); diag(P0) <- 0.9
    raw0 <- c(sig0, ols_nS, p0_S, dp0, sk0, as.numeric(P0[1:(k - 1L), ]))
    theta_obs0 <- pack_free_unconstrained(raw0, obs_spec)
    f_uncond0 <- numeric(d)
    pos <- 1L
    for (j in seq_len(k)) {
      f_uncond0[pos:(pos + k - 2L)] <- log(P0[1:(k - 1L), j] / P0[k, j])
      pos <- pos + k - 1L
    }
  }

  # Initialize GAS parameters: B ~ 0.5 (atanh(0.5/0.995)), A ~ 0.05, omega = f_uncond0 * (1 - B)
  B0 <- rep(0.5, d)
  b_unc0 <- atanh(B0 / 0.995)
  A0 <- rep(0.05, d)
  omega0 <- f_uncond0 * (1 - B0)
  theta0 <- c(theta_obs0, omega0, A0, b_unc0)

  unpack_gas_all <- function(th) {
    th_obs <- th[seq_len(n_obs)]
    Coeff <- unpack_obs_coeff(th_obs, obs_spec)
    omega <- th[(n_obs + 1L):(n_obs + d)]
    A <- th[(n_obs + d + 1L):(n_obs + 2L * d)]
    B <- 0.995 * tanh(pmin(pmax(th[(n_obs + 2L * d + 1L):(n_obs + 3L * d)], -10), 10))
    list(Coeff = Coeff, omega = omega, A = A, B = B)
  }

  eval_gas <- function(th, type = c("optim", "filtering", "log_ft")) {
    type <- match.arg(type)
    if (any(!is.finite(th))) {
      return(if (type == "optim") -nr * 100 else NULL)
    }
    u <- unpack_gas_all(th)
    Coeff <- u$Coeff
    dens <- compute_log_densities(dep, indep_S, indep_nS, Coeff, k, dist)
    filt <- hamilton_filter_gas_cpp(dens$log_lik, u$omega, u$A, u$B, init_prob = init_prob)
    if (type == "optim") return(filt$ll)
    if (type == "log_ft") return(filt$log_ft)

    Coeff$P_t <- filt$P_arr
    Coeff$P <- apply(filt$P_arr, c(1L, 2L), mean)
    gas_names <- character(d)
    pos <- 1L
    for (j in seq_len(k)) {
      for (i in seq_len(k - 1L)) {
        gas_names[pos] <- sprintf("R%d->R%d", j, i)
        pos <- pos + 1L
      }
    }
    names(u$omega) <- gas_names
    names(u$A) <- gas_names
    names(u$B) <- gas_names
    colnames(filt$f_mat) <- gas_names
    Coeff$gas <- list(omega = u$omega, A = u$A, B = u$B, f_t = filt$f_mat)

    var_vec <- regime_innovation_var(Coeff, dist)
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

  neg_ll_unc <- function(th) -eval_gas(th, type = "optim")

  starts_list <- vector("list", n_starts)
  starts_list[[1L]] <- theta0
  if (n_starts > 1L) {
    for (s_idx in 2:n_starts) {
      starts_list[[s_idx]] <- theta0 + stats::rnorm(n_free, mean = 0, sd = 0.2)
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
    cli::cli_abort("GAS-TVTP optimization failed to produce a finite log-likelihood.")
  }
  if (!identical(as.integer(best_opt$convergence), 0L)) {
    cli::cli_warn(
      "GAS-TVTP optimization did not report full convergence ({.arg convergence} = {best_opt$convergence})."
    )
  }

  theta_hat <- best_opt$par
  specOut <- eval_gas(theta_hat, type = "filtering")

  # Delta-method standard errors for obs + GAS (omega, A, B)
  unc_ll_fn <- function(th) eval_gas(th, type = "optim")
  unc_log_ft_fn <- function(th) eval_gas(th, type = "log_ft")
  vcov_unc <- compute_unconstrained_vcov(
    theta_hat, unc_ll_fn, unc_log_ft_fn, std_method = std_method
  )

  display_fn <- function(th) {
    th_obs <- th[seq_len(n_obs)]
    obs_disp <- unpack_display_params(th_obs, obs_spec)
    # Strip the dummy k*k P entries at the end of obs_disp
    obs_only <- obs_disp[seq_len(length(obs_disp) - k * k)]
    u <- unpack_gas_all(th)
    c(obs_only, u$omega, u$A, u$B)
  }
  se_disp <- delta_method_se(vcov_unc, theta_hat, display_fn)
  n_obs_disp <- length(display_fn(theta_hat)) - 3L * d
  # Unpack observation SEs by appending k*k zeros for dummy P
  obs_se <- unpack_display_se(c(se_disp[seq_len(n_obs_disp)], rep(NA_real_, k * k)), obs_spec)
  gas_se <- se_disp[(n_obs_disp + 1L):length(se_disp)]
  gas_names <- names(specOut$Coeff$gas$omega)
  obs_se$gas <- list(
    omega = stats::setNames(gas_se[seq_len(d)], gas_names),
    A = stats::setNames(gas_se[(d + 1L):(2L * d)], gas_names),
    B = stats::setNames(gas_se[(2L * d + 1L):(3L * d)], gas_names)
  )

  stateDur <- 1 / (1 - diag(specOut$Coeff$P))
  smoothProb <- kim_smoother_tvtp_cpp(specOut$filtProb, specOut$predProb, specOut$Coeff$P_t)

  sizeModel <- list(
    n_nS = n_nS,
    n_S = n_S,
    nr = nr,
    nIndep = nIndep,
    S_S = S_S,
    S_nS = S_nS,
    S = as.numeric(S),
    switching_sigma = switching_sigma,
    switching_dist = switching_dist,
    has_tvtp = TRUE,
    has_gas = TRUE,
    n_z = 0L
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
    k = k,
    paramVec = theta_hat,
    stateDur = stateDur,
    nParameter = n_free,
    sizeModel = sizeModel,
    distrib = dist,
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

#' Fit a Score-Driven (GAS) Time-Varying Transition Probabilities Model
#'
#' Estimates a Markov switching regression model with score-driven (Generalized
#' Autoregressive Score, GAS) time-varying transition probabilities following
#' Bazzi, Blasques, Koopman, and Lucas (2017). Unlike exogenous TVTP models
#' (Filardo, 1994), transition logits update endogenously at each period using
#' the exact score of the predictive log-likelihood:
#' \deqn{f_{ij,t+1} = \omega_{ij} + A_{ij} \nabla_{ij,t} + B_{ij} f_{ij,t},}
#' requiring no external transition covariates.
#'
#' @param formula A two-sided model formula of the form `y ~ x1 + x2`.
#' @param data A data frame containing the variables referenced in `formula`.
#' @param switching Optional specification of which predictors switch across
#'   regimes (`NULL` for all, a one-sided formula such as `~ 1`, or a `0`/`1`
#'   vector).
#' @param k Integer number of regimes (`>= 2`).
#' @param dist Error distribution: `"Normal"`, `"t"`, `"GED"`, `"sNormal"`,
#'   `"st"`, or `"sGED"`.
#' @param switching_sigma Logical; should `sigma` switch across regimes?
#' @param switching_dist Logical; should tail/skewness parameters switch?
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
#' @return An S7 object of class [MS_Model] with time-varying transition
#'   probabilities in `fit@Coeff$P_t` and GAS parameters (`omega`, `A`, `B`,
#'   `f_t`) in `fit@Coeff$gas`.
#' @seealso [ms_fit()], [ms_qr_fit()], [ms_endog_fit()], [ms_ddms_fit()]
#' @export
#' @examples
#' data(sp500_monthly)
#' fit_gas <- ms_gas_fit(ret ~ 1, data = sp500_monthly[1:200, ], k = 2)
#' summary(fit_gas)
ms_gas_fit <- function(formula, data, switching = NULL, k = 2L,
                       dist = c("Normal", "t", "GED", "sNormal", "st", "sGED"),
                       switching_sigma = TRUE,
                       switching_dist = TRUE,
                       init_prob = "ergodic",
                       std_method = c("hessian", "opg", "sandwich"),
                       optimizer = c("BFGS", "Nelder-Mead", "nlminb"),
                       n_starts = 1L,
                       sort_regimes = FALSE,
                       time_index = NULL,
                       parallel = FALSE,
                       progress = FALSE,
                       control = list()) {
  dist <- match.arg(dist)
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

  fit <- ms_gas_fit_matrix(
    dep = dep, indep = X, S = S, k = k, dist = dist,
    switching_sigma = switching_sigma, switching_dist = switching_dist,
    init_prob = init_prob, std_method = std_method, optimizer = optimizer,
    n_starts = n_starts, sort_regimes = sort_regimes, time_index = time_index,
    parallel = parallel, progress = progress, control = control
  )
  fit@formula <- formula
  fit@switching_formula <- sw_formula
  fit@call <- match.call()
  fit
}
