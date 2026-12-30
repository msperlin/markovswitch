# Duration-Dependent Markov Switching (DDMS) Model
# (Durland & McCurdy, 1994, Journal of Business & Economic Statistics)

# Compute exact stationary distribution of the expanded (S_t, D_t) Markov chain
# of dimension M = k * D_max via fast power iteration / exact linear system.
ddms_ergodic_init <- function(p_stay, exit_w) {
  D_max <- nrow(p_stay)
  k <- ncol(p_stay)
  M <- k * D_max

  # Compute unconditional expected duration E[D_j] and survival S_j(d) = P(D_j >= d)
  surv <- matrix(1, nrow = D_max, ncol = k)
  exp_dur <- numeric(k)
  for (j in seq_len(k)) {
    if (D_max > 1L) {
      for (d in 2:D_max) {
        surv[d, j] <- surv[d - 1L, j] * p_stay[d - 1L, j]
      }
    }
    tail_prob <- max(1 - p_stay[D_max, j], 1e-8)
    # Weights for stationary distribution within regime j:
    # d = 1..D_max-1 have weight surv[d, j]; d = D_max has weight surv[D_max, j] / (1 - p_stay[D_max, j])
    if (D_max > 1L) {
      exp_dur[j] <- sum(surv[seq_len(D_max - 1L), j]) + surv[D_max, j] / tail_prob
    } else {
      exp_dur[j] <- 1 / tail_prob
    }
  }

  # Stationary entry rates into each regime satisfy pi_enter = exit_w %*% pi_enter
  pi_enter <- ergodic_probs(exit_w)
  pi_exp <- numeric(M)
  for (j in seq_len(k)) {
    tail_prob <- max(1 - p_stay[D_max, j], 1e-8)
    w_j <- surv[, j]
    w_j[D_max] <- surv[D_max, j] / tail_prob
    idx <- ((j - 1L) * D_max + 1L):(j * D_max)
    pi_exp[idx] <- pi_enter[j] * w_j
  }
  s <- sum(pi_exp)
  if (!is.finite(s) || s <= 0) {
    return(list(init_exp = rep(1 / M, M), exp_dur = exp_dur))
  }
  list(init_exp = pmax(pi_exp / s, 1e-15), exp_dur = exp_dur)
}

# Build D_max x k matrix of staying probabilities p_jj(d) = plogis(gamma0[j] + gamma1[j] * d)
ddms_build_pstay <- function(gamma0, gamma1, max_dur) {
  k <- length(gamma0)
  d_seq <- seq_len(max_dur)
  p_stay <- matrix(0, nrow = max_dur, ncol = k)
  for (j in seq_len(k)) {
    eta <- pmin(pmax(gamma0[j] + gamma1[j] * d_seq, -15), 15)
    p_stay[, j] <- stats::plogis(eta)
  }
  p_stay
}

# Build k x k exit destination weights matrix from unconstrained logits (for k > 2)
ddms_build_exit_w <- function(alpha_vec, k) {
  exit_w <- matrix(0, nrow = k, ncol = k)
  if (k == 2L) {
    exit_w[2L, 1L] <- 1
    exit_w[1L, 2L] <- 1
    return(exit_w)
  }
  pos <- 1L
  for (j in seq_len(k)) {
    targets <- setdiff(seq_len(k), j)
    n_free_j <- k - 2L
    a_j <- if (n_free_j > 0L) {
      v <- pmin(pmax(alpha_vec[pos:(pos + n_free_j - 1L)], -15), 15)
      pos <- pos + n_free_j
      c(v, 0)
    } else {
      0
    }
    ex <- exp(a_j - max(a_j))
    exit_w[targets, j] <- ex / sum(ex)
  }
  exit_w
}

#' Fit a Duration-Dependent Markov Switching Model (Matrix Interface)
#'
#' Estimates a Duration-Dependent Markov Switching (DDMS) regression model
#' (Durland and McCurdy, 1994) by exact maximum likelihood over the expanded
#' state-duration chain \eqn{(S_t, D_t) \in \{1,\dots,k\} \times \{1,\dots,D_{\max}\}}.
#' The staying probability in regime \eqn{j} at duration \eqn{d} follows a
#' logistic hazard specification:
#' \deqn{p_{jj}(d) = \Pr(S_t = j \mid S_{t-1} = j, D_{t-1} = d) = \frac{1}{1 + \exp(-(\gamma_{0,j} + \gamma_{1,j} d))}.}
#' Negative \eqn{\gamma_{1,j}} indicates positive duration dependence (regimes
#' become more likely to end as they age); \eqn{\gamma_{1,j} = 0} reduces
#' identically to standard homogeneous Markov switching.
#'
#' @param dep Numeric vector or 1-column matrix of dependent observations.
#' @param indep Numeric matrix of explanatory variables (`nr x nIndep`).
#' @param S Numeric/integer indicator vector (`1` = switching, `0` = non-switching).
#' @param k Integer number of regimes (`>= 2`).
#' @param max_dur Positive integer maximum tracked duration \eqn{D_{\max}}
#'   (default `20L`). Durations above `max_dur` share the staying probability
#'   at `max_dur`.
#' @param dist Error distribution: `"Normal"`, `"t"`, `"GED"`, `"sNormal"`,
#'   `"st"`, or `"sGED"`.
#' @param switching_sigma Logical; should `sigma` switch across regimes?
#' @param switching_dist Logical; should tail/skewness parameters switch?
#' @param init_prob Initial state probability specification (`"ergodic"`,
#'   `"uniform"`, or `"first"`).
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
#' @return An S7 object of class [MS_Model] with `Coeff$ddms` (`gamma0`,
#'   `gamma1`, `p_stay`, `hazard`, `exit_w`).
#' @keywords internal
ms_ddms_fit_matrix <- function(dep, indep, S, k = 2L, max_dur = 20L,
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
  if (!is.numeric(max_dur) || length(max_dur) != 1L || !is.finite(max_dur) || max_dur < 2 || max_dur != floor(max_dur)) {
    cli::cli_abort("{.arg max_dur} must be a finite integer >= 2.")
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
  max_dur <- as.integer(max_dur)
  n_starts <- as.integer(n_starts)
  nIndep <- ncol(indep)
  n_S <- as.integer(sum(S == 1))
  n_nS <- as.integer(nIndep - n_S)
  S_S <- which(S == 1)
  S_nS <- which(S == 0)
  indep_S <- indep[, S_S, drop = FALSE]
  indep_nS <- indep[, S_nS, drop = FALSE]

  obs_spec <- build_obs_spec(
    k = k, n_S = n_S, n_nS = n_nS, dist = dist,
    switching_sigma = switching_sigma, switching_dist = switching_dist
  )
  n_obs <- obs_spec$n_free
  n_alpha <- k * max(k - 2L, 0L)
  n_free <- n_obs + 2L * k + n_alpha

  # Warm-start from homogeneous MS fit (gamma1 = 0)
  static_fit <- tryCatch(
    ms_fit_matrix(
      dep = dep, indep = indep, S = S, k = k, dist = dist,
      switching_sigma = switching_sigma, switching_dist = switching_dist,
      init_prob = if (is.character(init_prob)) init_prob else "ergodic",
      optimizer = "BFGS", n_starts = 1L
    ),
    error = function(e) NULL
  )

  if (!is.null(static_fit) && is.finite(static_fit@LL)) {
    theta_obs0 <- pack_free_unconstrained(static_fit@paramVec, obs_spec)
    p_diag <- pmin(pmax(diag(static_fit@Coeff$P), 1e-3), 1 - 1e-3)
    gamma0_init <- stats::qlogis(p_diag)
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
    gamma0_init <- rep(stats::qlogis(0.9), k)
  }

  gamma1_init <- rep(0, k)
  alpha_init <- rep(0, n_alpha)
  theta0 <- c(theta_obs0, gamma0_init, gamma1_init, alpha_init)

  unpack_ddms <- function(th) {
    th_obs <- th[seq_len(n_obs)]
    Coeff <- unpack_obs_coeff(th_obs, obs_spec)
    g0 <- th[(n_obs + 1L):(n_obs + k)]
    g1 <- th[(n_obs + k + 1L):(n_obs + 2L * k)]
    al <- if (n_alpha > 0L) th[(n_obs + 2L * k + 1L):n_free] else numeric(0)
    p_stay <- ddms_build_pstay(g0, g1, max_dur)
    exit_w <- ddms_build_exit_w(al, k)
    list(Coeff = Coeff, gamma0 = g0, gamma1 = g1, alpha = al,
         p_stay = p_stay, exit_w = exit_w)
  }

  resolve_ddms_init <- function(p_stay, exit_w) {
    erg <- ddms_ergodic_init(p_stay, exit_w)
    M <- k * max_dur
    if (identical(init_prob, "ergodic")) {
      return(erg)
    }
    if (identical(init_prob, "uniform")) {
      return(list(init_exp = rep(1 / M, M), exp_dur = erg$exp_dur))
    }
    if (identical(init_prob, "first")) {
      v <- rep(0, M); v[1L] <- 1
      return(list(init_exp = v, exp_dur = erg$exp_dur))
    }
    erg
  }

  eval_ddms <- function(th, type = c("optim", "filtering", "log_ft")) {
    type <- match.arg(type)
    if (any(!is.finite(th))) {
      return(if (type == "optim") -nr * 100 else NULL)
    }
    u <- unpack_ddms(th)
    Coeff <- u$Coeff
    dens <- compute_log_densities(dep, indep_S, indep_nS, Coeff, k, dist)
    init_info <- resolve_ddms_init(u$p_stay, u$exit_w)
    filt <- hamilton_filter_ddms_cpp(
      log_lik = dens$log_lik,
      p_stay = u$p_stay,
      exit_w = u$exit_w,
      init_prob = init_info$init_exp,
      compute_smooth = (type == "filtering")
    )
    if (type == "optim") return(filt$ll)
    if (type == "log_ft") return(filt$log_ft)

    # Construct effective average transition matrix P from expected durations
    P_eff <- matrix(0, nrow = k, ncol = k)
    for (j in seq_len(k)) {
      p_stay_avg <- max(min(1 - 1 / init_info$exp_dur[j], 1 - 1e-12), 1e-12)
      P_eff[j, j] <- p_stay_avg
      for (i in seq_len(k)) {
        if (i != j) P_eff[i, j] <- (1 - p_stay_avg) * u$exit_w[i, j]
      }
    }
    Coeff$P <- P_eff
    r_names <- sprintf("R%d", seq_len(k))
    names(u$gamma0) <- r_names
    names(u$gamma1) <- r_names
    colnames(u$p_stay) <- r_names
    rownames(u$p_stay) <- sprintf("d=%d", seq_len(max_dur))
    Coeff$ddms <- list(
      gamma0 = u$gamma0,
      gamma1 = u$gamma1,
      p_stay = u$p_stay,
      hazard = 1 - u$p_stay,
      exit_w = u$exit_w,
      max_dur = max_dur
    )

    var_vec <- regime_innovation_var(Coeff, dist)
    filt_mom <- mixture_moments(filt$filt_prob, dens$condMean, var_vec)
    pred_mom <- mixture_moments(filt$pred_prob, dens$condMean, var_vec)

    list(
      LL = filt$ll,
      log_ft = filt$log_ft,
      filtProb = filt$filt_prob,
      predProb = filt$pred_prob,
      smoothProb = filt$smooth_prob,
      condMean = filt_mom$mean,
      Coeff = Coeff,
      condStd = filt_mom$std,
      predMean = pred_mom$mean,
      predStd = pred_mom$std,
      stateMean = dens$condMean,
      exp_dur = init_info$exp_dur
    )
  }

  neg_ll_unc <- function(th) -eval_ddms(th, type = "optim")

  starts_list <- vector("list", n_starts)
  starts_list[[1L]] <- theta0
  if (n_starts > 1L) {
    for (s_idx in 2:n_starts) {
      st <- theta0 + stats::rnorm(n_free, mean = 0, sd = 0.2)
      st[(n_obs + k + 1L):(n_obs + 2L * k)] <- stats::rnorm(k, mean = 0, sd = 0.05)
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
    cli::cli_abort("DDMS optimization failed to produce a finite log-likelihood.")
  }
  if (!identical(as.integer(best_opt$convergence), 0L)) {
    cli::cli_warn(
      "DDMS optimization did not report full convergence ({.arg convergence} = {best_opt$convergence})."
    )
  }

  theta_hat <- best_opt$par
  specOut <- eval_ddms(theta_hat, type = "filtering")

  unc_ll_fn <- function(th) eval_ddms(th, type = "optim")
  unc_log_ft_fn <- function(th) eval_ddms(th, type = "log_ft")
  vcov_unc <- compute_unconstrained_vcov(
    theta_hat, unc_ll_fn, unc_log_ft_fn, std_method = std_method
  )

  display_fn <- function(th) {
    th_obs <- th[seq_len(n_obs)]
    obs_disp <- unpack_display_params(th_obs, obs_spec)
    obs_only <- obs_disp[seq_len(length(obs_disp) - k * k)]
    u <- unpack_ddms(th)
    c(obs_only, u$gamma0, u$gamma1)
  }
  se_disp <- delta_method_se(vcov_unc, theta_hat, display_fn)
  n_obs_disp <- length(display_fn(theta_hat)) - 2L * k
  obs_se <- unpack_display_se(c(se_disp[seq_len(n_obs_disp)], rep(NA_real_, k * k)), obs_spec)
  r_names <- sprintf("R%d", seq_len(k))
  obs_se$ddms <- list(
    gamma0 = stats::setNames(se_disp[(n_obs_disp + 1L):(n_obs_disp + k)], r_names),
    gamma1 = stats::setNames(se_disp[(n_obs_disp + k + 1L):(n_obs_disp + 2L * k)], r_names)
  )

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
    has_tvtp = FALSE,
    n_z = 0L,
    is_ddms = TRUE,
    max_dur = max_dur
  )

  fit_obj <- MS_Model(
    filtProb = specOut$filtProb,
    smoothProb = specOut$smoothProb,
    predProb = specOut$predProb,
    Coeff = specOut$Coeff,
    condMean = specOut$condMean,
    condStd = specOut$condStd,
    Coeff_Std = obs_se,
    LL = specOut$LL,
    k = k,
    paramVec = theta_hat,
    stateDur = specOut$exp_dur,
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

#' Fit a Duration-Dependent Markov Switching Model (Durland & McCurdy, 1994)
#'
#' Estimates a Duration-Dependent Markov Switching (DDMS) regression model where
#' regime transition probabilities depend on the time spent in the current state:
#' \deqn{p_{jj}(d) = \mathrm{logit}^{-1}(\gamma_{0,j} + \gamma_{1,j} \cdot d), \qquad d = 1, \dots, D_{\max}.}
#' Testing \eqn{\gamma_{1,j} = 0} directly evaluates whether regimes exhibit
#' duration dependence (aging effects) versus memoryless geometric durations.
#'
#' @param formula A two-sided model formula of the form `y ~ x1 + x2`.
#' @param data A data frame containing the variables referenced in `formula`.
#' @param switching Optional specification of which predictors switch across
#'   regimes (`NULL` for all, a one-sided formula such as `~ 1`, or a `0`/`1`
#'   vector).
#' @param k Integer number of regimes (`>= 2`).
#' @param max_dur Positive integer maximum tracked duration \eqn{D_{\max}}
#'   (default `20L`).
#' @param dist Error distribution: `"Normal"`, `"t"`, `"GED"`, `"sNormal"`,
#'   `"st"`, or `"sGED"`.
#' @param switching_sigma Logical; should `sigma` switch across regimes?
#' @param switching_dist Logical; should tail/skewness parameters switch?
#' @param init_prob Initial state probability specification (`"ergodic"`,
#'   `"uniform"`, or `"first"`).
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
#' @return An S7 object of class [MS_Model] with duration-dependent parameters
#'   and hazard curves in `fit@Coeff$ddms`.
#' @seealso [ms_fit()], [ms_simulate_ddms()], [ms_qr_fit()], [ms_gas_fit()], [ms_endog_fit()]
#' @export
#' @examples
#' data(sp500_monthly)
#' fit_dd <- ms_ddms_fit(ret ~ 1, data = sp500_monthly[1:200, ], k = 2, max_dur = 12)
#' summary(fit_dd)
ms_ddms_fit <- function(formula, data, switching = NULL, k = 2L, max_dur = 20L,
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

  fit <- ms_ddms_fit_matrix(
    dep = dep, indep = X, S = S, k = k, max_dur = max_dur, dist = dist,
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

#' Simulate a Duration-Dependent Markov Switching Process
#'
#' Generates synthetic data from a 2-regime Durland and McCurdy (1994)
#' duration-dependent Markov switching process.
#'
#' @param nr Positive integer number of observations.
#' @param mu Numeric vector of length 2 giving regime means.
#' @param sigma Numeric vector of length 2 giving regime standard deviations.
#' @param gamma0 Numeric vector of length 2 giving logistic duration intercepts.
#' @param gamma1 Numeric vector of length 2 giving logistic duration slopes
#'   (negative = positive duration dependence).
#' @param max_dur Positive integer maximum tracked duration (default `20L`).
#'
#' @return An S7 object of class [MS_Simul].
#' @seealso [ms_ddms_fit()], [ms_simulate()]
#' @export
#' @examples
#' set.seed(123)
#' sim <- ms_simulate_ddms(300, mu = c(1, -1), sigma = c(0.5, 1.0),
#'                         gamma0 = c(3.0, 2.0), gamma1 = c(-0.2, -0.3))
#' print(sim)
ms_simulate_ddms <- function(nr, mu = c(1, -1), sigma = c(0.5, 1.0),
                             gamma0 = c(3.0, 2.0), gamma1 = c(-0.15, -0.25),
                             max_dur = 20L) {
  nr <- as.integer(nr)
  max_dur <- as.integer(max_dur)
  if (length(mu) != 2L || length(sigma) != 2L || any(sigma <= 0)) {
    cli::cli_abort("{.arg mu} and {.arg sigma} must have length 2 with positive {.arg sigma}.")
  }
  if (length(gamma0) != 2L || length(gamma1) != 2L) {
    cli::cli_abort("{.arg gamma0} and {.arg gamma1} must have length 2.")
  }

  p_stay <- ddms_build_pstay(gamma0, gamma1, max_dur)
  exit_w <- ddms_build_exit_w(numeric(0), 2L)
  erg <- ddms_ergodic_init(p_stay, exit_w)
  init_idx <- sample.int(2L * max_dur, size = 1L, prob = erg$init_exp)
  s_cur <- if (init_idx <= max_dur) 1L else 2L
  d_cur <- if (init_idx <= max_dur) init_idx else (init_idx - max_dur)

  dep <- numeric(nr)
  states <- matrix(0, nrow = nr, ncol = 2L)

  for (t in seq_len(nr)) {
    states[t, s_cur] <- 1
    dep[t] <- mu[s_cur] + sigma[s_cur] * stats::rnorm(1L)
    if (stats::runif(1L) < p_stay[d_cur, s_cur]) {
      d_cur <- min(d_cur + 1L, max_dur)
    } else {
      s_cur <- 3L - s_cur
      d_cur <- 1L
    }
  }

  P_eff <- matrix(0, nrow = 2L, ncol = 2L)
  for (j in 1:2) {
    ps <- max(min(1 - 1 / erg$exp_dur[j], 1 - 1e-12), 1e-12)
    P_eff[j, j] <- ps
    P_eff[3L - j, j] <- 1 - ps
  }
  coeff <- list(
    P = P_eff, S = 1,
    nS_param = matrix(numeric(0), nrow = 0L, ncol = 1L),
    S_param = matrix(mu, nrow = 1L, ncol = 2L),
    sigma = matrix(sigma, nrow = 1L, ncol = 2L),
    ddms = list(gamma0 = gamma0, gamma1 = gamma1, p_stay = p_stay, max_dur = max_dur)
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
