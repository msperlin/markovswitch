# Fit a Markov-Switching Quantile Regression Model (MSQR / Growth-at-Risk)

Estimates a Markov-switching quantile regression model (Ye et al., 2016;
Liu and Luger, 2018; Caldara et al., 2021) using the Asymmetric Laplace
Distribution (ALD) likelihood. At a given quantile `tau`, the
regime-dependent linear predictor models the conditional `tau`-quantile
of the response, making this framework well suited for Growth-at-Risk
(GaR) and tail-risk applications.

## Usage

``` r
ms_qr_fit(
  formula,
  data,
  tau = 0.5,
  switching = NULL,
  tvtp = NULL,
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
  control = list()
)
```

## Arguments

- formula:

  A two-sided model formula of the form `y ~ x1 + x2`.

- data:

  A data frame containing the variables referenced in `formula`.

- tau:

  Numeric scalar or vector of quantile levels strictly in `(0, 1)`
  (default `0.5`). When `length(tau) == 1`, returns an
  [MS_Model](https://msperlin.github.io/markovswitch/reference/MS_Model.md)
  object; when `length(tau) > 1`, returns a named list of class
  `"ms_qr_list"` containing one
  [MS_Model](https://msperlin.github.io/markovswitch/reference/MS_Model.md)
  per quantile.

- switching:

  Optional specification of which predictors switch across regimes
  (`NULL` for all, a one-sided formula such as `~ 1`, or a `0`/`1`
  vector).

- tvtp:

  Optional one-sided formula specifying covariates for Time-Varying
  Transition Probabilities (TVTP).

- k:

  Integer number of regimes (`>= 2`).

- switching_sigma:

  Logical; should the ALD scale parameter `sigma` switch across regimes?
  Default `TRUE`.

- const_coeff:

  Optional named list of fixed parameter constraints.

- init_prob:

  Initial state probability specification (`"ergodic"`, `"uniform"`,
  `"first"`, or numeric vector of length `k`).

- std_method:

  Standard error estimator: `"hessian"`, `"opg"`, or `"sandwich"`.

- optimizer:

  Optimization algorithm: `"BFGS"` (default), `"Nelder-Mead"`, or
  `"nlminb"`.

- n_starts:

  Integer number of optimization starting points (default `1L`).

- sort_regimes:

  Optional regime ordering (`FALSE`, `TRUE`, `"sigma"`, `"indep_S"`, or
  `"duration"`).

- time_index:

  Optional vector of observation timestamps.

- parallel:

  Logical; parallelize multi-start optimization on Unix?

- progress:

  Logical; show `cli` progress bar for multi-start?

- control:

  Optional list of optimizer control parameters.

## Value

An
[MS_Model](https://msperlin.github.io/markovswitch/reference/MS_Model.md)
object (when `length(tau) == 1`) or an S3 object of class `"ms_qr_list"`
(when `length(tau) > 1`).

## See also

[`ms_fit()`](https://msperlin.github.io/markovswitch/reference/ms_fit.md),
[`ms_gas_fit()`](https://msperlin.github.io/markovswitch/reference/ms_gas_fit.md),
[`ms_endog_fit()`](https://msperlin.github.io/markovswitch/reference/ms_endog_fit.md),
[`ms_ddms_fit()`](https://msperlin.github.io/markovswitch/reference/ms_ddms_fit.md)

## Examples

``` r
data(sp500_monthly)
fit_q05 <- ms_qr_fit(ret ~ 1, data = sp500_monthly[1:200, ], tau = 0.05, k = 2)
summary(fit_q05)
#> 
#> ── Markov Switching Quantile Regression Summary (tau = 0.05) ───────────────────
#> Call: `fit_one(tau_i = tau[1L])`
#> ✔ Optimization converged (code 0, optimizer = "BFGS", SE = "hessian")
#> • Observations: 200 | Regimes: 2 | Distribution: "ALD" | Parameters: 6
#> • Log-Likelihood: -560.0234 | AIC: 1132.0469 | BIC: 1151.8368 | RCM: 32.41
#> 
#> ── Non-Switching Parameters ──
#> 
#> ℹ No non-switching parameters in this model.
#> 
#> ── Switching Parameters ──
#> 
#> Regime 1
#> • Sigma: 0.3112 (SE = 0.0518)
#> Regime 2
#> • Sigma: 0.1939 (SE = 0.0168)
#> (Intercept) (col 1)
#> • Regime 1: -8.0940 (SE = 0.0250, p = 0.000)
#> • Regime 2: -1.8032 (SE = 0.0216, p = 0.000)
#> 
#> ── Transition Probabilities Matrix ──
#> 
#>       From R1 From R2
#> To R1  0.3281  0.2261
#> To R2  0.6719  0.7739
#> Standard errors of P:
#>       From R1 From R2
#> To R1  0.1086  0.0495
#> To R2  0.1086  0.0495
#> 
#> ── Expected Regime Durations ──
#> 
#> • Regime 1: 1.49 periods
#> • Regime 2: 4.42 periods
```
