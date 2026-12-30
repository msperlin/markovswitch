# Fit an Endogenous 2-Regime Markov Switching Model (Kim, Piger & Startz, 2008)

Estimates a 2-regime endogenous Markov switching regression model where
the state transition innovation \\\eta_t\\ is correlated with the
regression error \\\varepsilon_t\\ (\\\mathrm{Corr}(\varepsilon_t,
\eta_t) = \rho\\). Testing \\H_0: \rho = 0\\ directly tests the standard
exogenous regime switching assumption.

## Usage

``` r
ms_endog_fit(
  formula,
  data,
  switching = NULL,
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
  control = list()
)
```

## Arguments

- formula:

  A two-sided model formula of the form `y ~ x1 + x2`.

- data:

  A data frame containing the variables referenced in `formula`.

- switching:

  Optional specification of which predictors switch across regimes
  (`NULL` for all, a one-sided formula such as `~ 1`, or a `0`/`1`
  vector).

- switching_sigma:

  Logical; should `sigma` switch across regimes?

- switching_rho:

  Logical; should `rho` switch across regimes? Default `FALSE` (common
  `rho` across both states).

- init_prob:

  Initial state probability specification (`"ergodic"`, `"uniform"`,
  `"first"`, or numeric vector of length 2).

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

An S7 object of class
[MS_Model](https://msperlin.github.io/markovswitch/reference/MS_Model.md)
with `Coeff$rho`, `Coeff$c_thresh`, and `Coeff_Std$rho`.

## See also

[`ms_fit()`](https://msperlin.github.io/markovswitch/reference/ms_fit.md),
[`ms_simulate_endog()`](https://msperlin.github.io/markovswitch/reference/ms_simulate_endog.md),
[`ms_qr_fit()`](https://msperlin.github.io/markovswitch/reference/ms_qr_fit.md),
[`ms_gas_fit()`](https://msperlin.github.io/markovswitch/reference/ms_gas_fit.md),
[`ms_ddms_fit()`](https://msperlin.github.io/markovswitch/reference/ms_ddms_fit.md)

## Examples

``` r
data(sp500_monthly)
fit_endog <- ms_endog_fit(ret ~ 1, data = sp500_monthly[1:200, ])
summary(fit_endog)
#> 
#> ── Endogenous Markov Switching Summary (Kim, Piger & Startz, 2008) ─────────────
#> Call: `ms_endog_fit(formula = ret ~ 1, data = sp500_monthly[1:200, ])`
#> ✔ Optimization converged (code 0, optimizer = "BFGS", SE = "hessian")
#> • Observations: 200 | Regimes: 2 | Distribution: "Normal" | Parameters: 7
#> • Log-Likelihood: -525.3836 | AIC: 1064.7671 | BIC: 1087.8554 | RCM: 52.54
#> 
#> ── Non-Switching Parameters ──
#> 
#> ℹ No non-switching parameters in this model.
#> 
#> ── Switching Parameters ──
#> 
#> Regime 1
#> • Sigma: 4.0811 (SE = 0.4405)
#> Regime 2
#> • Sigma: 2.2523 (SE = 0.3803)
#> (Intercept) (col 1)
#> • Regime 1: 1.2236 (SE = 0.6334, p = 0.055)
#> • Regime 2: 0.7401 (SE = 0.6091, p = 0.226)
#> 
#> ── Transition Probabilities Matrix ──
#> 
#>       From R1 From R2
#> To R1  0.9057  0.2052
#> To R2  0.0943  0.7948
#> Standard errors of P:
#>       From R1 From R2
#> To R1  0.0829  0.1476
#> To R2  0.0829  0.1476
#> 
#> ── Endogeneity Parameters (Corr(eps_t, eta_t)) ──
#> 
#> • rho (common): 0.8195 (SE = 0.1555, p = 0.000)
#> 
#> ── Expected Regime Durations ──
#> 
#> • Regime 1: 10.60 periods
#> • Regime 2: 4.87 periods
```
