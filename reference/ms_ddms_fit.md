# Fit a Duration-Dependent Markov Switching Model (Durland & McCurdy, 1994)

Estimates a Duration-Dependent Markov Switching (DDMS) regression model
where regime transition probabilities depend on the time spent in the
current state: \$\$p\_{jj}(d) = \mathrm{logit}^{-1}(\gamma\_{0,j} +
\gamma\_{1,j} \cdot d), \qquad d = 1, \dots, D\_{\max}.\$\$ Testing
\\\gamma\_{1,j} = 0\\ directly evaluates whether regimes exhibit
duration dependence (aging effects) versus memoryless geometric
durations.

## Usage

``` r
ms_ddms_fit(
  formula,
  data,
  switching = NULL,
  k = 2L,
  max_dur = 20L,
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

- k:

  Integer number of regimes (`>= 2`).

- max_dur:

  Positive integer maximum tracked duration \\D\_{\max}\\ (default
  `20L`).

- dist:

  Error distribution: `"Normal"`, `"t"`, `"GED"`, `"sNormal"`, `"st"`,
  or `"sGED"`.

- switching_sigma:

  Logical; should `sigma` switch across regimes?

- switching_dist:

  Logical; should tail/skewness parameters switch?

- init_prob:

  Initial state probability specification (`"ergodic"`, `"uniform"`, or
  `"first"`).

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
with duration-dependent parameters and hazard curves in
`fit@Coeff$ddms`.

## See also

[`ms_fit()`](https://msperlin.github.io/markovswitch/reference/ms_fit.md),
[`ms_simulate_ddms()`](https://msperlin.github.io/markovswitch/reference/ms_simulate_ddms.md),
[`ms_qr_fit()`](https://msperlin.github.io/markovswitch/reference/ms_qr_fit.md),
[`ms_gas_fit()`](https://msperlin.github.io/markovswitch/reference/ms_gas_fit.md),
[`ms_endog_fit()`](https://msperlin.github.io/markovswitch/reference/ms_endog_fit.md)

## Examples

``` r
data(sp500_monthly)
fit_dd <- ms_ddms_fit(ret ~ 1, data = sp500_monthly[1:200, ], k = 2, max_dur = 12)
summary(fit_dd)
#> 
#> ── Duration-Dependent Markov Switching Summary (D_max = 12) ────────────────────
#> Call: `ms_ddms_fit(formula = ret ~ 1, data = sp500_monthly[1:200, ], k = 2,
#> max_dur = 12)`
#> ✔ Optimization converged (code 0, optimizer = "BFGS", SE = "hessian")
#> • Observations: 200 | Regimes: 2 | Distribution: "Normal" | Parameters: 8
#> • Log-Likelihood: -526.2649 | AIC: 1068.5297 | BIC: 1094.9163 | RCM: 13.84
#> 
#> ── Non-Switching Parameters ──
#> 
#> ℹ No non-switching parameters in this model.
#> 
#> ── Switching Parameters ──
#> 
#> Regime 1
#> • Sigma: 3.6396 (SE = 0.2052)
#> Regime 2
#> • Sigma: 1.7579 (SE = 0.3155)
#> (Intercept) (col 1)
#> • Regime 1: 0.5774 (SE = 0.2868, p = 0.045)
#> • Regime 2: 1.6795 (SE = 0.3577, p = 0.000)
#> 
#> ── Transition Probabilities Matrix ──
#> 
#>       From R1 From R2
#> To R1  0.9873  0.0665
#> To R2  0.0127  0.9335
#> 
#> ── Duration-Dependence Parameters (logit p_jj(d) = gamma0 + gamma1 * d) ──
#> 
#> Regime 1
#> • gamma0 (intercept): 33.9651 (SE = 189.0908, p = 0.858)
#> • gamma1 (duration): -2.4801 (SE = 15.7605, p = 0.875)
#> Regime 2
#> • gamma0 (intercept): 56.1420 (SE = 239.5821, p = 0.815)
#> • gamma1 (duration): -4.5857 (SE = 19.9717, p = 0.819)
#> 
#> ── Expected Regime Durations ──
#> 
#> • Regime 1: 78.89 periods
#> • Regime 2: 15.03 periods
```
