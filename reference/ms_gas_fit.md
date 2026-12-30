# Fit a Score-Driven (GAS) Time-Varying Transition Probabilities Model

Estimates a Markov switching regression model with score-driven
(Generalized Autoregressive Score, GAS) time-varying transition
probabilities following Bazzi, Blasques, Koopman, and Lucas (2017).
Unlike exogenous TVTP models (Filardo, 1994), transition logits update
endogenously at each period using the exact score of the predictive
log-likelihood: \$\$f\_{ij,t+1} = \omega\_{ij} + A\_{ij}
\nabla\_{ij,t} + B\_{ij} f\_{ij,t},\$\$ requiring no external transition
covariates.

## Usage

``` r
ms_gas_fit(
  formula,
  data,
  switching = NULL,
  k = 2L,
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

- dist:

  Error distribution: `"Normal"`, `"t"`, `"GED"`, `"sNormal"`, `"st"`,
  or `"sGED"`.

- switching_sigma:

  Logical; should `sigma` switch across regimes?

- switching_dist:

  Logical; should tail/skewness parameters switch?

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

An S7 object of class
[MS_Model](https://msperlin.github.io/markovswitch/reference/MS_Model.md)
with time-varying transition probabilities in `fit@Coeff$P_t` and GAS
parameters (`omega`, `A`, `B`, `f_t`) in `fit@Coeff$gas`.

## See also

[`ms_fit()`](https://msperlin.github.io/markovswitch/reference/ms_fit.md),
[`ms_qr_fit()`](https://msperlin.github.io/markovswitch/reference/ms_qr_fit.md),
[`ms_endog_fit()`](https://msperlin.github.io/markovswitch/reference/ms_endog_fit.md),
[`ms_ddms_fit()`](https://msperlin.github.io/markovswitch/reference/ms_ddms_fit.md)

## Examples

``` r
data(sp500_monthly)
fit_gas <- ms_gas_fit(ret ~ 1, data = sp500_monthly[1:200, ], k = 2)
summary(fit_gas)
#> 
#> ── Score-Driven (GAS) Markov Switching Summary ─────────────────────────────────
#> Call: `ms_gas_fit(formula = ret ~ 1, data = sp500_monthly[1:200, ], k = 2)`
#> ✔ Optimization converged (code 0, optimizer = "BFGS", SE = "hessian")
#> • Observations: 200 | Regimes: 2 | Distribution: "Normal" | Parameters: 10
#> • Log-Likelihood: -524.4992 | AIC: 1068.9984 | BIC: 1101.9816 | RCM: 53.88
#> 
#> ── Non-Switching Parameters ──
#> 
#> ℹ No non-switching parameters in this model.
#> 
#> ── Switching Parameters ──
#> 
#> Regime 1
#> • Sigma: 3.9345 (SE = 0.2454)
#> Regime 2
#> • Sigma: 1.9663 (SE = 0.1775)
#> (Intercept) (col 1)
#> • Regime 1: 0.2965 (SE = 0.3369, p = 0.380)
#> • Regime 2: 1.5981 (SE = 0.1184, p = 0.000)
#> 
#> ── Time-Varying Transition Probabilities (Average P) ──
#> 
#>       From R1 From R2
#> To R1  0.4898   0.864
#> To R2  0.5102   0.136
#> 
#> ── Score-Driven (GAS) Transition Parameters ──
#> 
#> R1->R1
#> • omega: 0.0006 (SE = 0.2375, p = 0.998)
#> • A (score): 10.2338 (SE = 5.3668, p = 0.058)
#> • B (persistence): 0.7243 (SE = 0.1194, p = 0.000)
#> R2->R1
#> • omega: 0.9626 (SE = NA)
#> • A (score): 57.5726 (SE = NA)
#> • B (persistence): 0.7263 (SE = 0.0530, p = 0.000)
#> 
#> ── Expected Regime Durations ──
#> 
#> • Regime 1: 1.96 periods
#> • Regime 2: 1.16 periods
```
