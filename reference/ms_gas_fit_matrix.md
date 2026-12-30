# Fit a Score-Driven (GAS) Markov Switching Model (Matrix Interface)

Estimates a univariate Markov switching regression model whose
transition probabilities evolve endogenously according to a Generalized
Autoregressive Score (GAS) recursion driven by the score of the
predictive log-likelihood (Bazzi, Blasques, Koopman, and Lucas, 2017).

## Usage

``` r
ms_gas_fit_matrix(
  dep,
  indep,
  S,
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

- dep:

  Numeric vector or 1-column matrix of dependent observations.

- indep:

  Numeric matrix of explanatory variables (`nr x nIndep`).

- S:

  Numeric/integer indicator vector (`1` = switching, `0` =
  non-switching).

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
with `Coeff$gas` (`omega`, `A`, `B`, `f_t`) and `Coeff$P_t`
(`k x k x nr` array of time-varying transition matrices).
