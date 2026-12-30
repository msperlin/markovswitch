# Fit an Endogenous 2-Regime Markov Switching Model (Matrix Interface)

Estimates the 2-regime endogenous Markov switching regression model of
Kim, Piger, and Startz (2008), where the regression innovation
\\\varepsilon_t\\ is correlated with the latent probit transition
innovation \\\eta_t\\ (\\\mathrm{Corr}(\varepsilon_t, \eta_t) = \rho\\).
When \\\rho = 0\\, the model reduces identically to the standard
exogenous Hamilton Markov switching model.

## Usage

``` r
ms_endog_fit_matrix(
  dep,
  indep,
  S,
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

- dep:

  Numeric vector or 1-column matrix of dependent observations.

- indep:

  Numeric matrix of explanatory variables (`nr x nIndep`).

- S:

  Numeric/integer indicator vector (`1` = switching, `0` =
  non-switching).

- switching_sigma:

  Logical; should `sigma` switch across regimes?

- switching_rho:

  Logical; should the endogeneity correlation `rho` switch across
  regimes (`rho_1`, `rho_2`)? Default `FALSE` (common `rho`).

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
with `Coeff$rho`, `Coeff$c_thresh`, and `Coeff$P`.
