# Fit a Markov-Switching Quantile Regression Model (Matrix Interface)

Estimates a univariate Markov-switching quantile regression model at
quantile level `tau` in `(0, 1)` by maximum likelihood using the
Asymmetric Laplace Distribution (ALD) check-loss likelihood and
C-accelerated Hamilton filtering.

## Usage

``` r
ms_qr_fit_matrix(
  dep,
  indep,
  S,
  tau = 0.5,
  k = 2L,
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
  control = list()
)
```

## Arguments

- dep:

  Numeric vector or 1-column matrix of dependent observations.

- indep:

  Numeric matrix of explanatory variables (`nr x nIndep`).

- S:

  Numeric/integer indicator vector of length `ncol(indep)` with `1` for
  switching variables and `0` for non-switching variables.

- tau:

  Numeric scalar quantile level in `(0, 1)` (default `0.5`).

- k:

  Integer number of regimes (`>= 2`).

- switching_sigma:

  Logical; should the ALD scale parameter `sigma` switch across regimes?
  Default `TRUE`.

- const_coeff:

  Optional named list of fixed parameter constraints (`indep_nS`,
  `indep_S`, `sigma`, `P`).

- tvtp_indep:

  Optional numeric matrix (`nr x n_z`) of covariates driving
  Time-Varying Transition Probabilities (TVTP).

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
with `distrib = "ALD"`.
