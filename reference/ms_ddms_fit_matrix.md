# Fit a Duration-Dependent Markov Switching Model (Matrix Interface)

Estimates a Duration-Dependent Markov Switching (DDMS) regression model
(Durland and McCurdy, 1994) by exact maximum likelihood over the
expanded state-duration chain \\(S_t, D_t) \in \\1,\dots,k\\ \times
\\1,\dots,D\_{\max}\\\\. The staying probability in regime \\j\\ at
duration \\d\\ follows a logistic hazard specification: \$\$p\_{jj}(d) =
\Pr(S_t = j \mid S\_{t-1} = j, D\_{t-1} = d) = \frac{1}{1 +
\exp(-(\gamma\_{0,j} + \gamma\_{1,j} d))}.\$\$ Negative
\\\gamma\_{1,j}\\ indicates positive duration dependence (regimes become
more likely to end as they age); \\\gamma\_{1,j} = 0\\ reduces
identically to standard homogeneous Markov switching.

## Usage

``` r
ms_ddms_fit_matrix(
  dep,
  indep,
  S,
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

- dep:

  Numeric vector or 1-column matrix of dependent observations.

- indep:

  Numeric matrix of explanatory variables (`nr x nIndep`).

- S:

  Numeric/integer indicator vector (`1` = switching, `0` =
  non-switching).

- k:

  Integer number of regimes (`>= 2`).

- max_dur:

  Positive integer maximum tracked duration \\D\_{\max}\\ (default
  `20L`). Durations above `max_dur` share the staying probability at
  `max_dur`.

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
with `Coeff$ddms` (`gamma0`, `gamma1`, `p_stay`, `hazard`, `exit_w`).
