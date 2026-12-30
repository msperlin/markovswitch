# Simulate an Endogenous 2-Regime Markov Switching Process

Generates synthetic data from the Kim, Piger, and Startz (2008) 2-regime
endogenous Markov switching model with correlated observation and
transition innovations.

## Usage

``` r
ms_simulate_endog(
  nr,
  mu = c(1, -1),
  sigma = c(0.5, 1),
  P = matrix(c(0.95, 0.05, 0.1, 0.9), nrow = 2L),
  rho = -0.5
)
```

## Arguments

- nr:

  Positive integer number of observations.

- mu:

  Numeric vector of length 2 giving regime means `(mu_1, mu_2)`.

- sigma:

  Numeric vector of length 2 giving regime standard deviations.

- P:

  `2 x 2` column-stochastic unconditional transition probability matrix.

- rho:

  Numeric scalar (or length-2 vector) correlation in `(-1, 1)` between
  the observation innovation and the latent probit transition
  innovation.

## Value

An S7 object of class
[MS_Simul](https://msperlin.github.io/markovswitch/reference/MS_Simul.md).

## See also

[`ms_endog_fit()`](https://msperlin.github.io/markovswitch/reference/ms_endog_fit.md),
[`ms_simulate()`](https://msperlin.github.io/markovswitch/reference/ms_simulate.md)

## Examples

``` r
set.seed(123)
P <- matrix(c(0.95, 0.05, 0.10, 0.90), nrow = 2)
sim <- ms_simulate_endog(300, mu = c(1, -1), sigma = c(0.5, 1.2), P = P, rho = -0.6)
print(sim)
#> 
#> ── Simulated Markov Switching Process (<MS_Simul>) ─────────────────────────────
#> • Observations: 300 | Regimes: 2 | Distribution: "Normal"
#> • Predictors: 1 total (1 switching, 0 non-switching)
#> 
#> ── True Non-Switching Parameters ──
#> 
#> ℹ No non-switching parameters in this simulation.
#> 
#> ── True Switching Parameters ──
#> 
#> Regime 1
#> • Sigma: 0.5000
#> Regime 2
#> • Sigma: 1.2000
#> Column 1
#> • Regime 1: 1.0000
#> • Regime 2: -1.0000
#> 
#> ── Transition Probabilities Matrix ──
#> 
#>       From R1 From R2
#> To R1    0.95     0.1
#> To R2    0.05     0.9
```
