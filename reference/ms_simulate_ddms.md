# Simulate a Duration-Dependent Markov Switching Process

Generates synthetic data from a 2-regime Durland and McCurdy (1994)
duration-dependent Markov switching process.

## Usage

``` r
ms_simulate_ddms(
  nr,
  mu = c(1, -1),
  sigma = c(0.5, 1),
  gamma0 = c(3, 2),
  gamma1 = c(-0.15, -0.25),
  max_dur = 20L
)
```

## Arguments

- nr:

  Positive integer number of observations.

- mu:

  Numeric vector of length 2 giving regime means.

- sigma:

  Numeric vector of length 2 giving regime standard deviations.

- gamma0:

  Numeric vector of length 2 giving logistic duration intercepts.

- gamma1:

  Numeric vector of length 2 giving logistic duration slopes (negative =
  positive duration dependence).

- max_dur:

  Positive integer maximum tracked duration (default `20L`).

## Value

An S7 object of class
[MS_Simul](https://msperlin.github.io/markovswitch/reference/MS_Simul.md).

## See also

[`ms_ddms_fit()`](https://msperlin.github.io/markovswitch/reference/ms_ddms_fit.md),
[`ms_simulate()`](https://msperlin.github.io/markovswitch/reference/ms_simulate.md)

## Examples

``` r
set.seed(123)
sim <- ms_simulate_ddms(300, mu = c(1, -1), sigma = c(0.5, 1.0),
                        gamma0 = c(3.0, 2.0), gamma1 = c(-0.2, -0.3))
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
#> • Sigma: 1.0000
#> Column 1
#> • Regime 1: 1.0000
#> • Regime 2: -1.0000
#> 
#> ── Transition Probabilities Matrix ──
#> 
#>       From R1 From R2
#> To R1  0.8608  0.2623
#> To R2  0.1392  0.7377
```
