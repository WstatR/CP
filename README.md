# A Unified Alternative Likelihood Framework for Compound Poisson Models

This repository contains the R implementations of the alternative likelihood EM (AL-EM) algorithms described in the paper. Each script works independently and includes a reproducible simulation example.

| Script | Model | Main outputs |
| --- | --- | --- |
| [CP_MLE.R](CP_MLE.R) | Maximum likelihood estimation for independent compound Poisson observations | Parameter estimates, conditional expected event counts, AIC and BIC |
| [CP_HMM.R](CP_HMM.R) | Hidden Markov model with compound Poisson emissions | State-specific estimates, transition matrix, posterior state probabilities and Viterbi path |
| [CP_ZImixReg.R](CP_ZImixReg.R) | Zero-inflated mixture regression fitted by AL-EM and iteratively reweighted least squares (IRLS) | Regression coefficients, mixture weights, posterior class probabilities and fitted means |

## Getting started

The scripts use base R and the standard `stats` package included with R. They were tested with R 4.5.1. No additional packages or external data are needed for the built-in examples.

From the repository directory, run any of the following commands in a terminal.

```sh
Rscript CP_MLE.R
Rscript CP_HMM.R
Rscript CP_ZImixReg.R
```

In an R session, use `source()` to load a function without running its example. The following example simulates independent observations with Gamma jumps and fits the model.

```r
source("CP_MLE.R")

set.seed(2026)
m <- rpois(500, lambda = 1.6)
y <- rgamma(length(m), shape = 2 * m, rate = 3)

fit <- CP_MLE(y, component = "Gamma", fixed = list(alpha = 2))
fit$estimates
fit[c("converged", "iterations", "logLik")]
```

## Using your own data

- **Independent observations.** Pass a numeric response vector to `CP_MLE(y)`.
- **Hidden Markov model.** Pass one sequence in time order to `CP_HMM(y, K = 2)`. Here `K` is the number of hidden states. The returned states are ordered by increasing conditional mean.
- **Zero-inflated mixture regression.** Use `CP_ZImixReg(y, X, K = 2)` or `CP_ZImixReg(formula = y ~ x, data = df, K = 2)`. Here `K` is the number of regression classes. A numeric design matrix `X` must have one row per observation. Omit the intercept column to have it added automatically, or supply a column of ones as the first column. Formulas must include an intercept.

## Component distributions

For a compound Poisson observation, the event count follows a Poisson distribution with rate `lambda`. The response is the sum of the individual jumps, with an empty sum equal to zero. In all three functions, `component` selects the distribution of an individual jump. The `fixed` argument supplies known parameters, shared across states or classes where applicable.

| `component` | Meaning of `theta` | Default `fixed` |
| --- | --- | --- |
| `"Bernoulli"` | Success probability (fixed) | `list(q = 0.5)` |
| `"Poisson"` | Mean | `list()` |
| `"Geometric"` | Probability parameter q, with R's `prob = 1 - q` | `list()` |
| `"NegativeBinomial"` | Probability parameter q, with R's `prob = 1 - q` | `list(r = 2)` |
| `"Logarithmic"` | Logarithmic series parameter q | `list()` |
| `"Binomial"` | Success probability | `list(n = 5)` |
| `"ShiftedPoisson"` | Mean of the Poisson variable before adding one | `list()` |
| `"Gamma"` | Rate | `list(alpha = 2)` |
| `"Exponential"` | Rate | `list()` |
| `"Normal"` | Mean | `list(sigma2 = 1)` |
| `"InverseGaussian"` | Mean | `list(kappa = 1)` |

For Bernoulli jumps and binomial jumps with `n = 1`, only the product of the event rate and the success probability is identifiable. Supply a known `q` or use the default value of 0.5. For continuous jumps, the scripts treat an observed zero as an exact point mass. Rounded or censored observations require separate treatment.

## Checking a fit

Inspect `fit$converged`, `fit$iterations`, `fit$logLik` and `fit$ll_trace` before interpreting estimates. Each script documents its stopping criterion and the controls `tol` and `max_iter`. If an iteration limit is reached, inspect the likelihood history and consider increasing `max_iter` or changing the initial values.

For mixture regression, `fit$starts` summarizes all initializations. The function selects the largest finite final log-likelihood, which can come from a run that reached the iteration limit. For multiple classes, the separate class weights and zero-inflation probabilities can depend on initialization. The effective class weights and total structural zero probability are available in `fit$estimates$cp_weight` and `fit$zero_weight`.

## Simulations and applications

The optional code at the end of each script is commented out. Load the corresponding function with `source()` and run the relevant block in R. The empirical datasets are available from the sources below.

- **Simulation study.** `CP_MLE.R` implements the AL-EM simulation for the nine settings in Table C2 using newly generated samples. The example covers AL-EM only and does not reproduce the original random draws, benchmark estimators or CPU timings.
- **Fire activity.** `CP_HMM.R` includes instructions for preparing daily counts from the [NASA FIRMS archive](https://firms.modaps.eosdis.nasa.gov/download/). The reference series contains 3,651 days and 442,066 detections.
- **Medical care demand.** `CP_ZImixReg.R` includes the data preparation and fitting steps for the 4,406 observations in [NMES1988](https://vincentarelbundock.github.io/Rdatasets/csv/AER/NMES1988.csv) from the AER package, distributed through Rdatasets.
