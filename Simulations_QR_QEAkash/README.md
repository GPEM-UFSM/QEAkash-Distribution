# QR-QEAkash regression: Monte Carlo simulation

These scripts reproduce the simulation of the QR-QEAkash quantile regression
model without censoring and with right censoring. Both parameters follow
logarithmic links,

```
log(mu_tau,t) = beta11 + beta12 x_t1 + beta13 x_t2
log(sigma_t)  = beta21 + beta22 x_t3 + beta23 x_t4
```

with covariates `x_t1, ..., x_t4 ~ U(0, 1)`. For each sample size, the
design matrix is generated once and kept fixed in all replications and in
the three quantile levels: with seed `2026 + i - 1` in R1 and `2030 + i - 1`
in the R2 scenarios, where `i = 1, ..., 4` indexes `n = 50, 100, 200, 400`.
The three R2 scenarios share the design and differ only in censoring.

## Scenarios

| Scenario | True `beta1` | True `beta2` | Target censoring |
|:--|:--|:--|--:|
| R1 | (1.99, 0.20, 0.31) | (-0.04, 0.31, 0.49) | 0% |
| R2_15 | (8.55, -0.56, -0.51) | (-6.25, 0.59, -2.41) | 15% |
| R2_30 | as R2_15 | as R2_15 | 30% |
| R2_60 | as R2_15 | as R2_15 | 60% |

Each scenario is crossed with `tau = 0.1, 0.5, 0.9` and
`n = 50, 100, 200, 400`, which gives 48 configurations with 10,000 valid
fits each.

Censoring times follow `C ~ U(0, nu)`, independent of the failure times
`T`. Since `P(C < T) = E[min(T, nu)]/nu`, `nu` is chosen so that the mean of
this probability over the rows of the design equals the target, using
200,000 failure times generated with seed 7. The observed response is
`y = min(T, C)` with indicator `delta = 1(T <= C)`.

## Estimation

The log-likelihood is

```
l(theta) = sum_t delta_t log g(y_t; mu_t, sigma_t)
         + (1 - delta_t) log[1 - G(y_t; mu_t, sigma_t)],
```

which reduces to the usual log-likelihood when `delta_t = 1` for all `t`.
It is maximized by the quasi-Newton method of `stats::nlminb()` with the
analytic score, with the covariates standardized during the optimization
and the estimates and covariance matrix transformed back to the original
scale. The intercept of `log(mu_tau)` starts at the logarithm of the sample
quantile of order `tau`, the intercept of `log(sigma)` at the value that
maximizes the log-likelihood with the other coefficients fixed, and the
slopes at zero. When `nlminb()` does not report convergence, the search
restarts from the last solution, at most twice. Up to three Newton-Raphson
iterations follow, with the observed information obtained by numerical
differentiation of the analytic score, each accepted when the
log-likelihood does not decrease.

An attempt is discarded when the optimizer fails (code `f_OT`), when the
observed information is not finite or not positive definite (`f_HN`), or
when the Newton decrement exceeds `1e-6` (`f_CV`). Discarded attempts are
replaced until 10,000 valid fits are obtained, up to 30,000 attempts.
Attempt `k` uses `set.seed(1e5 * c + k)`, with `c = 1000 id + 10 j + i`,
`id` = 11, 12, 13 and 14 for R1, R2_15, R2_30 and R2_60, and `j = 1, 2, 3`
indexing `tau = 0.1, 0.5, 0.9`.

| Scenario | Attempts | Discarded | `f_OT` | `f_HN` | `f_CV` |
|:--|--:|--:|--:|--:|--:|
| R1 | 120,000 | 0 | 0 | 0 | 0 |
| R2_15 | 120,000 | 0 | 0 | 0 | 0 |
| R2_30 | 120,002 | 2 | 0 | 2 | 0 |
| R2_60 | 120,580 | 580 | 300 | 280 | 0 |

Standard errors come from the inverse observed information. The summaries
include the mean, bias, MSE and empirical coverage of the 95% Wald
intervals for the coefficients.

## Scripts

| Script | Purpose |
|:--|:--|
| `01_FUNCOES_QR_QEAKASH.R` | Fixed design, calibration of `nu`, one attempt, and `qr_qeakash_fit()`. It loads the core functions of [Simulations_QEAkash](../Simulations_QEAkash/QEAkash_Simulation_Functions/01_FUNCOES_QEAKASH.R) |
| `02_SIMULACAO_QR_QEAKASH.R` | Scenarios, seeded attempts in parallel and one `.rds` file per configuration |
| `03_TABELAS_GRAFICOS_QR_QEAKASH.R` | CSV summaries, boxplots and standardized density plots |

The scripts require `numDeriv`, and the figures `ggplot2`. Install them with
`install.packages(c("numDeriv", "ggplot2"))`. They were tested with R 4.5.3.

## Run from QR_QEAkash_Simulation_Functions

First run a test with 40 valid fits of R2_60 at `tau = 0.5` and `n = 50`.
Because the seeds depend only on the configuration and the attempt index,
the test reproduces the first 40 fits of the archived run.

```sh
Rscript -e 'options(QRQEAKASH.mode="test", QRQEAKASH.scenarios="R2_60", QRQEAKASH.tau=0.5, QRQEAKASH.n=50); source("02_SIMULACAO_QR_QEAKASH.R")'
Rscript 03_TABELAS_GRAFICOS_QR_QEAKASH.R RESULTADOS_MONTE_CARLO/test_qr_qeakash_R00040
```

Run the full design and summarize it:

```sh
Rscript 02_SIMULACAO_QR_QEAKASH.R
Rscript 03_TABELAS_GRAFICOS_QR_QEAKASH.R RESULTADOS_MONTE_CARLO/full_qr_qeakash_R10000
```

Completed configurations are skipped, so rerunning the same command resumes
an interrupted run. The R options `QRQEAKASH.scenarios`, `QRQEAKASH.tau`
and `QRQEAKASH.n` select configurations, `QRQEAKASH.workers` sets the
number of parallel processes and `QRQEAKASH.output_root` the output
directory. Without arguments, `03_TABELAS_GRAFICOS_QR_QEAKASH.R` summarizes
the archived run and writes to `TABELAS_E_GRAFICOS/QR-QEAkash_Simulations/`.

## Fit a QR-QEAkash model with censoring

`qr_qeakash_fit(y, delta, X1, X2, tau)` fits the model by the same routine.
The design matrices include a column of ones for intercepts. The example
uses the data of [Application 4](../Applications/).

```r
source("01_FUNCOES_QR_QEAKASH.R")
pbc <- read.csv("../../Applications/Data/pbc.csv")
y <- pbc$time
delta <- as.integer(pbc$status == 2)        # deaths; others are censored
X1 <- cbind(intercept = 1, age = pbc$age, log_bili = log(pbc$bili))
X2 <- cbind(intercept = 1, log_bili = log(pbc$bili),
            log_albumin = log(pbc$albumin))
fit <- qr_qeakash_fit(y, delta, X1, X2, tau = 0.5)
cbind(estimate = fit$coefficients, se = fit$se)
fit$loglik
```

The function returns `NULL` when the fit fails. Otherwise it returns the
coefficients, standard errors, covariance matrix and maximized
log-likelihood.

## Archived results

The [archive](QR-QEAkash_Simulations/) contains one `.rds` file per
configuration, named `<scenario>_tau_<tau>_n_<n>.rds`. Each file is a list
with the following elements:

| Element | Contents |
|:--|:--|
| `configuration` | Scenario, `tau`, `n`, the code `c` of the seeds and the target censoring |
| `truth` | The six true coefficients |
| `design_seed`, `X1`, `X2` | Seed and matrices of the fixed design |
| `censoring_nu` | Upper limit of the censoring distribution (`Inf` in R1) |
| `seeds` | Seed formula |
| `estimates` | One row per valid fit: attempt index, the six estimates, their standard errors, the coverage indicators `covered_beta11`, ..., `covered_beta23`, and the censoring proportion of the sample |
| `replications`, `attempts`, `discarded` | Valid fits, attempts and discarded attempts |
| `causes`, `discarded_attempts`, `discarded_causes` | Number of discards by cause, and the index and cause of each discarded attempt |

```r
r2 <- readRDS("QR-QEAkash_Simulations/R2_60_tau_05_n_050.rds")
r2$causes
colMeans(r2$estimates[c("beta11", "beta21", "censored")])
```
