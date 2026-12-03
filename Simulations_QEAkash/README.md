# QEAkash distribution: Monte Carlo simulation

The simulation evaluates maximum likelihood estimation of the quantile
parameter `mu_tau` and of the Akash parameter `sigma` in the Quantile
Exponentiated Akash (QEAkash) distribution. The probability level `tau` is
fixed within each configuration.

## Simulation design

Each scenario fixes `(mu_tau, sigma)` and is crossed with the quantile
levels `tau = 0.1, 0.5, 0.9` and the sample sizes `n = 50, 100, 200, 400`.
Each of the resulting 72 configurations contains 10,000 valid fits.

| Scenario | `mu_tau` | `sigma` | `alpha` at `tau = 0.1, 0.5, 0.9` | Configurations | Valid fits |
|:--|--:|--:|:--|--:|--:|
| D1 | 1.79 | 2.98 | 102.71, 30.92, 4.70 | 12 | 120,000 |
| D2 | 0.14 | 10.08 | 7.82, 2.35, 0.36 | 12 | 120,000 |
| D3 | 1.25 | 2.98 | 31.09, 9.36, 1.42 | 12 | 120,000 |
| D4 | 0.05 | 10.08 | 2.44, 0.73, 0.11 | 12 | 120,000 |
| D5 | 2.60 | 2.98 | 670.62, 201.88, 30.69 | 12 | 120,000 |
| D6 | 0.32 | 10.08 | 48.68, 14.66, 2.23 | 12 | 120,000 |
| **Total** | | | | **72** | **720,000** |

Here `alpha = log(tau)/log F(mu_tau; sigma)`, with `F` the Akash
distribution function.

## Data generation and estimation

- Samples are drawn by inverse transform sampling, `X = Q(U)` with
  `U ~ U(0, 1)`, where the quantile function is computed by bisection.
- The log-likelihood is maximized in `(log mu_tau, log sigma)` by the
  quasi-Newton method of `stats::nlminb()` with the analytic score. The
  starting value of `log mu_tau` is the logarithm of the sample quantile of
  order `tau`, and that of `log sigma` maximizes the log-likelihood with
  `mu_tau` fixed. When `nlminb()` does not report convergence, the search
  restarts from the last solution, at most twice.
- Up to three Newton-Raphson iterations follow, with the observed
  information obtained by numerical differentiation of the analytic score.
  An iteration is accepted when the log-likelihood does not decrease.
- An attempt is discarded when the optimizer fails (code `f_OT`), when the
  observed information is not finite or not positive definite (`f_HN`), or
  when the Newton decrement `g' H^{-1} g` exceeds `1e-6` (`f_CV`).
  Discarded attempts are replaced until 10,000 valid fits are obtained, up
  to 30,000 attempts. No attempt was discarded in scenarios D1 to D6.
- Standard errors come from the inverse observed information, and the 95%
  Wald intervals are built for `log(mu_tau)` and `log(sigma)`.
- Attempt `k` of a configuration uses `set.seed(1e5 * c + k)`, with
  `c = 1000 id + 10 j + i`. The identifier `id` is 2, 5, 1, 4, 3 and 6 for
  D1 to D6, `j = 1, 2, 3` indexes `tau = 0.1, 0.5, 0.9`, and `i = 1, ..., 4`
  indexes `n = 50, 100, 200, 400`.

## Reported measures

For each configuration, the study summarizes the mean, bias, mean squared
error (MSE) and empirical coverage probability (CP) of the 95% Wald
intervals for the estimates of `mu_tau` and `sigma`, and the numbers of
attempts and discarded attempts.

## Reproduction

The simulation depends on R and the `numDeriv` package, and the figures on
`ggplot2`. Install them with `install.packages(c("numDeriv", "ggplot2"))`.
The scripts were tested with R 4.5.3.

| Script | Purpose |
|:-------|:--------|
| `01_FUNCOES_QEAKASH.R` | Stable Akash distribution function, data generation, log-likelihood, score, maximum likelihood fit and the replacement of discarded attempts |
| `02_SIMULACAO_QEAKASH.R` | Scenarios, seeded attempts in parallel and one `.rds` file per configuration |
| `03_TABELAS_GRAFICOS_QEAKASH.R` | CSV summaries, boxplots and standardized density plots |

Run the following commands from
[QEAkash_Simulation_Functions](QEAkash_Simulation_Functions/). The first
runs a test with 40 valid fits of D1 at `tau = 0.5` and `n = 50`. The second
summarizes it.

```sh
Rscript -e 'options(QEAKASH.mode="test", QEAKASH.scenarios="D1", QEAKASH.tau=0.5, QEAKASH.n=50); source("02_SIMULACAO_QEAKASH.R")'
Rscript 03_TABELAS_GRAFICOS_QEAKASH.R RESULTADOS_MONTE_CARLO/test_qeakash_R00040
```

Because the seeds depend only on the configuration and the attempt index,
the test reproduces the first 40 fits of the archived run. Run the full
72-configuration study and summarize it with the following commands.

```sh
Rscript 02_SIMULACAO_QEAKASH.R
Rscript 03_TABELAS_GRAFICOS_QEAKASH.R RESULTADOS_MONTE_CARLO/full_qeakash_R10000
```

Completed configurations are skipped, so rerunning the same command resumes
an interrupted run. The R options `QEAKASH.scenarios`, `QEAKASH.tau` and
`QEAKASH.n` select configurations, `QEAKASH.workers` sets the number of
parallel processes and `QEAKASH.output_root` the output directory. Without
arguments, `03_TABELAS_GRAFICOS_QEAKASH.R` summarizes the archived run and
writes to `TABELAS_E_GRAFICOS/QEAkash_Simulations/`.

## Archived results

The [archive](QEAkash_Simulations/) contains one `.rds` file per
configuration, named `<scenario>_tau_<tau>_n_<n>.rds`. For example,
`D1_tau_05_n_050.rds` is D1 at `tau = 0.5` and `n = 50`. Each file is a
list with the following elements:

| Element | Contents |
|:--|:--|
| `configuration` | Scenario, `tau`, `n` and the code `c` of the seeds |
| `truth`, `alpha` | True `mu_tau` and `sigma`, and the corresponding `alpha` |
| `seeds` | Seed formula |
| `estimates` | One row per valid fit: attempt index, estimates of `mu_tau` and `sigma`, standard errors of their logarithms, and whether each 95% Wald interval covered the true value |
| `replications`, `attempts`, `discarded` | Valid fits, attempts and discarded attempts |
| `causes`, `discarded_attempts`, `discarded_causes` | Number of discards by cause, and the index and cause of each discarded attempt |

```r
d1 <- readRDS("QEAkash_Simulations/D1_tau_05_n_050.rds")
colMeans(d1$estimates[c("mu_tau", "sigma")])
mean(d1$estimates$covered_mu_tau)
```
