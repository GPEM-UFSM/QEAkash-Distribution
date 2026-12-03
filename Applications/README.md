# Applications of the QEAkash distribution and of the QR-QEAkash regression

This folder contains the data and the R scripts of the four applications:
two of the QEAkash distribution and two of the QR-QEAkash regression model.
Each script reads its data from [Data](Data/) and prints the statistical
results to the console.

| Script | Data | Model |
|:--|:--|:--|
| `Application_1_Analgesic.R` | [analgesic.csv](Data/analgesic.csv) | QEAkash distribution and five competitors, `tau = 0.5` |
| `Application_2_Waiting_Time.R` | [waiting_time.csv](Data/waiting_time.csv) | QEAkash distribution and six competitors, `tau = 0.5` |
| `Application_3_SENIC.R` | [senic.txt](Data/senic.txt) | QR-QEAkash regression without censoring, `tau = 0.1, 0.5, 0.9`, and four competing regressions |
| `Application_4_PBC.R` | [pbc.csv](Data/pbc.csv) | QR-QEAkash regression with right censoring, `tau = 0.1, 0.5, 0.9`, and four competing regressions |

## Data

| File | Description | Source |
|:--|:--|:--|
| `analgesic.csv` | Time to pain relief, in minutes, of 20 patients who received an analgesic (column `time_min`) | Gross, A. J.; Clark, V. A. *Survival Distributions: Reliability Applications in the Biomedical Sciences*. New York: Wiley, 1975, p. 105 |
| `waiting_time.csv` | Waiting time, in minutes, of 100 bank customers before service (column `time_min`, in ascending order). The script analyzes it in hours | Ghitany, M. E.; Atieh, B.; Nadarajah, S. Lindley distribution and its application. *Mathematics and Computers in Simulation*, 78(4), 493-506, 2008 |
| `senic.txt` | Data on 113 hospitals of the Study on the Efficacy of Nosocomial Infection Control (SENIC). The response is the average length of stay, in days. The header of the file describes the columns | Kutner, M. H.; Nachtsheim, C. J.; Neter, J.; Li, W. *Applied Linear Statistical Models*, 5th ed. Boston: McGraw-Hill/Irwin, 2005, Appendix C.1 |
| `pbc.csv` | The 312 patients randomized in the Mayo Clinic trial in primary biliary cirrhosis, the first 312 rows of `survival::pbc`. `time` is in days and `status` is 0 (censored), 1 (transplant) or 2 (death). The other columns are described in `?survival::pbc` | Dickson, E. R. et al. Prognosis in primary biliary cirrhosis: model for decision making. *Hepatology*, 10(1), 1-7, 1989. Distributed with the R package `survival` (Therneau, T. M.; Grambsch, P. M. *Modeling Survival Data: Extending the Cox Model*. New York: Springer, 2000) |

## Methods

All distributions are parameterized by the quantile `mu` of order `tau` and
a second parameter `sigma`, as the QEAkash distribution.

- **Applications 1 and 2.** Estimates, standard errors and the Cramér-von
  Mises (`W`), Anderson-Darling (`A`) and Kolmogorov-Smirnov statistics come
  from `AdequacyModel::goodness.fit`. In Application 2, the search starts at
  the estimate of an intercept-only `gamlss` fit.
- **Applications 3 and 4.** The log-likelihood, with right censoring in
  Application 4, is maximized by `nlminb()` from a grid of starting values
  of `sigma`, followed by BFGS and, in the QR-QEAkash model, by
  Newton-Raphson iterations with the analytic score and Hessian. Standard
  errors come from the inverse observed information. The scripts report
  likelihood ratio tests, information criteria computed with the total
  number of observations, the Cox-Snell coefficient of determination,
  randomized quantile residuals with the Shapiro-Wilk, Durbin-Watson,
  Anderson-Darling and Kolmogorov-Smirnov tests, and the generalized Cook
  distance.

## Running the scripts

Run each script from this folder, for example
`Rscript Application_3_SENIC.R`. The scripts require R and the packages
`AdequacyModel`, `gamlss`, `gamlss.dist`, `lmtest`, `nortest` and `survival`:

```r
install.packages(c("AdequacyModel", "gamlss", "gamlss.dist", "lmtest", "nortest", "survival"))
```

They were tested with R 4.5.3. Applications 1 and 2 run in seconds, and
Applications 3 and 4 take a few minutes because of the model selection and
of the generalized Cook distance, which refits each model without each
observation.
