# Application 1: time to pain relief, in minutes, of 20 patients who received
# an analgesic (Gross and Clark, 1975, p. 105). QEAkash and five competing
# distributions, all parameterized by the median (tau = 0.5).
# Run from this folder: Rscript Application_1_Analgesic.R

source(file.path("Functions", "application_functions.R"))
tau <- 0.5
y <- read.csv(file.path("Data", "analgesic.csv"))$time_min
stopifnot(length(y) == 20)

cat("--- Descriptive statistics (minutes) ---\n")
print(round(describe(y), 4))

# Starting values and optim methods of goodness.fit. SANN is stochastic,
# hence the seed before each fit.
config <- list(QEAKASH = list(c(0.5, 6), "BFGS"), LNORM = list(c(3, 2), "BFGS"),
               WEIBULL = list(c(3, 2), "SANN"), GOMPERTZ = list(c(3, 2), "SANN"),
               CHEN = list(c(3, 2), "SANN"), EXPPOWER = list(c(3, 2), "SANN"))
fits <- do.call(rbind, lapply(names(config), function(f) {
  set.seed(2026)
  suppressWarnings(gof_fit(f, y, config[[f]][[1]], config[[f]][[2]]))
}))
cat("\n--- Maximum likelihood estimates (SE), goodness-of-fit statistics and criteria ---\n")
print(format(fits[order(fits$W), ], digits = 4), row.names = FALSE)
