# Application 2: waiting times of 100 bank customers (Ghitany, Atieh and
# Nadarajah, 2008), recorded in minutes and analyzed in hours. QEAkash and
# six competing distributions, all parameterized by the median (tau = 0.5).
# Run from this folder: Rscript Application_2_Waiting_Time.R

source(file.path("Functions", "application_functions.R"))
tau <- 0.5
y <- read.csv(file.path("Data", "waiting_time.csv"))$time_min / 60
stopifnot(length(y) == 100)

cat("--- Descriptive statistics (hours) ---\n")
print(round(describe(y), 4))

# goodness.fit (BFGS, Nelder-Mead if BFGS fails) started at the gamlss estimate
fams <- c("QEAKASH", "BURRXII", "WEIBULL", "GOMPERTZ", "CHEN", "EXPPOWER", "LFR")
fits <- do.call(rbind, lapply(fams, function(f) {
  s0 <- gamlss_start(f, y)
  for (m in c("BFGS", "Nelder-Mead")) {
    g <- suppressWarnings(try(gof_fit(f, y, s0, m), silent = TRUE))
    if (!inherits(g, "try-error") && all(is.finite(c(g$se_mu, g$se_sigma)))) break
  }
  g
}))
cat("\n--- Maximum likelihood estimates (SE), goodness-of-fit statistics and criteria ---\n")
print(format(fits[order(fits$AIC), ], digits = 5), row.names = FALSE)
