# Application 4: survival time, in days, of the 312 randomized patients of the
# Mayo Clinic trial in primary biliary cirrhosis (Dickson et al., 1989; first
# 312 rows of survival::pbc). Death is the event, and transplantation and end
# of follow-up are right censored. QR-QEAkash regression with tau = 0.1, 0.5
# and 0.9, compared at tau = 0.5 with the Burr X, log-logistic, lognormal and
# Weibull regressions, all parameterized by the tau-quantile.
# Run from this folder: Rscript Application_4_PBC.R

source(file.path("Functions", "application_functions.R"))
tau <- 0.5
pbc <- read.csv(file.path("Data", "pbc.csv"))
stopifnot(nrow(pbc) == 312, sum(pbc$status == 2) == 125)
data <- data.frame(y = pbc$time, d = as.integer(pbc$status == 2), age = pbc$age, lbili = log(pbc$bili),
                   lalb = log(pbc$albumin), edema = pbc$edema, lprot = log(pbc$protime))
n <- nrow(data)
mm <- function(v) model.matrix(if (length(v)) reformulate(v) else ~1, data)
fit <- function(fam, mu, sigma, se = TRUE) fit_model(fam, mm(mu), mm(sigma), data$y, data$d, se = se)

cat("--- Descriptive statistics ---\n")
cat(sprintf("deaths %d, alive %d, transplants %d, censored %.1f%%\n", sum(pbc$status == 2), sum(pbc$status == 0),
            sum(pbc$status == 1), 100 * mean(data$d == 0)))
km <- survival::survfit(survival::Surv(y, d) ~ 1, data = data)
cat(sprintf("Kaplan-Meier median %g days | S(5 years) = %.3f | S(10 years) = %.3f\n", summary(km)$table[["median"]],
            summary(km, times = 1826.25)$surv, summary(km, times = 3652.5)$surv))
print(round(rbind(time_death = describe(data$y[data$d == 1]), time_censored = describe(data$y[data$d == 0]),
                  age = describe(pbc$age), bilirubin = describe(pbc$bili),
                  albumin = describe(pbc$albumin), prothrombin = describe(pbc$protime)), 3))
print(table(edema = pbc$edema))

MU <- c("age", "lbili", "lalb", "edema", "lprot"); SIGMA <- c("lbili", "lalb")
cat("\n--- Variance inflation factors ---\n")
print(round(vif(mm(MU)), 3))

cat("\n--- Likelihood ratio tests (QEAkash, tau = 0.5) ---\n")
full <- fit("QEAKASH", MU, SIGMA, se = FALSE)
lr <- function(label, m) {
  s <- 2 * abs(full$ll - m$ll); df <- abs(full$p - m$p)
  cat(sprintf("%-22s LR = %7.3f, df = %d, p = %.3g\n", label, s, df, pchisq(s, df, lower.tail = FALSE)))
}
lr("sigma constant", fit("QEAKASH", MU, character(0), se = FALSE))
for (v in SIGMA) lr(paste("sigma without", v), fit("QEAKASH", MU, setdiff(SIGMA, v), se = FALSE))
for (v in setdiff(MU, SIGMA)) lr(paste("sigma with", v), fit("QEAKASH", MU, c(SIGMA, v), se = FALSE))
for (v in MU) lr(paste("mu without", v), fit("QEAKASH", setdiff(MU, v), SIGMA, se = FALSE))

cat("\n--- QR-QEAkash for tau = 0.1, 0.5 and 0.9 ---\n")
X1 <- mm(MU); X2 <- mm(SIGMA)
qe <- list()
for (t in c(0.1, 0.5, 0.9)) {
  tau <- t; qe[[as.character(t)]] <- fit("QEAKASH", MU, SIGMA)
  cat(sprintf("\ntau = %.1f: logLik = %.5f\n", t, qe[[as.character(t)]]$ll))
  print(signif(wald(qe[[as.character(t)]]), 5))
}
tau <- 0.5

cat("\n--- Model comparison (tau = 0.5; residual tests on the first of 1000 draws) ---\n")
fams <- c("QEAKASH", "BURRX", "LLOGIS", "LNORM", "WEIBULL")
V <- uniform_draws(n, 1000)
models <- lapply(setNames(fams, fams), function(f) if (f == "QEAKASH") qe[["0.5"]] else fit(f, MU, SIGMA))
draw_tests <- function(m) t(apply(V, 2, function(v) residual_tests(quantile_residuals(m$Fy, data$d, v))))
comparison <- t(sapply(fams, function(f) {
  f0 <- fit(f, character(0), character(0), se = FALSE)
  c(criteria(models[[f]], f0, n), residual_tests(quantile_residuals(models[[f]]$Fy, data$d, V[, 1])))
}))
print(signif(comparison[order(comparison[, "AIC"]), ], 5))
cat("\nProportion of the 1000 draws with p > 0.05\n")
print(round(t(sapply(models, function(m) {
  P <- draw_tests(m)
  c(colMeans(P > 0.05), SW_AD_KS = mean(apply(P[, c("SW", "AD", "KS")] > 0.05, 1, all)))
})), 3))

cat("\n--- Fitted median and survival at 5 and 10 years (tau = 0.5) ---\n")
th <- qe[["0.5"]]$par
profiles <- expand.grid(bilirubin = c(1, 3, 10), edema = c(0, 1))
print(round(cbind(profiles, t(mapply(function(b, e) {
  x1 <- c(1, median(pbc$age), log(b), log(median(pbc$albumin)), e, log(median(pbc$protime)))
  x2 <- c(1, log(b), log(median(pbc$albumin)))
  mu <- exp(sum(x1 * th[1:6])); s <- exp(sum(x2 * th[7:9]))
  c(median = mu, S5 = pqeakash(1826.25, mu, s, tau, FALSE), S10 = pqeakash(3652.5, mu, s, tau, FALSE))
}, profiles$bilirubin, profiles$edema))), 3))

cat("\n--- Quantile residuals of the QR-QEAkash (first draw) ---\n")
for (k in names(qe)) {
  r <- quantile_residuals(qe[[k]]$Fy, data$d, V[, 1]); P <- draw_tests(qe[[k]])
  cat(sprintf("tau = %s: mean %.4f, variance %.4f, |r| > 2: %d | draws with SW, AD and KS p > 0.05: %.3f\n", k,
              mean(r), var(r), sum(abs(r) > 2), mean(apply(P[, c("SW", "AD", "KS")] > 0.05, 1, all))))
  print(round(residual_tests(r), 4))
}

cat("\n--- Generalized Cook's distance ---\n")
for (k in names(qe)) {
  tau <- as.numeric(k)
  print_cook(cook_distance(qe[[k]], X1, X2, data$y, data$d), tau)
}
tau <- 0.5

cat("\n--- Competing regressions (tau = 0.5) ---\n")
for (f in fams[-1]) { cat("\n", f, "\n"); print(signif(wald(models[[f]]), 5)) }
