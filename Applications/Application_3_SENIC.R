# Application 3: average length of stay, in days, of 113 hospitals of the
# SENIC project (Kutner et al., 2005, Appendix C.1). QR-QEAkash regression with
# tau = 0.1, 0.5 and 0.9, compared at tau = 0.5 with the log-logistic, Burr X,
# lognormal and Weibull regressions, all parameterized by the tau-quantile.
# Run from this folder: Rscript Application_3_SENIC.R

source(file.path("Functions", "application_functions.R"))
tau <- 0.5
raw <- read.table(file.path("Data", "senic.txt"), header = TRUE, comment.char = "#")
names(raw) <- c("hospital", "stay", "age", "infection", "culture", "xray", "beds", "school", "region",
                "patients", "nurses", "facilities")
stopifnot(nrow(raw) == 113, all(raw$hospital == 1:113))
data <- data.frame(y = raw$stay, d = 1L, age = raw$age, inf = raw$infection, cult = raw$culture,
                   xray = raw$xray / 100, school = factor(raw$school, levels = 2:1, labels = c("no", "yes")),
                   region = factor(raw$region, levels = 1:4, labels = c("NE", "NC", "S", "W")),
                   pat = raw$patients, beds = raw$beds, nurses = raw$nurses, serv = raw$facilities / 100)
n <- nrow(data)
mm <- function(v) model.matrix(if (length(v)) reformulate(v) else ~1, data)
fit <- function(fam, mu, sigma, se = TRUE) fit_model(fam, mm(mu), mm(sigma), data$y, data$d, se = se)

cat("--- Descriptive statistics ---\n")
print(round(rbind(stay = describe(data$y),
                  t(sapply(split(data$y, data$region), describe)),
                  age = describe(data$age), infection = describe(data$inf), patients = describe(data$pat)), 3))

cat("\n--- Variance inflation factors ---\n")
all_cov <- c("age", "inf", "cult", "xray", "school", "region", "pat", "beds", "nurses", "serv")
numeric_cov <- c("age", "inf", "cult", "xray", "pat", "beds", "nurses", "serv")
print(round(vif(mm(all_cov))[numeric_cov], 3))
candidates <- setdiff(all_cov, c("beds", "nurses"))
print(round(vif(mm(candidates))[setdiff(numeric_cov, c("beds", "nurses"))], 3))

cat("\n--- Backward elimination by BIC in the predictor of mu (QEAkash, tau = 0.5) ---\n")
bic <- function(f) -2 * f$ll + f$p * log(n)
current <- candidates; m <- fit("QEAKASH", current, character(0), se = FALSE)
cat(sprintf("start: BIC = %.3f\n", bic(m)))
repeat {
  b <- sapply(current, function(v) bic(fit("QEAKASH", setdiff(current, v), character(0), se = FALSE)))
  if (min(b) >= bic(m)) break
  out <- names(which.min(b)); current <- setdiff(current, out); m <- fit("QEAKASH", current, character(0), se = FALSE)
  cat(sprintf("remove %-6s BIC = %.3f\n", out, bic(m)))
}
MU <- current; SIGMA <- "region"
f1 <- fit("QEAKASH", MU, SIGMA, se = FALSE)
lr <- 2 * (f1$ll - m$ll)
cat(sprintf("LR test, sigma constant vs sigma ~ region: LR = %.3f, df = 3, p = %.4f\n", lr, pchisq(lr, 3, lower.tail = FALSE)))
print(round(vif(mm(MU))[c("age", "inf", "pat")], 3))

cat("\n--- QR-QEAkash for tau = 0.1, 0.5 and 0.9 ---\n")
X1 <- mm(MU); X2 <- mm(SIGMA)
qe <- list()
for (t in c(0.1, 0.5, 0.9)) {
  tau <- t; qe[[as.character(t)]] <- fit("QEAKASH", MU, SIGMA)
  cat(sprintf("\ntau = %.1f: logLik = %.5f\n", t, qe[[as.character(t)]]$ll))
  print(signif(wald(qe[[as.character(t)]]), 5))
}
tau <- 0.5

cat("\n--- Model comparison (tau = 0.5) ---\n")
fams <- c("QEAKASH", "LLOGIS", "BURRX", "LNORM", "WEIBULL")
v <- uniform_draws(n, 1)[, 1]
models <- lapply(setNames(fams, fams), function(f) if (f == "QEAKASH") qe[["0.5"]] else fit(f, MU, SIGMA))
comparison <- t(sapply(fams, function(f) {
  f0 <- fit(f, character(0), character(0), se = FALSE)
  c(criteria(models[[f]], f0, n), residual_tests(quantile_residuals(models[[f]]$Fy, data$d, v)))
}))
print(signif(comparison[order(comparison[, "AIC"]), ], 5))

cat("\n--- Quantile residuals of the QR-QEAkash ---\n")
for (k in names(qe)) {
  r <- quantile_residuals(qe[[k]]$Fy, data$d, v)
  cat(sprintf("tau = %s: mean %.4f, variance %.4f, |r| > 2: %d\n", k, mean(r), var(r), sum(abs(r) > 2)))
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
