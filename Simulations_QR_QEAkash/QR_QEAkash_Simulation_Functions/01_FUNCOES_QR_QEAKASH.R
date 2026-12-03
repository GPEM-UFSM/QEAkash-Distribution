# QR-QEAkash regression: design matrices, right censoring and the user-level
# fitting function. For a fixed quantile level tau,
#   log(mu_tau,t) = x1t' beta1,  log(sigma_t) = x2t' beta2.
# The likelihood, score, data generation and estimation are those of
# Simulations_QEAkash/QEAkash_Simulation_Functions/01_FUNCOES_QEAKASH.R,
# sourced below. Sourcing this file only defines functions.

local({
  here <- (function() {
    for (i in rev(seq_len(sys.nframe()))) {
      of <- sys.frame(i)$ofile
      if (!is.null(of)) return(dirname(normalizePath(of)))
    }
    f <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    if (length(f)) return(dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", f[1]), fixed = TRUE))))
    normalizePath(getwd())
  })()
  core <- file.path(here, "..", "..", "Simulations_QEAkash", "QEAkash_Simulation_Functions", "01_FUNCOES_QEAKASH.R")
  sys.source(normalizePath(core), envir = globalenv())
})

# Fixed design: intercept plus k1 (in X1) and k2 (in X2) independent U(0,1)
# columns, generated once with the given seed.
qe_design <- function(seed, n, k1, k2) {
  set.seed(seed)
  U <- matrix(runif(n * (k1 + k2)), nrow = n)
  list(X1 = cbind(1, U[, seq_len(k1), drop = FALSE]),
       X2 = cbind(1, U[, k1 + seq_len(k2), drop = FALSE]))
}

# Upper limit nu of C ~ U(0, nu) for a target censoring proportion: the mean
# over the n rows of P(C_t < T_t) = E[min(T_t, nu)]/nu equals the target,
# computed from m failure times generated with a fixed seed.
qe_calibrate_nu <- function(mu_t, s_t, tau, target, m = 2e5, seed = 7) {
  if (target == 0) return(Inf)
  set.seed(seed)
  i <- rep_len(seq_along(mu_t), m)
  Tt <- qe_generate(runif(m), mu_t[i], s_t[i], tau)
  uniroot(function(nu) mean(pmin(Tt, nu)) / nu - target, c(min(Tt) / 2, 1e3 * max(Tt)), tol = 1e-10)$root
}

# Attempt k of a regression configuration (fixed design): estimates,
# standard errors, coverage of the 95% Wald intervals, censoring proportion
# and failure code.
qe_attempt_regression <- function(k, cfg) {
  set.seed(cfg$base + k)
  Tt <- qe_generate(runif(cfg$n), cfg$mu_t, cfg$s_t, cfg$tau)
  C  <- if (is.finite(cfg$nu)) runif(cfg$n, 0, cfg$nu) else rep(Inf, cfg$n)
  y  <- pmin(Tt, C); d <- as.integer(Tt <= C)
  f  <- qe_safe(qe_fit(y, d, cfg$X1, cfg$X2, cfg$tau, cfg$P1, cfg$P2))
  p  <- length(cfg$beta)
  if (f$code != 0L) return(c(rep(NA_real_, 3 * p), 1 - mean(d), f$code))
  c(f$th, f$se, as.numeric(abs(f$th - cfg$beta) <= qnorm(0.975) * f$se), 1 - mean(d), 0)
}

# Maximum likelihood fit of a QR-QEAkash model, with or without right
# censoring. y: positive responses; delta: 1 for failures and 0 for
# right-censored observations; X1, X2: design matrices of log(mu_tau) and
# log(sigma), with a column of ones for the intercepts. Returns NULL when the
# fit fails.
qr_qeakash_fit <- function(y, delta = rep(1, length(y)), X1, X2, tau = 0.5) {
  X1 <- as.matrix(X1); X2 <- as.matrix(X2)
  stopifnot(length(y) == nrow(X1), nrow(X1) == nrow(X2), length(delta) == length(y),
            all(delta %in% c(0, 1)), all(is.finite(y) & y > 0), tau > 0, tau < 1)
  P1 <- qe_standardize(X1); P2 <- qe_standardize(X2)
  if (is.null(P1) || is.null(P2)) return(NULL)
  f <- qe_safe(qe_fit(y, delta, X1, X2, tau, P1, P2))
  if (f$code != 0L) return(NULL)
  nm1 <- colnames(X1); nm2 <- colnames(X2)
  if (is.null(nm1)) nm1 <- paste0("x", seq_len(ncol(X1)) - 1)
  if (is.null(nm2)) nm2 <- paste0("x", seq_len(ncol(X2)) - 1)
  nm <- c(paste0("mu:", nm1), paste0("sigma:", nm2))
  V <- f$vcov; dimnames(V) <- list(nm, nm)
  list(coefficients = setNames(f$th, nm), se = setNames(f$se, nm), vcov = V,
       loglik = -qe_nll(f$th, y, delta, X1, X2, tau), n = length(y),
       censored = sum(delta == 0), tau = tau)
}
