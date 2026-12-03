# QEAkash distribution: data generation, log-likelihood, score, maximum
# likelihood estimation and the Monte Carlo loop shared by the distribution
# and regression studies. For a fixed quantile level tau,
#   G(y) = F(y; sigma)^alpha,  alpha = log(tau) / log F(mu_tau; sigma),
#   F(y; sigma) = 1 - [1 + sigma y (sigma y + 2)/(sigma^2 + 2)] exp(-sigma y).
# Failures (d = 1) contribute log g(y) and right-censored observations
# (d = 0) contribute log(1 - G(y)) to the log-likelihood.
# Sourcing this file only defines functions.

RNGkind("Mersenne-Twister", "Inversion", "Rejection")

qe_lse <- function(a, b) { m <- pmax(a, b); m + log1p(exp(-abs(a - b))) }

# log(-log F(x; sigma)), with F written as the mixture
# sigma^2/(sigma^2+2) Exp(sigma) + 2/(sigma^2+2) Gamma(3, sigma); accurate
# when F is close to zero and to one.
qe_lmlF <- function(x, s) {
  u <- s * x; ls2 <- 2 * log(s); lc <- log(s^2 + 2)
  lS <- qe_lse(ls2 - u, log(2) + pgamma(u, 3, lower.tail = FALSE, log.p = TRUE)) - lc
  lF <- qe_lse(ls2 + pgamma(u, 1, log.p = TRUE), log(2) + pgamma(u, 3, log.p = TRUE)) - lc
  i <- lS < log(0.5); out <- numeric(length(lS))
  out[!i] <- log(-lF[!i]); out[i] <- log(-log1p(-exp(lS[i])))
  j <- lS < -700; out[j] <- lS[j]
  out
}
qe_ltau <- function(tau) log(-log(tau))
qe_alpha <- function(mu, s, tau) exp(qe_ltau(tau) - qe_lmlF(mu, s))

qe_loglik_obs <- function(y, d, mu, s, tau) {
  lmy <- qe_lmlF(y, s)
  la  <- qe_ltau(tau) - qe_lmlF(mu, s)                  # log(alpha)
  A   <- -exp(la + lmy)                                 # log G(y)
  lf  <- 3 * log(s) - log(s^2 + 2) + log1p(y^2) - s * y # log f(y; sigma)
  ifelse(d == 1, la + lf + A + exp(lmy), log(-expm1(A)))
}

# Inverse transform sampling: log(-log F(T)) = log(-log U) - log(alpha),
# solved by bisection in log(T).
qe_generate <- function(u, mu, s, tau) {
  n <- length(u); s <- rep_len(s, n); mu <- rep_len(mu, n)
  target <- log(-log(u)) - (qe_ltau(tau) - qe_lmlF(mu, s))
  lo <- rep(-200, n); hi <- log(mu) + 1
  repeat { k <- qe_lmlF(exp(lo), s) <= target; if (!any(k)) break; lo[k] <- pmax(lo[k] * 1.5, -740) }
  repeat { k <- qe_lmlF(exp(hi), s) > target;  if (!any(k)) break; hi[k] <- hi[k] + 2 }
  for (it in 1:90) {
    md <- (lo + hi) / 2; k <- qe_lmlF(exp(md), s) > target
    lo[k] <- md[k]; hi[!k] <- md[!k]
  }
  exp((lo + hi) / 2)
}

# Derivatives of L = log(-log F(x; s)) in x and in s.
qe_dL <- function(x, s, L) {
  lc <- log(s^2 + 2); lF <- -exp(L)
  lf  <- 3 * log(s) - lc + log1p(x^2) - s * x
  lFs <- 2 * log(s) + log(x) - s * x + log(s^2 + 6 + (s^2 + 2) * x^2 + 2 * s * x) - 2 * lc
  list(x = -exp(lf - lF - L), s = -exp(lFs - lF - L))
}

# Score of each observation in eta1 = log(mu) and eta2 = log(sigma).
qe_score_obs <- function(y, d, mu, s, tau) {
  Ly <- qe_lmlF(y, s); Lm <- qe_lmlF(mu, s)
  lA <- qe_ltau(tau) - Lm + Ly; mA <- exp(lA); A <- -mA
  dy <- qe_dL(y, s, Ly); dm <- qe_dL(mu, s, Lm)
  am <- -dm$x * mu
  # weight of censored observations, kept finite when G(y) underflows
  w  <- exp(lA - ifelse(mA > 30, mA + log1p(-exp(-mA)), log(expm1(mA))))
  u1 <- ifelse(d == 1, am * (1 + A), w * am)
  us <- ifelse(d == 1, -dm$s + 3 / s - 2 * s / (s^2 + 2) - y + A * (dy$s - dm$s) + exp(Ly) * dy$s,
               w * (dy$s - dm$s))
  cbind(u1, us * s)
}

qe_nll <- function(th, y, d, X1, X2, tau) {
  p1 <- ncol(X1)
  mu <- exp(drop(X1 %*% th[1:p1])); s <- exp(drop(X2 %*% th[-(1:p1)]))
  v <- qe_loglik_obs(y, d, mu, s, tau)
  if (!all(is.finite(v))) return(1e100)
  -sum(v)
}
qe_gr_nll <- function(th, y, d, X1, X2, tau) {
  p1 <- ncol(X1)
  mu <- exp(drop(X1 %*% th[1:p1])); s <- exp(drop(X2 %*% th[-(1:p1)]))
  u <- qe_score_obs(y, d, mu, s, tau)
  -c(crossprod(X1, u[, 1]), crossprod(X2, u[, 2]))
}

# Internal standardization of the covariates (Z = X M, beta = M gamma).
qe_standardize <- function(X) {
  p <- ncol(X); M <- diag(p)
  if (p > 1) {
    m <- colMeans(X[, -1, drop = FALSE]); dp <- apply(X[, -1, drop = FALSE], 2, sd)
    if (any(!is.finite(dp) | dp == 0)) return(NULL)
    M[1, -1] <- -m / dp; M[cbind(2:p, 2:p)] <- 1 / dp
  }
  list(Z = X %*% M, M = M)
}

# Maximum likelihood fit. nlminb (quasi-Newton) with the analytic score,
# started at log(sample quantile of order tau) for the intercept of
# log(mu_tau), at a profile search for the intercept of log(sigma) and at
# zero for the slopes; up to two restarts; then up to three Newton-Raphson
# iterations with the observed information (numerical Jacobian of the
# score). Returns code 0 with the estimates and standard errors, or the
# cause of failure: 1 (optimizer), 2 (observed information not finite or
# not positive definite), 3 (g' H^{-1} g > 1e-6).
qe_fit <- function(y, d, X1, X2, tau, P1 = qe_standardize(X1), P2 = qe_standardize(X2)) {
  Z1 <- P1$Z; Z2 <- P2$Z; p1 <- ncol(Z1); p2 <- ncol(Z2)
  f <- function(t) qe_nll(t, y, d, Z1, Z2, tau)
  g <- function(t) { v <- qe_gr_nll(t, y, d, Z1, Z2, tau); if (all(is.finite(v))) v else rep(1e10, length(v)) }
  g1 <- c(log(quantile(y, tau, names = FALSE)), rep(0, p1 - 1))
  profile <- function(l) f(c(g1, l, rep(0, p2 - 1)))
  grid <- seq(-12, 6, by = 1)
  l0 <- grid[which.min(vapply(grid, profile, numeric(1)))]
  l0 <- optimize(profile, l0 + c(-1, 1))$minimum
  ctl <- list(iter.max = 1000, eval.max = 2000)
  o <- tryCatch(nlminb(c(g1, l0, rep(0, p2 - 1)), f, g, control = ctl), error = function(e) NULL)
  for (k in 1:2) if (!is.null(o) && o$convergence != 0)
    o <- tryCatch(nlminb(o$par, f, g, control = ctl), error = function(e) NULL)
  if (is.null(o) || o$convergence != 0 || !is.finite(o$objective) || o$objective >= 1e99)
    return(list(code = 1L))
  th <- o$par
  for (k in 1:4) {
    H <- tryCatch(numDeriv::jacobian(g, th), error = function(e) NULL)
    if (is.null(H) || any(!is.finite(H))) return(list(code = 2L))
    H <- (H + t(H)) / 2
    if (min(eigen(H, symmetric = TRUE, only.values = TRUE)$values) <= 0) return(list(code = 2L))
    gg <- g(th); step <- solve(H, gg); dec <- sum(gg * step)
    if (dec < 1e-10 || k == 4) break
    new <- th - step
    if (f(new) <= f(th)) th <- new else break
  }
  if (!is.finite(dec) || dec > 1e-6) return(list(code = 3L))
  M <- matrix(0, p1 + p2, p1 + p2); M[1:p1, 1:p1] <- P1$M; M[-(1:p1), -(1:p1)] <- P2$M
  V <- M %*% solve(H) %*% t(M)
  list(code = 0L, th = drop(M %*% th), se = sqrt(diag(V)), vcov = V)
}
qe_safe <- function(expr) tryCatch(expr, error = function(e) list(code = 1L))

# Attempt k of a distribution configuration: estimates, standard errors (on
# the log scale), coverage of the 95% Wald intervals and failure code.
qe_attempt_distribution <- function(k, cfg) {
  set.seed(cfg$base + k)
  y <- qe_generate(runif(cfg$n), cfg$mu, cfg$sigma, cfg$tau); one <- matrix(1, cfg$n, 1)
  f <- qe_safe(qe_fit(y, rep(1, cfg$n), one, one, cfg$tau))
  if (f$code != 0L) return(c(rep(NA_real_, 6), f$code))
  c(exp(f$th), f$se, as.numeric(abs(f$th - log(c(cfg$mu, cfg$sigma))) <= qnorm(0.975) * f$se), 0)
}

# Seed code of a configuration: c = 1000 id + 10 j + i (j indexes tau and i
# indexes n). Attempt k uses set.seed(1e5 c + k).
qe_config_code <- function(id, j, i) 1000 * id + 10 * j + i

# Runs attempts k = 1, 2, ... of one configuration until B valid fits (or
# max_attempts) and keeps the first B valid ones in the order of k. A failed
# attempt is replaced by the next one. `cl` is a parallel cluster or NULL.
qe_run_configuration <- function(cfg, attempt, columns, B, max_attempts = 3 * B, cl = NULL) {
  run <- function(ks) if (is.null(cl)) lapply(ks, attempt, cfg = cfg) else
    parallel::parLapply(cl, ks, attempt, cfg = cfg)
  batches <- list(); done <- 0; valid <- 0; size <- B
  while (valid < B && done < max_attempts) {
    ks <- seq(done + 1, min(done + size, max_attempts))
    out <- do.call(rbind, run(ks))
    batches[[length(batches) + 1]] <- out; done <- max(ks)
    valid <- valid + sum(out[, ncol(out)] == 0)
    size <- ceiling(1.2 * (B - valid)) + 20
  }
  all <- do.call(rbind, batches); colnames(all) <- c(columns, "code")
  ok <- which(all[, "code"] == 0)
  last <- if (length(ok) >= B) ok[B] else done
  used <- all[seq_len(last), , drop = FALSE]
  code <- used[, "code"]
  list(estimates = data.frame(attempt = which(code == 0), used[code == 0, columns, drop = FALSE],
                              row.names = NULL),
       replications = sum(code == 0), attempts = last, discarded = sum(code != 0),
       causes = c(f_OT = sum(code == 1), f_HN = sum(code == 2), f_CV = sum(code == 3)),
       discarded_attempts = which(code != 0), discarded_causes = as.integer(code[code != 0]))
}
