# Functions shared by the four applications. All distributions are
# parameterized by the quantile mu of order tau (the global `tau`) and a
# second parameter sigma.

# ---------------------------------------------------------------- QEAkash
akash_G <- function(x, sigma) {
  u  <- sigma * x * (sigma * x + 2) / (sigma^2 + 2)
  ue <- ifelse(sigma * x > 745, 0, u * exp(-sigma * x))
  -expm1(-sigma * x) - ue
}
akash_g <- function(x, sigma) sigma^3 / (sigma^2 + 2) * (1 + x^2) * exp(-sigma * x)
qeakash_alpha <- function(mu, sigma, tau) log(tau) / log(akash_G(mu, sigma))
dqeakash <- function(y, mu, sigma, tau, log = FALSE) {
  a <- qeakash_alpha(mu, sigma, tau)
  fy <- a * akash_g(y, sigma) * akash_G(y, sigma)^(a - 1)
  if (log) base::log(fy) else fy
}
pqeakash <- function(q, mu, sigma, tau, lower.tail = TRUE) {
  Fy <- tau^(log(akash_G(q, sigma)) / log(akash_G(mu, sigma)))
  if (lower.tail) Fy else 1 - Fy
}
qqeakash <- function(p, mu, sigma, tau) vapply(p, function(pi) {
  target <- akash_G(mu, sigma)^(log(pi) / log(tau)); upper <- mu + 1
  while (akash_G(upper, sigma) < target) upper <- upper * 2
  uniroot(function(x) akash_G(x, sigma) - target, lower = 0, upper = upper, tol = 1e-12)$root
}, numeric(1))
hqeakash <- function(x, mu, sigma, tau) dqeakash(x, mu, sigma, tau) / pqeakash(x, mu, sigma, tau, FALSE)
# log G of the Akash distribution, stable near zero and in the upper tail
akash_logG <- function(x, sigma) {
  sx <- sigma * x
  l0 <- log1p(sx * (sx + 2) / (sigma^2 + 2)) - sx
  Gm <- (sigma^2 * (-expm1(-sx)) + 2 * pgamma(sx, 3)) / (sigma^2 + 2)
  ifelse(l0 < -0.7, log1p(-exp(l0)), log(Gm))
}

# --------------------------------------- distributions of Applications 1 and 2
DENS <- list(
  QEAKASH  = function(x, mu, s) dqeakash(x, mu, s, tau),
  BURRXII  = function(x, mu, s) { a <- -log(1 - tau) / log(mu^s + 1); a * s * x^(s - 1) * (x^s + 1)^(-a - 1) },
  WEIBULL  = function(x, mu, s) { lam <- mu / (-log(1 - tau))^(1 / s); (s / lam) * (x / lam)^(s - 1) * exp(-(x / lam)^s) },
  GOMPERTZ = function(x, mu, s) { m0 <- (-s * log(1 - tau)) / (exp(s * mu) - 1); m0 * exp(s * x - (m0 * (exp(s * x) - 1)) / s) },
  CHEN     = function(x, mu, s) { m0 <- log(1 - tau) / (1 - exp(mu^s)); m0 * s * x^(s - 1) * exp(m0 * (1 - exp(x^s)) + x^s) },
  EXPPOWER = function(x, mu, s) {
    lam <- mu / log(1 - log(1 - tau))^(1 / s)
    ((exp(1) * s) / lam^s) * x^(s - 1) * exp((x / lam)^s) * exp(-exp((x / lam)^s)) },
  LFR      = function(x, mu, s) { m0 <- (-log(1 - tau) - (s * mu^2) / 2) / mu; (s * x + m0) * exp(-(s * x^2) / 2 - m0 * x) },
  LNORM    = function(x, mu, s) dlnorm(x, log(mu) - s * qnorm(tau), s))
CDF <- list(
  QEAKASH  = function(q, mu, s) pqeakash(q, mu, s, tau),
  BURRXII  = function(q, mu, s) { a <- -log(1 - tau) / log(mu^s + 1); 1 - 1 / (q^s + 1)^a },
  WEIBULL  = function(q, mu, s) 1 - exp(-(-log(1 - tau)) * (q / mu)^s),
  GOMPERTZ = function(q, mu, s) { m0 <- (-s * log(1 - tau)) / (exp(s * mu) - 1); 1 - exp(-(m0 / s) * (exp(s * q) - 1)) },
  CHEN     = function(q, mu, s) { m0 <- log(1 - tau) / (1 - exp(mu^s)); 1 - exp(m0 * (1 - exp(q^s))) },
  EXPPOWER = function(q, mu, s) 1 - exp(1 - exp(log(1 - log(1 - tau)) * (q / mu)^s)),
  LFR      = function(q, mu, s) { m0 <- (-log(1 - tau) - s * mu^2 / 2) / mu; 1 - exp(-(s * q^2) / 2 - m0 * q) },
  LNORM    = function(q, mu, s) plnorm(q, log(mu) - s * qnorm(tau), s))

# (par, x) forms required by AdequacyModel::goodness.fit, par = c(mu, sigma)
skeleton_p <- function(x, lower.tail, calc) {
  r <- rep(NA_real_, length(x))
  r[is.infinite(x) & x > 0] <- if (lower.tail) 1 else 0
  r[x == 0] <- if (lower.tail) 0 else 1
  i <- is.finite(x) & x > 0
  if (any(i)) { cdf <- calc(x[i]); r[i] <- if (lower.tail) cdf else 1 - cdf }
  r
}
GOF <- lapply(setNames(names(DENS), names(DENS)), function(f) list(
  d = function(par, x, log = FALSE) { fy <- DENS[[f]](x, par[1], par[2]); if (log) base::log(fy) else fy },
  p = function(par, x, lower.tail = TRUE) skeleton_p(x, lower.tail, function(xi) CDF[[f]](xi, par[1], par[2]))))
GOF$QEAKASH$p <- function(par, x, lower.tail = TRUE) pqeakash(x, par[1], par[2], tau, lower.tail = lower.tail)
GOF$LNORM$d <- function(par, x, log = FALSE) dlnorm(x, base::log(par[1]) - par[2] * qnorm(tau), par[2], log = log)

gof_fit <- function(fam, y, starts, method) {
  g <- AdequacyModel::goodness.fit(pdf = GOF[[fam]]$d, cdf = GOF[[fam]]$p, data = y, starts = starts,
                                   method = method, domain = c(0, Inf), lim_inf = c(1e-6, 1e-6),
                                   lim_sup = c(Inf, Inf))
  data.frame(distribution = fam, mu = g$mle[1], se_mu = g$Erro[1], sigma = g$mle[2], se_sigma = g$Erro[2],
             W = g$W, A = g$A, KS = as.numeric(g$KS$statistic), KS_p = as.numeric(g$KS$p.value),
             AIC = g$AIC, BIC = g$BIC, HQIC = g$HQIC)
}

# gamlss families (log links) built from the log-density, with derivatives by D()
LOGPDF_EXPR <- list(
  QEAKASH = expression(
    log(log(tau) / log(1 - (1 + sigma*mu*(sigma*mu + 2)/(sigma^2 + 2)) * exp(-sigma*mu))) +
      3*log(sigma) - log(sigma^2 + 2) + log(1 + y^2) - sigma*y +
      (log(tau) / log(1 - (1 + sigma*mu*(sigma*mu + 2)/(sigma^2 + 2)) * exp(-sigma*mu)) - 1) *
      log(1 - (1 + sigma*y*(sigma*y + 2)/(sigma^2 + 2)) * exp(-sigma*y))),
  BURRXII = expression(
    log(-log(1 - tau) / log(mu^sigma + 1)) + log(sigma) + (sigma - 1) * log(y) -
      (-log(1 - tau) / log(mu^sigma + 1) + 1) * log(y^sigma + 1)),
  WEIBULL = expression(
    log(sigma) + log(-log(1 - tau)) - sigma * log(mu) + (sigma - 1) * log(y) - (-log(1 - tau)) * (y / mu)^sigma),
  GOMPERTZ = expression(
    log((-sigma * log(1 - tau)) / (exp(sigma * mu) - 1)) + sigma * y -
      (-log(1 - tau) * (exp(sigma * y) - 1)) / (exp(sigma * mu) - 1)),
  CHEN = expression(
    log(log(1 - tau) / (1 - exp(mu^sigma))) + log(sigma) + (sigma - 1) * log(y) +
      (log(1 - tau) / (1 - exp(mu^sigma))) * (1 - exp(y^sigma)) + y^sigma),
  EXPPOWER = expression(
    1 + log(sigma) + log(log(1 - log(1 - tau))) - sigma * log(mu) + (sigma - 1) * log(y) +
      log(1 - log(1 - tau)) * (y / mu)^sigma - exp(log(1 - log(1 - tau)) * (y / mu)^sigma)),
  LFR = expression(
    log(sigma * y + (-log(1 - tau) - (sigma * mu^2) / 2) / mu) - (sigma * y^2) / 2 -
      ((-log(1 - tau) - (sigma * mu^2) / 2) / mu) * y))
gamlss_family <- function(f) {
  l <- LOGPDF_EXPR[[f]][[1]]
  d1m <- D(l, "mu"); d1s <- D(l, "sigma")
  fn <- function(e) eval(substitute(function(y, mu, sigma) E, list(E = e)))
  neg <- function(e) substitute({ v <- E; ifelse(v < -1e-15, v, -1e-15) }, list(E = e))
  lk <- gamlss.dist::make.link.gamlss("log")
  structure(list(
    family = c(f, f), parameters = list(mu = TRUE, sigma = TRUE), nopar = 2, type = "Continuous",
    mu.link = "log", sigma.link = "log", mu.linkfun = lk$linkfun, sigma.linkfun = lk$linkfun,
    mu.linkinv = lk$linkinv, sigma.linkinv = lk$linkinv, mu.dr = lk$mu.eta, sigma.dr = lk$mu.eta,
    dldm = fn(d1m), d2ldm2 = fn(neg(D(d1m, "mu"))), dldd = fn(d1s), d2ldd2 = fn(neg(D(d1s, "sigma"))),
    d2ldmdd = fn(substitute({ v <- E; ifelse(is.na(v), 0, v) }, list(E = D(d1m, "sigma")))),
    G.dev.incr = eval(substitute(function(y, mu, sigma, w, ...) -2 * log(DENS[[F]](y, mu, sigma)), list(F = f))),
    rqres = as.expression(substitute(rqres(pfun = P, type = "Continuous", y = y, mu = mu, sigma = sigma),
                                     list(P = sprintf("function(q, mu, sigma) CDF[['%s']](q, mu, sigma)", f)))),
    mu.initial = expression(mu <- rep(quantile(y, probs = tau, names = FALSE), length(y))),
    sigma.initial = expression(sigma <- rep(1, length(y))),
    mu.valid = function(mu) all(mu > 0), sigma.valid = function(sigma) all(sigma > 0),
    y.valid = function(y) all(y > 0)), class = c("gamlss.family", "family"))
}
# Intercept-only gamlss fit (RS algorithm) from a grid of starting values of
# sigma, keeping the converged fit with the smallest AIC; returns c(mu, sigma)
gamlss_start <- function(f, y, grid = c(0.05, 0.1, 0.3, 0.5, 1, 2, 5, 10)) {
  fam <- gamlss_family(f); dat <- data.frame(y = y); best <- NULL
  mu0 <- rep(quantile(y, probs = tau, names = FALSE), length(y))
  for (s0 in grid) {
    m <- suppressWarnings(try(gamlss::gamlss(y ~ 1, sigma.formula = ~1, family = fam, data = dat, mu.start = mu0,
                                             sigma.start = rep(s0, length(y)),
                                             control = gamlss::gamlss.control(n.cyc = 300, trace = FALSE)),
                              silent = TRUE))
    if (!inherits(m, "try-error") && isTRUE(m$converged) && isTRUE(is.finite(m$aic)) &&
        (is.null(best) || m$aic < best$aic)) best <- m
  }
  unname(exp(c(coef(best, "mu"), coef(best, "sigma"))))
}

describe <- function(v) {
  m <- mean(v); s <- sd(v); q <- quantile(v, c(0.25, 0.5, 0.75), type = 7)
  c(n = length(v), min = min(v), Q1 = q[[1]], median = q[[2]], mean = m, Q3 = q[[3]], max = max(v),
    SD = s, CV = 100 * s / m, skewness = mean((v - m)^3) / s^3, kurtosis = mean((v - m)^4) / s^4 - 3)
}

# ---------------------------------------- regression: log f, log S and F
LOGPDF <- list(
  QEAKASH = function(y, mu, s) {
    a <- log(tau) / akash_logG(mu, s)
    log(a) + 3 * log(s) - log(s^2 + 2) + log1p(y^2) - s * y + (a - 1) * akash_logG(y, s) },
  BURRX = function(y, mu, s) {
    a <- log(tau) / log(-expm1(-(s * mu)^2))
    log(a) + log(2) + 2 * log(s) + log(y) - (s * y)^2 + (a - 1) * log(-expm1(-(s * y)^2)) },
  WEIBULL = function(y, mu, s)
    log(s) + log(-log(1 - tau)) - s * log(mu) + (s - 1) * log(y) - (-log(1 - tau)) * (y / mu)^s,
  LLOGIS = function(y, mu, s)
    log(s) + log(tau / (1 - tau)) + (s - 1) * log(y) - s * log(mu) - 2 * log(1 + (tau / (1 - tau)) * (y / mu)^s),
  LNORM = function(y, mu, s)
    -log(y) - log(s) - 0.5 * log(2 * pi) - (log(y) - log(mu) + s * qnorm(tau))^2 / (2 * s^2))
LOGCDF <- list(
  QEAKASH = function(q, mu, s) log(tau) / akash_logG(mu, s) * akash_logG(q, s),
  BURRX = function(q, mu, s) log(tau) / log(-expm1(-(s * mu)^2)) * log(-expm1(-(s * q)^2)),
  WEIBULL = function(q, mu, s) log(-expm1(log(1 - tau) * (q / mu)^s)),
  LLOGIS = function(q, mu, s) { u <- (tau / (1 - tau)) * (q / mu)^s; log(u) - log1p(u) },
  LNORM = function(q, mu, s) pnorm((log(q) - log(mu)) / s + qnorm(tau), log.p = TRUE))
LOGSURV <- list(
  QEAKASH = function(q, mu, s) log(-expm1(LOGCDF$QEAKASH(q, mu, s))),
  BURRX = function(q, mu, s) log(-expm1(LOGCDF$BURRX(q, mu, s))),
  WEIBULL = function(q, mu, s) log(1 - tau) * (q / mu)^s,
  LLOGIS = function(q, mu, s) -log1p((tau / (1 - tau)) * (q / mu)^s),
  LNORM = function(q, mu, s) pnorm((log(q) - log(mu)) / s + qnorm(tau), lower.tail = FALSE, log.p = TRUE))

nll_family <- function(fam, X1, X2, y, d) {
  p1 <- ncol(X1); i1 <- d == 1
  function(th) {
    mu <- exp(drop(X1 %*% th[1:p1])); s <- exp(drop(X2 %*% th[-(1:p1)]))
    v <- suppressWarnings(c(LOGPDF[[fam]](y[i1], mu[i1], s[i1]),
                            if (any(!i1)) LOGSURV[[fam]](y[!i1], mu[!i1], s[!i1])))
    if (any(!is.finite(v))) 1e100 else -sum(v)
  }
}

# Score and Hessian of the competing regressions: derivatives of log f
# (events) and log S (censored observations) by D(), with the chain rule of
# the log links
DERIV_EXPR <- list(
  BURRX = list(
    f = quote(log(log(tau) / log(-expm1(-(s * mu)^2))) + log(2) + 2 * log(s) + log(y) - (s * y)^2 +
                (log(tau) / log(-expm1(-(s * mu)^2)) - 1) * log(-expm1(-(s * y)^2))),
    S = quote(log(-expm1(log(tau) / log(-expm1(-(s * mu)^2)) * log(-expm1(-(s * y)^2)))))),
  WEIBULL = list(
    f = quote(log(s) + log(-log(1 - tau)) - s * log(mu) + (s - 1) * log(y) - (-log(1 - tau)) * (y / mu)^s),
    S = quote(log(1 - tau) * (y / mu)^s)),
  LLOGIS = list(
    f = quote(log(s) + log(tau / (1 - tau)) + (s - 1) * log(y) - s * log(mu) - 2 * log(1 + (tau / (1 - tau)) * (y / mu)^s)),
    S = quote(-log1p((tau / (1 - tau)) * (y / mu)^s))),
  LNORM = list(
    f = quote(-log(y) - log(s) - 0.5 * log(2 * pi) - (log(y) - log(mu) + s * zt)^2 / (2 * s^2)),
    S = quote(log(pnorm(-((log(y) - log(mu)) / s + zt))))))
score_hessian_family <- function(fam, th, X1, X2, y, d) {
  p1 <- ncol(X1); mu <- exp(drop(X1 %*% th[1:p1])); s <- exp(drop(X2 %*% th[-(1:p1)]))
  ev <- function(x) eval(x, list(y = y, mu = mu, s = s, tau = tau, zt = qnorm(tau)))
  parts <- lapply(DERIV_EXPR[[fam]], function(e) {
    dm <- D(e, "mu"); ds <- D(e, "s")
    list(um = ev(dm), us = ev(ds), hmm = ev(D(dm, "mu")), hms = ev(D(dm, "s")), hss = ev(D(ds, "s")))
  })
  pick <- function(k) ifelse(d == 1, parts$f[[k]], parts$S[[k]])
  um <- pick("um"); us <- pick("us")
  w11 <- mu^2 * pick("hmm") + mu * um; w12 <- mu * s * pick("hms"); w22 <- s^2 * pick("hss") + s * us
  list(U = c(crossprod(X1, mu * um), crossprod(X2, s * us)),
       H = rbind(cbind(crossprod(X1, w11 * X1), crossprod(X1, w12 * X2)),
                 cbind(crossprod(X2, w12 * X1), crossprod(X2, w22 * X2))))
}

# ------------------- QEAkash score and Hessian with right censoring (App. A)
logG_split <- function(x, s) {
  k <- max(length(x), length(s)); x <- rep_len(x, k); s <- rep_len(s, k); sx <- s * x
  out <- numeric(k); i <- sx > 1
  out[!i] <- log(akash_G(x[!i], s[!i]))
  out[i]  <- log1p(-(1 + sx[i] * (sx[i] + 2) / (s[i]^2 + 2)) * exp(-sx[i]))
  out
}
K_   <- function(x, s) (s^2 + 2) * (1 + x^2) + 2 * s * x + 4
Ks_  <- function(x, s) 2 * s * (1 + x^2) + 2 * x
Gs_  <- function(x, s) s^2 * x * K_(x, s) * exp(-s * x) / (s^2 + 2)^2
Gxx_ <- function(x, s) akash_g(x, s) * (2 * x / (1 + x^2) - s)
Gxs_ <- function(x, s) akash_g(x, s) * (3 / s - 2 * s / (s^2 + 2) - x)
Gss_ <- function(x, s) Gs_(x, s) * (2 / s - x + Ks_(x, s) / K_(x, s) - 4 * s / (s^2 + 2))
derivs <- function(y, d, mu, s) {
  Gm <- akash_G(mu, s); Gy <- akash_G(y, s)
  L <- logG_split(mu, s); M <- logG_split(y, s); A <- log(tau) / L; V <- 1 / A + M
  Lm <- akash_g(mu, s) / Gm; Ls <- Gs_(mu, s) / Gm
  Lmm <- Gxx_(mu, s) / Gm - Lm^2; Lms <- Gxs_(mu, s) / Gm - Lm * Ls; Lss <- Gss_(mu, s) / Gm - Ls^2
  Ms <- Gs_(y, s) / Gy; Mss <- Gss_(y, s) / Gy - Ms^2
  Am <- -A * Lm / L; As <- -A * Ls / L
  Amm <- A * (2 * Lm^2 / L^2 - Lmm / L); Ams <- A * (2 * Lm * Ls / L^2 - Lms / L); Ass <- A * (2 * Ls^2 / L^2 - Lss / L)
  u_m <- Am * V; u_s <- 3 / s - 2 * s / (s^2 + 2) - y + As * V + (A - 1) * Ms
  h_mm <- Amm * V - Am^2 / A^2
  h_ms <- Ams * V - Am * As / A^2 + Am * Ms
  h_ss <- -3 / s^2 + 2 * (s^2 - 2) / (s^2 + 2)^2 + Ass * V - As^2 / A^2 + 2 * As * Ms + (A - 1) * Mss
  P <- A * M; cc <- exp(P) / (-expm1(P))
  Pm <- Am * M; Ps <- As * M + A * Ms
  Pmm <- Amm * M; Pms <- Ams * M + Am * Ms; Pss <- Ass * M + 2 * As * Ms + A * Mss
  ev <- d == 1
  list(u_m = ifelse(ev, u_m, -cc * Pm), u_s = ifelse(ev, u_s, -cc * Ps),
       h_mm = ifelse(ev, h_mm, -cc * (1 + cc) * Pm^2 - cc * Pmm),
       h_ms = ifelse(ev, h_ms, -cc * (1 + cc) * Pm * Ps - cc * Pms),
       h_ss = ifelse(ev, h_ss, -cc * (1 + cc) * Ps^2 - cc * Pss))
}
score_hessian <- function(th, X1, X2, y, d) {
  p1 <- ncol(X1)
  mu <- exp(drop(X1 %*% th[1:p1])); s <- exp(drop(X2 %*% th[-(1:p1)]))
  dv <- derivs(y, d, mu, s)
  w11 <- mu^2 * dv$h_mm + mu * dv$u_m; w12 <- mu * s * dv$h_ms; w22 <- s^2 * dv$h_ss + s * dv$u_s
  list(U = c(crossprod(X1, mu * dv$u_m), crossprod(X2, s * dv$u_s)),
       H = rbind(cbind(crossprod(X1, w11 * X1), crossprod(X1, w12 * X2)),
                 cbind(crossprod(X2, w12 * X1), crossprod(X2, w22 * X2))))
}
loglik_qeakash <- function(th, X1, X2, y, d) {
  p1 <- ncol(X1)
  mu <- exp(drop(X1 %*% th[1:p1])); s <- exp(drop(X2 %*% th[-(1:p1)]))
  sum(ifelse(d == 1, dqeakash(y, mu, s, tau, log = TRUE), log(pqeakash(y, mu, s, tau, FALSE))))
}
# Newton-Raphson with the analytic Hessian, accepting steps that do not
# decrease the log-likelihood
newton <- function(th, X1, X2, y, d, fam = "QEAKASH", it = 30, tol = 1e-9) {
  loglik <- if (fam == "QEAKASH") function(b) loglik_qeakash(b, X1, X2, y, d) else {
    nll <- nll_family(fam, X1, X2, y, d); function(b) -nll(b) }
  uh_fun <- if (fam == "QEAKASH") function(b) score_hessian(b, X1, X2, y, d) else
    function(b) score_hessian_family(fam, b, X1, X2, y, d)
  l0 <- loglik(th)
  for (k in seq_len(it)) {
    uh <- uh_fun(th)
    if (max(abs(uh$U)) < tol) break
    step <- tryCatch(-solve(uh$H, uh$U), error = function(e) NULL)
    if (is.null(step)) break
    f <- 1
    repeat {
      l1 <- loglik(th + f * step)
      if (is.finite(l1) && l1 >= l0 - 1e-12) break
      f <- f / 2
      if (f < 1e-6) break
    }
    if (f < 1e-6) break
    th <- th + f * step; l0 <- l1
  }
  th
}

# ------------------------------------------------------- maximum likelihood
# nlminb from a grid of starting values of sigma, then BFGS and Newton-Raphson
# iterations with the analytic score and Hessian. Standard errors from the
# observed information.
fit_model <- function(fam, X1, X2, y, d, se = TRUE, grid = 10^seq(-12, 2, by = 0.5)) {
  p1 <- ncol(X1); nll <- nll_family(fam, X1, X2, y, d)
  b0 <- coef(lm.fit(X1, log(y))); b0[!is.finite(b0)] <- 0
  best <- NULL
  for (s0 in grid) {
    th0 <- unname(c(b0, log(s0), rep(0, ncol(X2) - 1)))
    if (nll(th0) >= 1e99) next
    o <- tryCatch(nlminb(th0, nll, control = list(iter.max = 500, eval.max = 1000)), error = function(e) NULL)
    if (!is.null(o) && is.finite(o$objective) && o$objective < 1e99 &&
        (is.null(best) || o$objective < best$objective)) best <- o
  }
  if (is.null(best)) return(NULL)
  o2 <- tryCatch(optim(best$par, nll, method = "BFGS", control = list(maxit = 2000, reltol = 1e-14)),
                 error = function(e) NULL)
  th <- if (!is.null(o2) && o2$value < best$objective) o2$par else best$par
  th <- newton(th, X1, X2, y, d, fam)
  names(th) <- c(paste0("mu:", colnames(X1)), paste0("sigma:", colnames(X2)))
  mu <- exp(drop(X1 %*% th[1:p1])); s <- exp(drop(X2 %*% th[-(1:p1)]))
  V <- NULL
  if (se) V <- solve(-(if (fam == "QEAKASH") score_hessian(th, X1, X2, y, d) else
                         score_hessian_family(fam, th, X1, X2, y, d))$H)
  list(fam = fam, ll = -nll(th), par = th, p = length(th), mu = mu, s = s, V = V, nll = nll,
       Fy = pmin(pmax(exp(LOGCDF[[fam]](y, mu, s)), 1e-15), 1 - 1e-15))
}
wald <- function(fit) {
  se <- sqrt(diag(fit$V)); z <- fit$par / se
  data.frame(estimate = fit$par, se = se, z = z, p = 2 * pnorm(-abs(z)))
}
criteria <- function(fit, fit0, n) {
  ll <- fit$ll; p <- fit$p
  c(logLik = ll, AIC = -2 * ll + 2 * p, AICc = -2 * ll + 2 * n * p / (n - p - 1), BIC = -2 * ll + p * log(n),
    HQIC = -2 * ll + 2 * p * log(log(n)), R2_CS = 1 - exp((2 / n) * (fit0$ll - ll)))
}

# -------------------------------------------- randomized quantile residuals
quantile_residuals <- function(Fy, d, v) qnorm(pmin(pmax(ifelse(d == 1, Fy, Fy + v * (1 - Fy)), 1e-15), 1 - 1e-15))
residual_tests <- function(r) c(SW = shapiro.test(r)$p.value,
                                DW = lmtest::dwtest(r ~ 1, alternative = "two.sided")$p.value,
                                AD = nortest::ad.test(r)$p.value,
                                KS = suppressWarnings(ks.test(r, "pnorm")$p.value))
uniform_draws <- function(n, B, seed = 2026) { set.seed(seed); matrix(runif(n * B), n, B) }

# Variance inflation factors of the numeric columns of a design matrix
vif <- function(X) { X <- X[, -1, drop = FALSE]; setNames(diag(solve(cor(X))), colnames(X)) }

# ------------------------------------------ generalized Cook's distance
# D_t = (th - th_(t))' J(th) (th - th_(t)), refitting without observation t
# by Newton-Raphson from the full-data estimate; cutoff p F_0.5(p, n - p).
cook_distance <- function(fit, X1, X2, y, d) {
  th <- fit$par; Vinv <- solve(fit$V); p <- length(th); n <- length(y); se <- sqrt(diag(fit$V))
  converged <- function(uh) { dd <- tryCatch(-sum(uh$U * solve(uh$H, uh$U)), error = function(e) Inf)
                              is.finite(dd) && dd < 1e-8 }
  refit <- function(Xa, Xb, ya, da) {
    th1 <- newton(th, Xa, Xb, ya, da); uh1 <- score_hessian(th1, Xa, Xb, ya, da)
    if (!converged(uh1)) {
      o <- tryCatch(nlminb(th1, nll_family("QEAKASH", Xa, Xb, ya, da),
                           control = list(rel.tol = 1e-12, iter.max = 1000)), error = function(e) NULL)
      if (!is.null(o)) { th1 <- newton(o$par, Xa, Xb, ya, da); uh1 <- score_hessian(th1, Xa, Xb, ya, da) }
    }
    list(th = th1, uh = uh1, ok = converged(uh1))
  }
  D <- rep(NA_real_, n)
  for (i in seq_len(n)) {
    r <- refit(X1[-i, , drop = FALSE], X2[-i, , drop = FALSE], y[-i], d[-i])
    if (r$ok) { dd <- r$th - th; D[i] <- as.numeric(t(dd) %*% Vinv %*% dd) }
  }
  cutoff <- p * qf(0.5, p, n - p)
  influential <- which(D > 4 * p / n)
  without <- NULL
  if (length(influential)) {
    r <- refit(X1[-influential, , drop = FALSE], X2[-influential, , drop = FALSE], y[-influential], d[-influential])
    se_s <- sqrt(diag(solve(-r$uh$H)))
    without <- data.frame(full = th, without = r$th, change_in_se = (r$th - th) / se,
                          p_full = 2 * pnorm(-abs(th / se)), p_without = 2 * pnorm(-abs(r$th / se_s)))
  }
  list(D = D, cutoff = cutoff, refits = sum(is.finite(D)), influential = influential, without = without)
}
print_cook <- function(ck, tau_value) {
  cat(sprintf("tau = %.1f: %d of %d refits converged | median D = %.4f | max D = %.4f (obs %d) | cutoff p F_0.5 = %.4f | above cutoff: %d | above 4p/n: %d (obs %s)\n",
              tau_value, ck$refits, length(ck$D), median(ck$D, na.rm = TRUE), max(ck$D, na.rm = TRUE), which.max(ck$D), ck$cutoff,
              sum(ck$D > ck$cutoff, na.rm = TRUE), length(ck$influential), paste(ck$influential, collapse = ", ")))
  if (!is.null(ck$without)) print(round(ck$without, 4))
}
