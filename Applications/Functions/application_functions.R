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

suppressPackageStartupMessages({library(gamlss); library(gamlss.cens); library(survival)})

# ------------------------ regression: gamlss families (also right-censored)
REG_LOGLIK <- list(
  QEAKASH = expression(
    log(log(tau) / log(1 - (1 + sigma*mu*(sigma*mu + 2)/(sigma^2 + 2)) * exp(-sigma*mu))) +
      3*log(sigma) - log(sigma^2 + 2) + log(1 + y^2) - sigma*y +
      (log(tau) / log(1 - (1 + sigma*mu*(sigma*mu + 2)/(sigma^2 + 2)) * exp(-sigma*mu)) - 1) *
      log(1 - (1 + sigma*y*(sigma*y + 2)/(sigma^2 + 2)) * exp(-sigma*y))),
  BURRX = expression(
    log(log(tau)/log(1 - exp(-(sigma * mu)^2))) + log(2) + 2 * log(sigma) + log(y) -
      (sigma * y)^2 + (log(tau)/log(1 - exp(-(sigma * mu)^2)) - 1) * log(1 - exp(-(sigma * y)^2))),
  WEIBULL = expression(
    log(sigma) +
      log(-log(1 - tau)) -
      sigma * log(mu) +
      (sigma - 1) * log(y) -
      (-log(1 - tau)) * (y / mu)^sigma),
  LLOGIS = expression(
    log(sigma) + log(tau/(1 - tau)) + (sigma - 1) * log(y) - sigma * log(mu) -
      2 * log(1 + (tau/(1 - tau)) * (y/mu)^sigma)),
  LNORM = expression(
    -log(y) - log(sigma) - 0.5 * log(2 * pi) -
      (log(y) - log(mu) + sigma * zt)^2/(2 * sigma^2)))

logG_mix <- function(x, sigma) {
  sx <- sigma * x
  l0 <- log1p(sx * (sx + 2) / (sigma^2 + 2)) - sx
  Gm <- (sigma^2 * (-expm1(-sx)) + 2 * pgamma(sx, 3)) / (sigma^2 + 2)
  ifelse(l0 < -0.7, log1p(-exp(l0)), log(Gm))
}
dQEAKASH_reg <- function(y, mu, sigma, log = FALSE) {
  a  <- log(tau) / logG_mix(mu, sigma)
  lf <- log(a) + 3*log(sigma) - log(sigma^2 + 2) + log1p(y^2) - sigma*y + (a - 1) * logG_mix(y, sigma)
  if (log) lf else exp(lf)
}
pQEAKASH_reg <- function(q, mu, sigma, lower.tail = TRUE, log.p = FALSE) {
  lF <- log(tau) / logG_mix(mu, sigma) * logG_mix(q, sigma)
  out <- if (lower.tail) lF else log(-expm1(lF))
  if (log.p) out else exp(out)
}
dBURRX_reg <- function(y, mu, sigma, log = FALSE) {
  a  <- log(tau) / log(-expm1(-(sigma * mu)^2))
  lf <- log(a) + log(2) + 2 * log(sigma) + log(y) - (sigma * y)^2 + (a - 1) * log(-expm1(-(sigma * y)^2))
  if (log) lf else exp(lf)
}
pBURRX_reg <- function(q, mu, sigma, lower.tail = TRUE, log.p = FALSE) {
  lF <- log(tau) / log(-expm1(-(sigma * mu)^2)) * log(-expm1(-(sigma * q)^2))
  out <- if (lower.tail) lF else log(-expm1(lF))
  if (log.p) out else exp(out)
}
dWEIBULL_reg <- function(y, mu, sigma, log = FALSE) {
  lf <- eval(REG_LOGLIK$WEIBULL[[1]])
  if (log) lf else exp(lf)
}
pWEIBULL_reg <- function(q, mu, sigma, lower.tail = TRUE, log.p = FALSE) {
  H <- -log(1 - tau) * (q / mu)^sigma
  out <- if (lower.tail) log(-expm1(-H)) else -H
  if (log.p) out else exp(out)
}
dLLOGIS_reg <- function(y, mu, sigma, log = FALSE) {
  lf <- eval(REG_LOGLIK$LLOGIS[[1]])
  if (log) lf else exp(lf)
}
pLLOGIS_reg <- function(q, mu, sigma, lower.tail = TRUE, log.p = FALSE) {
  u <- (tau/(1 - tau)) * (q/mu)^sigma
  out <- if (lower.tail) log(u) - log1p(u) else -log1p(u)
  if (log.p) out else exp(out)
}
dLNORM_reg <- function(y, mu, sigma, log = FALSE) {
  zt <- qnorm(tau)
  lf <- eval(REG_LOGLIK$LNORM[[1]])
  if (log) lf else exp(lf)
}
pLNORM_reg <- function(q, mu, sigma, lower.tail = TRUE, log.p = FALSE) {
  z <- (log(q) - log(mu))/sigma + qnorm(tau)
  out <- pnorm(z, lower.tail = lower.tail, log.p = TRUE)
  if (log.p) out else exp(out)
}
quantile_reg <- function(qf) function(p, mu, sigma, lower.tail = TRUE, log.p = FALSE) {
  if (log.p) p <- exp(p)
  if (!lower.tail) p <- 1 - p
  qf(p, mu, sigma)
}
qQEAKASH_reg <- quantile_reg(function(p, mu, sigma) {
  n <- max(length(p), length(mu), length(sigma))
  p <- rep_len(p, n); mu <- rep_len(mu, n); sigma <- rep_len(sigma, n)
  vapply(seq_len(n), function(i) {
    a <- log(tau) / logG_mix(mu[i], sigma[i])
    exp(uniroot(function(lx) a * logG_mix(exp(lx), sigma[i]) - log(p[i]),
                c(-700, log(1e3 / sigma[i] + 10 * mu[i])), tol = 1e-12, extendInt = "upX")$root)
  }, numeric(1))
})
qBURRX_reg <- quantile_reg(function(p, mu, sigma) sqrt(-log1p(-p^(log(-expm1(-(sigma * mu)^2)) / log(tau)))) / sigma)
qWEIBULL_reg <- quantile_reg(function(p, mu, sigma) mu * (-log(1 - p) / (-log(1 - tau)))^(1 / sigma))
qLLOGIS_reg <- quantile_reg(function(p, mu, sigma) mu * (p / ((tau/(1 - tau)) * (1 - p)))^(1 / sigma))
qLNORM_reg <- quantile_reg(function(p, mu, sigma) mu * exp(sigma * (qnorm(p) - qnorm(tau))))

# gamlss family <FAM>_reg with derivatives of log f by D(), and its
# right-censored version <FAM>_regrc (gamlss.cens::gen.cens)
make_reg_family <- function(fam) {
  name <- paste0(fam, "_reg"); ll <- REG_LOGLIK[[fam]]
  dm <- D(ll, "mu"); ds <- D(ll, "sigma")
  ex <- list(d1m = dm, d1s = ds, d2mm = D(dm, "mu"), d2ss = D(ds, "sigma"), d2ms = D(dm, "sigma"))
  ev <- function(e, y, mu, sigma) eval(e, list(y = y, mu = mu, sigma = sigma, zt = qnorm(tau)))
  assign(paste0(name, "_der"), lapply(ex, function(e) function(y, mu, sigma) ev(e, y, mu, sigma)), envir = globalenv())
  f <- eval(substitute(function(mu.link = "log", sigma.link = "log") {
    mstats <- checklink("mu.link", NAME, substitute(mu.link), c("logit", "probit", "cloglog", "identity", "log", "own"))
    dstats <- checklink("sigma.link", NAME, substitute(sigma.link), c("inverse", "log", "identity", "own"))
    structure(list(family = c(NAME, NAME), parameters = list(mu = TRUE, sigma = TRUE), nopar = 2, type = "Continuous",
      mu.link = as.character(substitute(mu.link)), sigma.link = as.character(substitute(sigma.link)),
      mu.linkfun = mstats$linkfun, sigma.linkfun = dstats$linkfun, mu.linkinv = mstats$linkinv,
      sigma.linkinv = dstats$linkinv, mu.dr = mstats$mu.eta, sigma.dr = dstats$mu.eta,
      dldm = function(y, mu, sigma) DER$d1m(y, mu, sigma),
      d2ldm2 = function(y, mu, sigma) pmin(DER$d2mm(y, mu, sigma), -1e-15),
      dldd = function(y, mu, sigma) DER$d1s(y, mu, sigma),
      d2ldd2 = function(y, mu, sigma) pmin(DER$d2ss(y, mu, sigma), -1e-15),
      d2ldmdd = function(y, mu, sigma) { d <- DER$d2ms(y, mu, sigma); d[is.na(d)] <- 0; d },
      G.dev.incr = function(y, mu, sigma, ...) -2 * DFUN(y, mu, sigma, log = TRUE),
      rqres = expression(rqres(pfun = PFUN, type = "Continuous", y = y, mu = mu, sigma = sigma)),
      mu.initial = expression(mu <- rep(quantile(y, probs = tau, names = FALSE), length(y))),
      sigma.initial = expression(sigma <- rep(1, length(y))),
      mu.valid = function(mu) all(mu > 0), sigma.valid = function(sigma) all(sigma > 0),
      y.valid = function(y) all(y > 0)), class = c("gamlss.family", "family"))
  }, list(NAME = name, DER = as.name(paste0(name, "_der")), DFUN = as.name(paste0("d", name)),
          PFUN = paste0("p", name))), globalenv())
  assign(name, f, envir = globalenv())
  invisible(capture.output(eval(call("gen.cens", as.name(name), type = "right"), globalenv())))
}
REG_FAMILIES <- c("QEAKASH", "BURRX", "WEIBULL", "LLOGIS", "LNORM")
for (f in REG_FAMILIES) make_reg_family(f)

nll_family <- function(fam, X1, X2, y, d) {
  p1 <- ncol(X1); i1 <- d == 1
  df <- get(paste0("d", fam, "_reg")); pf <- get(paste0("p", fam, "_reg"))
  function(th) {
    mu <- exp(drop(X1 %*% th[1:p1])); s <- exp(drop(X2 %*% th[-(1:p1)]))
    v <- suppressWarnings(c(df(y[i1], mu[i1], s[i1], log = TRUE),
                            if (any(!i1)) pf(y[!i1], mu[!i1], s[!i1], lower.tail = FALSE, log.p = TRUE)))
    if (any(!is.finite(v))) 1e100 else -sum(v)
  }
}

# Hessian of the competing regressions: derivatives of log f (events) and
# log S (censored observations) by D(), with the chain rule of the log links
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
hessian_family <- function(fam, th, X1, X2, y, d) {
  p1 <- ncol(X1); mu <- exp(drop(X1 %*% th[1:p1])); s <- exp(drop(X2 %*% th[-(1:p1)]))
  ev <- function(x) eval(x, list(y = y, mu = mu, s = s, tau = tau, zt = qnorm(tau)))
  parts <- lapply(DERIV_EXPR[[fam]], function(e) {
    dm <- D(e, "mu"); ds <- D(e, "s")
    list(um = ev(dm), us = ev(ds), hmm = ev(D(dm, "mu")), hms = ev(D(dm, "s")), hss = ev(D(ds, "s")))
  })
  pick <- function(k) ifelse(d == 1, parts$f[[k]], parts$S[[k]])
  w11 <- mu^2 * pick("hmm") + mu * pick("um"); w12 <- mu * s * pick("hms"); w22 <- s^2 * pick("hss") + s * pick("us")
  rbind(cbind(crossprod(X1, w11 * X1), crossprod(X1, w12 * X2)),
        cbind(crossprod(X2, w12 * X1), crossprod(X2, w22 * X2)))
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
# Newton-Raphson with the analytic Hessian of the QEAkash, accepting steps
# that do not decrease the log-likelihood
newton <- function(th, X1, X2, y, d, it = 30, tol = 1e-9) {
  l0 <- loglik_qeakash(th, X1, X2, y, d)
  for (k in seq_len(it)) {
    uh <- score_hessian(th, X1, X2, y, d)
    if (max(abs(uh$U)) < tol) break
    step <- tryCatch(-solve(uh$H, uh$U), error = function(e) NULL)
    if (is.null(step)) break
    f <- 1
    repeat {
      l1 <- loglik_qeakash(th + f * step, X1, X2, y, d)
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
# gamlss (gamlss.cens with censoring), RS algorithm, mu started at the sample
# quantile of order tau and sigma at each value of GRID_GAMLSS; the converged
# fit with the largest log-likelihood is refined by Newton-Raphson (QEAkash)
# or by nlminb and BFGS (competitors).
GRID_GAMLSS <- c(1e-8, 1e-6, 1e-4, 1e-3, 1e-2, 0.1, 1, 10)
fit_gamlss <- function(fam, X1, X2, y, d) {
  cens <- any(d == 0); null <- ncol(X1) == 1 && ncol(X2) == 1
  v1 <- colnames(X1)[-1]; v2 <- colnames(X2)[-1]; vars <- unique(c(v1, v2))
  assign(".reg_data", data.frame(y = y, d = d, cbind(X1, X2)[, vars, drop = FALSE], check.names = FALSE),
         envir = globalenv())
  rhs <- function(v) if (length(v)) paste(sprintf("`%s`", v), collapse = " + ") else "1"
  fmu <- as.formula(paste(if (cens) "Surv(y, d) ~" else "y ~", rhs(v1)))
  fsig <- as.formula(paste("~", rhs(v2)))
  fname <- as.name(paste0(fam, "_reg", if (cens) "rc" else ""))
  q_y <- quantile(y, probs = tau, names = FALSE)
  q_km <- if (cens) unname(quantile(survfit(Surv(y, d) ~ 1), probs = tau)$quantile)[1] else q_y
  if (!is.finite(q_km)) q_km <- max(y)
  starts <- expand.grid(m0 = if (null) c(q_y, q_km) else q_y,
                        s0 = if (null) c(GRID_GAMLSS, 100, 1000) else GRID_GAMLSS,
                        step = if (null) c(1, 0.5) else 1)
  best <- NULL
  for (k in seq_len(nrow(starts))) {
    m0 <- starts$m0[k]; s0 <- starts$s0[k]; st <- starts$step[k]
    cl <- bquote(gamlss(.(fmu), sigma.formula = .(fsig), family = .(fname), data = .reg_data,
                        mu.start = .(m0), sigma.start = .(s0), method = RS(2000),
                        control = gamlss.control(n.cyc = 2000, c.crit = 1e-6, mu.step = .(st),
                                                 sigma.step = .(st), trace = FALSE)))
    m <- tryCatch(suppressWarnings(eval(cl, globalenv())), error = function(e) NULL)
    if (!is.null(m) && isTRUE(m$converged) && is.finite(m$G.deviance) &&
        (is.null(best) || m$G.deviance < best$G.deviance)) best <- m
  }
  if (is.null(best)) return(NULL)
  th0 <- unname(c(coef(best, "mu"), coef(best, "sigma")))
  nll <- nll_family(fam, X1, X2, y, d)
  if (fam == "QEAKASH") th <- newton(th0, X1, X2, y, d) else {
    th <- th0
    o <- tryCatch(nlminb(th, nll, control = list(iter.max = 1000, eval.max = 2000, rel.tol = 1e-14)),
                  error = function(e) NULL)
    if (!is.null(o) && o$objective < nll(th)) th <- o$par
    o <- tryCatch(optim(th, nll, method = "BFGS", control = list(maxit = 2000, reltol = 1e-14)),
                  error = function(e) NULL)
    if (!is.null(o) && o$value < nll(th)) th <- o$par
  }
  if (nll(th) > nll(th0)) th <- th0
  th
}
# Direct maximization (nlminb from a grid of starting values of sigma, then
# BFGS), compared with the gamlss fit for the competitors and for the model
# with intercepts only; the larger log-likelihood is kept
GRID_DIRECT <- 10^seq(-12, 2, by = 0.5)
fit_direct <- function(fam, X1, X2, y, d) {
  nll <- nll_family(fam, X1, X2, y, d)
  b0 <- coef(lm.fit(X1, log(y))); b0[!is.finite(b0)] <- 0
  best <- NULL
  for (s0 in GRID_DIRECT) {
    th0 <- unname(c(b0, log(s0), rep(0, ncol(X2) - 1)))
    if (nll(th0) >= 1e99) next
    o <- tryCatch(nlminb(th0, nll, control = list(iter.max = 500, eval.max = 1000)), error = function(e) NULL)
    if (!is.null(o) && is.finite(o$objective) && o$objective < 1e99 &&
        (is.null(best) || o$objective < best$objective)) best <- o
  }
  if (is.null(best)) return(NULL)
  o2 <- tryCatch(optim(best$par, nll, method = "BFGS", control = list(maxit = 2000, reltol = 1e-14)),
                 error = function(e) NULL)
  if (!is.null(o2) && o2$value < best$objective) o2$par else best$par
}
# Standard errors from the observed information (analytic Hessians)
fit_model <- function(fam, X1, X2, y, d, se = TRUE) {
  p1 <- ncol(X1); nll <- nll_family(fam, X1, X2, y, d)
  th <- fit_gamlss(fam, X1, X2, y, d)
  if (fam != "QEAKASH" || (ncol(X1) == 1 && ncol(X2) == 1)) {
    th2 <- fit_direct(fam, X1, X2, y, d)
    if (!is.null(th2) && (is.null(th) || -nll(th2) > -nll(th) + 1e-6)) th <- th2
  }
  if (is.null(th)) return(NULL)
  names(th) <- c(paste0("mu:", colnames(X1)), paste0("sigma:", colnames(X2)))
  mu <- exp(drop(X1 %*% th[1:p1])); s <- exp(drop(X2 %*% th[-(1:p1)]))
  V <- NULL
  if (se) V <- solve(-(if (fam == "QEAKASH") score_hessian(th, X1, X2, y, d)$H else
                         hessian_family(fam, th, X1, X2, y, d)))
  pf <- get(paste0("p", fam, "_reg"))
  list(fam = fam, ll = -nll(th), par = th, p = length(th), mu = mu, s = s, V = V, nll = nll,
       Fy = pmin(pmax(pf(y, mu, s), 1e-15), 1 - 1e-15))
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
