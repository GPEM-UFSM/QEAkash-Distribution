# Monte Carlo simulation of maximum likelihood estimation in the QR-QEAkash
# regression model, without censoring (R1) and with 15%, 30% and 60% right
# censoring (R2_15, R2_30, R2_60). Each configuration crosses a scenario, a
# quantile level tau and a sample size n, and is saved as one .rds file with
# 10,000 valid fits. Completed files are skipped.
#
# Settings are read from R options (defaults in parentheses):
#   QRQEAKASH.mode          "full" (10,000 valid fits) or "test" (40)
#   QRQEAKASH.scenarios     scenarios to run (R1, R2_15, R2_30, R2_60)
#   QRQEAKASH.tau           quantile levels (0.1, 0.5, 0.9)
#   QRQEAKASH.n             sample sizes (50, 100, 200, 400)
#   QRQEAKASH.replications  overrides the number of valid fits
#   QRQEAKASH.workers       parallel R processes (all cores but one)
#   QRQEAKASH.output_root   output directory (RESULTADOS_MONTE_CARLO here)
#
# Example, from this folder:
#   Rscript -e 'options(QRQEAKASH.mode="test", QRQEAKASH.scenarios="R2_60"); source("02_SIMULACAO_QR_QEAKASH.R")'

script_dir <- (function() {
  for (i in rev(seq_len(sys.nframe()))) {
    of <- sys.frame(i)$ofile
    if (!is.null(of)) return(dirname(normalizePath(of)))
  }
  f <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(f)) return(dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", f[1]), fixed = TRUE))))
  normalizePath(getwd())
})()
functions_file <- file.path(script_dir, "01_FUNCOES_QR_QEAKASH.R")
source(functions_file)
if (!requireNamespace("numDeriv", quietly = TRUE)) stop("Install numDeriv with install.packages(\"numDeriv\").")

# log(mu_tau) = b11 + b12 x1 + b13 x2 and log(sigma) = b21 + b22 x3 + b23 x4,
# with x1, ..., x4 ~ U(0,1). The design matrix of each n is generated once
# (seed design_seed + i - 1, i indexing n) and kept fixed in all
# replications and in the three levels tau; the censored scenarios share it.
cens_scenario <- function(id, censoring)
  list(id = id, design_seed = 2030, censoring = censoring,
       beta1 = c(8.55, -0.56, -0.51), beta2 = c(-6.25, 0.59, -2.41))
SCENARIOS <- list(
  R1 = list(id = 11, design_seed = 2026, censoring = 0,
            beta1 = c(1.99, 0.20, 0.31), beta2 = c(-0.04, 0.31, 0.49)),
  R2_15 = cens_scenario(12, 0.15),
  R2_30 = cens_scenario(13, 0.30),
  R2_60 = cens_scenario(14, 0.60))
TAUS <- c(0.1, 0.5, 0.9)
NS <- c(50, 100, 200, 400)
BETA_NAMES <- c("beta11", "beta12", "beta13", "beta21", "beta22", "beta23")

opt <- function(name, default) getOption(paste0("QRQEAKASH.", name), default)
mode <- match.arg(opt("mode", "full"), c("full", "test"))
scenarios <- opt("scenarios", names(SCENARIOS))
taus <- opt("tau", TAUS)
ns <- opt("n", NS)
B <- opt("replications", if (mode == "test") 40L else 10000L)
workers <- opt("workers", max(1L, parallel::detectCores() - 1L))
output_root <- opt("output_root", file.path(script_dir, "RESULTADOS_MONTE_CARLO"))
stopifnot(all(scenarios %in% names(SCENARIOS)), all(taus %in% TAUS), all(ns %in% NS), B >= 1)
out_dir <- file.path(output_root, sprintf("%s_qr_qeakash_R%05d", mode, B))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

tau_code <- function(tau) sub("^0\\.", "0", format(tau))
config_file <- function(scenario, tau, n)
  file.path(out_dir, sprintf("%s_tau_%s_n_%03d.rds", scenario, tau_code(tau), n))

cat("Output:", out_dir, "\nValid fits per configuration:", B, "| workers:", workers, "\n")
cl <- NULL
if (workers > 1) {
  cl <- parallel::makeCluster(workers)
  parallel::clusterCall(cl, function(f) source(f), functions_file)
}
columns <- c(BETA_NAMES, paste0("se_", BETA_NAMES), paste0("covered_", BETA_NAMES), "censored")

for (scenario in scenarios) for (n in ns) {
  sc <- SCENARIOS[[scenario]]
  i <- match(n, NS)
  design_seed <- sc$design_seed + i - 1
  X <- qe_design(design_seed, n, 2, 2)
  P1 <- qe_standardize(X$X1); P2 <- qe_standardize(X$X2)
  mu_t <- exp(drop(X$X1 %*% sc$beta1)); s_t <- exp(drop(X$X2 %*% sc$beta2))
  for (tau in taus) {
    destination <- config_file(scenario, tau, n)
    if (file.exists(destination)) { cat("Already completed, skipping:", basename(destination), "\n"); next }
    t0 <- Sys.time()
    code <- qe_config_code(sc$id, match(tau, TAUS), i)
    nu <- qe_calibrate_nu(mu_t, s_t, tau, sc$censoring)
    cfg <- list(tau = tau, n = n, base = 1e5 * code, X1 = X$X1, X2 = X$X2, P1 = P1, P2 = P2,
                beta = c(sc$beta1, sc$beta2), mu_t = mu_t, s_t = s_t, nu = nu)
    r <- qe_run_configuration(cfg, qe_attempt_regression, columns, B, cl = cl)
    result <- c(list(configuration = data.frame(scenario = scenario, tau = tau, n = n, seed_code = code,
                                                censoring_target = sc$censoring),
                     truth = setNames(c(sc$beta1, sc$beta2), BETA_NAMES),
                     design_seed = design_seed, X1 = X$X1, X2 = X$X2, censoring_nu = nu,
                     seeds = "set.seed(1e5 * seed_code + attempt)"), r)
    for (b in BETA_NAMES) result$estimates[[paste0("covered_", b)]] <- result$estimates[[paste0("covered_", b)]] == 1
    saveRDS(result, destination)
    cat(sprintf("%s: %d valid, %d attempts, %d discarded, mean censoring %.3f, %.1f min\n",
                basename(destination), r$replications, r$attempts, r$discarded,
                mean(r$estimates$censored), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
}
if (!is.null(cl)) parallel::stopCluster(cl)
cat("Done.\n")
