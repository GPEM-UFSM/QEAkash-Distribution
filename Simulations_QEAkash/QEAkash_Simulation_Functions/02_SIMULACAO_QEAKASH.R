# Monte Carlo simulation of maximum likelihood estimation in the QEAkash
# distribution. Each configuration crosses a scenario, a quantile level tau
# and a sample size n, and is saved as one .rds file with 10,000 valid fits.
# Completed files are skipped, so rerunning the same command resumes an
# interrupted run.
#
# Settings are read from R options (defaults in parentheses):
#   QEAKASH.mode          "full" (10,000 valid fits) or "test" (40)
#   QEAKASH.scenarios     scenarios to run (D1 to D6)
#   QEAKASH.tau           quantile levels (0.1, 0.5, 0.9)
#   QEAKASH.n             sample sizes (50, 100, 200, 400)
#   QEAKASH.replications  overrides the number of valid fits
#   QEAKASH.workers       parallel R processes (all cores but one)
#   QEAKASH.output_root   output directory (RESULTADOS_MONTE_CARLO here)
#
# Example, from this folder:
#   Rscript -e 'options(QEAKASH.mode="test", QEAKASH.scenarios="D1"); source("02_SIMULACAO_QEAKASH.R")'

script_dir <- (function() {
  for (i in rev(seq_len(sys.nframe()))) {
    of <- sys.frame(i)$ofile
    if (!is.null(of)) return(dirname(normalizePath(of)))
  }
  f <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(f)) return(dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", f[1]), fixed = TRUE))))
  normalizePath(getwd())
})()
source(file.path(script_dir, "01_FUNCOES_QEAKASH.R"))
if (!requireNamespace("numDeriv", quietly = TRUE)) stop("Install numDeriv with install.packages(\"numDeriv\").")

# Scenarios (mu_tau, sigma), the same for the three levels tau. The id
# enters the seeds.
SCENARIOS <- list(
  D1 = list(id = 2, mu = 1.79, sigma = 2.98),
  D2 = list(id = 5, mu = 0.14, sigma = 10.08),
  D3 = list(id = 1, mu = 1.25, sigma = 2.98),
  D4 = list(id = 4, mu = 0.05, sigma = 10.08),
  D5 = list(id = 3, mu = 2.60, sigma = 2.98),
  D6 = list(id = 6, mu = 0.32, sigma = 10.08))
TAUS <- c(0.1, 0.5, 0.9)
NS <- c(50, 100, 200, 400)

opt <- function(name, default) getOption(paste0("QEAKASH.", name), default)
mode <- match.arg(opt("mode", "full"), c("full", "test"))
scenarios <- opt("scenarios", names(SCENARIOS))
taus <- opt("tau", TAUS)
ns <- opt("n", NS)
B <- opt("replications", if (mode == "test") 40L else 10000L)
workers <- opt("workers", max(1L, parallel::detectCores() - 1L))
output_root <- opt("output_root", file.path(script_dir, "RESULTADOS_MONTE_CARLO"))
stopifnot(all(scenarios %in% names(SCENARIOS)), all(taus %in% TAUS), all(ns %in% NS), B >= 1)
out_dir <- file.path(output_root, sprintf("%s_qeakash_R%05d", mode, B))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

tau_code <- function(tau) sub("^0\\.", "0", format(tau))
config_file <- function(scenario, tau, n)
  file.path(out_dir, sprintf("%s_tau_%s_n_%03d.rds", scenario, tau_code(tau), n))

cat("Output:", out_dir, "\nValid fits per configuration:", B, "| workers:", workers, "\n")
cl <- NULL
if (workers > 1) {
  cl <- parallel::makeCluster(workers)
  parallel::clusterCall(cl, function(f) source(f), file.path(script_dir, "01_FUNCOES_QEAKASH.R"))
}
columns <- c("mu_tau", "sigma", "se_log_mu_tau", "se_log_sigma", "covered_mu_tau", "covered_sigma")

for (scenario in scenarios) for (tau in taus) for (n in ns) {
  sc <- SCENARIOS[[scenario]]
  destination <- config_file(scenario, tau, n)
  if (file.exists(destination)) { cat("Already completed, skipping:", basename(destination), "\n"); next }
  t0 <- Sys.time()
  code <- qe_config_code(sc$id, match(tau, TAUS), match(n, NS))
  cfg <- list(mu = sc$mu, sigma = sc$sigma, tau = tau, n = n, base = 1e5 * code)
  r <- qe_run_configuration(cfg, qe_attempt_distribution, columns, B, cl = cl)
  result <- c(list(configuration = data.frame(scenario = scenario, tau = tau, n = n, seed_code = code),
                   truth = c(mu_tau = sc$mu, sigma = sc$sigma),
                   alpha = qe_alpha(sc$mu, sc$sigma, tau),
                   seeds = "set.seed(1e5 * seed_code + attempt)"), r)
  result$estimates$covered_mu_tau <- result$estimates$covered_mu_tau == 1
  result$estimates$covered_sigma <- result$estimates$covered_sigma == 1
  saveRDS(result, destination)
  cat(sprintf("%s: %d valid, %d attempts, %d discarded, %.1f min\n", basename(destination),
              r$replications, r$attempts, r$discarded,
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
if (!is.null(cl)) parallel::stopCluster(cl)
cat("Done.\n")
