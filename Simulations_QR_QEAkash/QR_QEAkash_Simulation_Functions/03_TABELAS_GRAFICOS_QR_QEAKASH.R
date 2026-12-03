# Tables and figures for the QR-QEAkash regression simulation.
#
# Usage, from this folder:
#   Rscript 03_TABELAS_GRAFICOS_QR_QEAKASH.R [input_dir] [output_dir]
# input_dir defaults to the archived run, ../QR-QEAkash_Simulations, and
# output_dir to TABELAS_E_GRAFICOS/<name of input_dir> in this folder.
#
# Outputs:
#   summary_qr_qeakash.csv    mean, bias, mean squared error (MSE) and coverage
#                             probability (CP) of the 95% Wald intervals of
#                             each coefficient, one row per configuration
#   attempts_qr_qeakash.csv   valid fits, attempts, discarded attempts, causes
#                             and mean censoring proportion
#   boxplot_<R>_beta<q>.pdf   estimates by n and tau (requires ggplot2)
#   density_<R>_beta<q>.pdf   standardized estimates against N(0, 1)

script_dir <- (function() {
  for (i in rev(seq_len(sys.nframe()))) {
    of <- sys.frame(i)$ofile
    if (!is.null(of)) return(dirname(normalizePath(of)))
  }
  f <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(f)) return(dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", f[1]), fixed = TRUE))))
  normalizePath(getwd())
})()
args <- commandArgs(trailingOnly = TRUE)
input_dir <- normalizePath(if (length(args) >= 1) args[1] else file.path(script_dir, "..", "QR-QEAkash_Simulations"),
                           mustWork = TRUE)
output_dir <- if (length(args) >= 2) args[2] else file.path(script_dir, "TABELAS_E_GRAFICOS", basename(input_dir))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

files <- list.files(input_dir, pattern = "^R[0-9_]+_tau_.*\\.rds$", full.names = TRUE)
if (!length(files)) stop("No configuration files found in ", input_dir)
runs <- lapply(files, readRDS)
BETA <- c("beta11", "beta12", "beta13", "beta21", "beta22", "beta23")

summary_table <- do.call(rbind, lapply(runs, function(z) {
  e <- z$estimates
  do.call(rbind, lapply(BETA, function(b) {
    est <- e[[b]]; truth <- z$truth[[b]]
    data.frame(z$configuration[c("scenario", "tau", "n")], parameter = b, true = truth, mean = mean(est),
               bias = mean(est) - truth, mse = mean((est - truth)^2), cp = mean(e[[paste0("covered_", b)]]))
  }))
}))
attempts_table <- do.call(rbind, lapply(runs, function(z)
  data.frame(z$configuration[c("scenario", "tau", "n")], valid = z$replications, attempts = z$attempts,
             discarded = z$discarded, t(z$causes), mean_censoring = mean(z$estimates$censored))))
summary_table <- summary_table[order(summary_table$scenario, summary_table$parameter, summary_table$tau,
                                     summary_table$n), ]
attempts_table <- attempts_table[order(attempts_table$scenario, attempts_table$tau, attempts_table$n), ]
utils::write.csv(summary_table, file.path(output_dir, "summary_qr_qeakash.csv"), row.names = FALSE)
utils::write.csv(attempts_table, file.path(output_dir, "attempts_qr_qeakash.csv"), row.names = FALSE)
options(width = 160)
print(format(summary_table, digits = 4), row.names = FALSE)
print(format(attempts_table, digits = 4), row.names = FALSE)

if (requireNamespace("ggplot2", quietly = TRUE)) {
  library(ggplot2)
  for (sc in unique(attempts_table$scenario)) for (q in 1:2) {
    pars <- BETA[substr(BETA, 5, 5) == q]
    sel <- Filter(function(z) z$configuration$scenario == sc, runs)
    long <- do.call(rbind, lapply(sel, function(z) {
      e <- z$estimates; cf <- z$configuration
      do.call(rbind, lapply(pars, function(p)
        data.frame(parameter = sprintf("hat(beta)[%s]", substr(p, 5, 6)), tau = paste0("tau == ", cf$tau),
                   n = factor(cf$n, levels = c(400, 200, 100, 50)), estimate = e[[p]],
                   z = (e[[p]] - mean(e[[p]])) / sd(e[[p]]), truth = z$truth[[p]])))
    }))
    truths <- unique(long[c("parameter", "truth")])
    tag <- sprintf("%s_beta%d", sc, q)
    p <- ggplot(long, aes(estimate, n)) +
      geom_boxplot(outliers = FALSE, fill = "grey85", width = 0.6) +
      stat_summary(fun = mean, geom = "point", shape = 23, fill = "white") +
      geom_vline(data = truths, aes(xintercept = truth), linetype = "dashed", colour = "firebrick") +
      facet_grid(tau ~ parameter, scales = "free_x", labeller = label_parsed) +
      labs(x = "Estimate", y = "n") + theme_bw()
    ggsave(file.path(output_dir, paste0("boxplot_", tag, ".pdf")), p, width = 9, height = 6)
    long$n <- factor(long$n, levels = c(50, 100, 200, 400))
    p <- ggplot(long, aes(z, colour = n)) + geom_density() +
      stat_function(fun = stats::dnorm, colour = "black", linetype = "dashed") +
      coord_cartesian(xlim = c(-3.1, 3.1)) +
      facet_grid(tau ~ parameter, labeller = label_parsed) +
      labs(x = "Standardized estimate", y = "Density", colour = "n") + theme_bw()
    ggsave(file.path(output_dir, paste0("density_", tag, ".pdf")), p, width = 9, height = 6)
  }
} else message("ggplot2 is not installed; figures were skipped.")
cat("Tables and figures written to", output_dir, "\n")
