# Explicit local optimum example for genclust.
#
# Simulates two-dimensional data from three lines through the origin and fits
# genclust with K = 3 from (a) a deliberately poor starting point and
# (b) many single random starts. Shows that the EM algorithm can converge to
# a local optimum, and that random restarts avoid it.
#
# Usage: Rscript local_optima.R [output_dir]
# Writes local_optima.png and local_optima_numbers.tex to output_dir
# (default: current directory). Requires the genclust package.

library(genclust)

args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args) >= 1) args[1] else "."

set.seed(1)

#############################################################
# Simulate data: three lines at 70, 20 and -30 degrees
#############################################################
true_angles <- c(70, 20, -30)
n_per_cluster <- 60
se <- 0.08
sim <- do.call(rbind, lapply(seq_along(true_angles), function(k) {
  theta <- true_angles[k] * pi / 180
  s <- stats::runif(n_per_cluster, 0.3, 2) *
    sample(c(-1, 1), n_per_cluster, replace = TRUE)
  b <- cbind(s * cos(theta), s * sin(theta)) +
    matrix(stats::rnorm(2 * n_per_cluster, sd = se), ncol = 2)
  data.frame(beta1 = b[, 1], beta2 = b[, 2], se1 = se, se2 = se, cluster = k)
}))
beta <- as.matrix(sim[, c("beta1", "beta2")])
ses <- as.matrix(sim[, c("se1", "se2")])

# Marginal log-likelihood sum_i log sum_k alpha_k phi(x_i; s_ik mu_k, D_i)
marginal_loglik <- function(fit) {
  ll <- sapply(seq_len(ncol(fit$mu_mat)), function(k) {
    m <- fit$mu_mat[, k]
    s <- as.vector(beta %*% m)
    rowSums(stats::dnorm(beta, mean = outer(s, m), sd = ses, log = TRUE)) +
      log(fit$alpha_mat[k])
  })
  mx <- apply(ll, 1, max)
  sum(mx + log(rowSums(exp(ll - mx))))
}

# Line angles in [0, 180) degrees, since mu and -mu span the same line
line_angles <- function(fit) {
  sort(round((atan2(fit$mu_mat[2, ], fit$mu_mat[1, ]) * 180 / pi) %% 180))
}

unit <- function(deg) c(cos(deg * pi / 180), sin(deg * pi / 180))

#############################################################
# (a) Poor start: two directions near the -30 degree line,
#     one between the 20 and 70 degree lines
#############################################################
bad_init <- cbind(unit(135), unit(160), unit(45))
fit_bad <- genclust(beta, ses, n_clust = 3,
                    control = list(initial_mu = bad_init,
                                   randomize_non_fixed = FALSE,
                                   num_restarts = 1,
                                   reorder_clusters = FALSE))

# Start at the true directions for reference
good_init <- cbind(unit(70), unit(20), unit(-30))
fit_good <- genclust(beta, ses, n_clust = 3,
                     control = list(initial_mu = good_init,
                                    randomize_non_fixed = FALSE,
                                    num_restarts = 1,
                                   reorder_clusters = FALSE))

#############################################################
# (b) Many single random starts
#############################################################
n_starts <- 200
best_ll <- marginal_loglik(fit_good)
start_ll <- vapply(seq_len(n_starts), function(r) {
  marginal_loglik(genclust(beta, ses, n_clust = 3,
                           control = list(num_restarts = 1)))
}, numeric(1))
stuck <- start_ll < best_ll - 1
p_stuck <- mean(stuck)

#############################################################
# Figure
#############################################################
draw_fit <- function(fit, main) {
  lim <- c(-2.1, 2.1)
  plot(beta, col = c("#1b9e77", "#d95f02", "#7570b3")[sim$cluster],
       pch = 16, cex = 0.6, asp = 1, xlim = lim, ylim = lim,
       xlab = expression(beta[1]), ylab = expression(beta[2]))
  title(main, line = 1.6)
  abline(h = 0, v = 0, col = "grey80")
  for (k in seq_len(ncol(fit$mu_mat))) {
    m <- fit$mu_mat[, k]
    segments(-3 * m[1], -3 * m[2], 3 * m[1], 3 * m[2], lwd = 2, lty = 2)
  }
  mtext(sprintf("log-likelihood = %.1f", marginal_loglik(fit)),
        side = 3, line = 0.2, cex = 0.8)
}

png(file.path(out_dir, "local_optima.png"), width = 10, height = 3.8,
    units = "in", res = 200)
par(mfrow = c(1, 3), mar = c(4.2, 4.2, 3.2, 1))
draw_fit(fit_bad, "(a) Poor start: local optimum")
draw_fit(fit_good, "(b) Global optimum")
barplot(c("Global optimum" = sum(!stuck), "Local optimum" = sum(stuck)),
        col = c("grey60", "firebrick"), border = NA, ylab = "Number of starts")
title(sprintf("(c) Outcome of %d single random starts", n_starts), line = 1.6)
invisible(dev.off())

#############################################################
# Numbers used in the theory document
#############################################################
fmt_angles <- function(a) {
  a <- paste0(a, "$^\\circ$")
  paste(paste(a[-length(a)], collapse = ", "), "and", a[length(a)])
}
writeLines(c(
  sprintf("\\newcommand{\\loBadAngles}{%s}", fmt_angles(line_angles(fit_bad))),
  sprintf("\\newcommand{\\loGoodAngles}{%s}", fmt_angles(line_angles(fit_good))),
  sprintf("\\newcommand{\\loBadLL}{%.1f}", marginal_loglik(fit_bad)),
  sprintf("\\newcommand{\\loGoodLL}{%.1f}", best_ll),
  sprintf("\\newcommand{\\loNStarts}{%d}", n_starts),
  sprintf("\\newcommand{\\loPctStuck}{%.0f\\%%}", 100 * p_stuck),
  sprintf("\\newcommand{\\loPTenFail}{10^{%d}}", round(log10(p_stuck^10)))
), file.path(out_dir, "local_optima_numbers.tex"))
