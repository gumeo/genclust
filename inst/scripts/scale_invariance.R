# Non-scale invariance of genclust posterior probabilities.
#
# Scales the second coordinate (y) of a two-dimensional problem by a factor
# `a` and tracks the posterior probability that the point x = (1, 1) belongs
# to cluster 1. The red line is the analytical limit as a -> infinity.
#
# Usage: Rscript scale_invariance.R [output_dir]
# Writes scale_invariance.png to output_dir (default: current directory).

args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args) >= 1) args[1] else "."

# Cluster directions (adjust as desired), normalised to unit length
mu1 <- c(1, 3)
mu1 <- mu1 / norm(mu1, type = "2")
mu2 <- c(2, 1)
mu2 <- mu2 / norm(mu2, type = "2")

# The point we classify, with standard errors c(1, 1)
x_use <- c(1, 1)

# Scale the second coordinate of a direction by a and renormalise
scale_fun <- function(vec, a) {
  vec[2] <- vec[2] * a
  vec / norm(vec, type = "2")
}

# Posterior probability of cluster 1 (equal mixing weights) after scaling
comp_prob <- function(mu1_inp, mu2_inp, x_vec, a_val) {
  mu1_c <- scale_fun(mu1_inp, a_val)
  mu2_c <- scale_fun(mu2_inp, a_val)
  x_vec[2] <- a_val * x_vec[2]
  se_vec <- c(1, a_val)

  # Projections of x onto the lines spanned by the directions
  s_1 <- sum(mu1_c * x_vec)
  s_2 <- sum(mu2_c * x_vec)

  l1 <- sum(dnorm(x_vec, mean = s_1 * mu1_c, sd = se_vec, log = TRUE))
  l2 <- sum(dnorm(x_vec, mean = s_2 * mu2_c, sd = se_vec, log = TRUE))
  1 / (1 + exp(l2 - l1))
}

a_vec <- seq(0.01, 20, length.out = 2000)
prob_vec <- vapply(a_vec, function(a) comp_prob(mu1, mu2, x_use, a), numeric(1))

# Limit as a -> infinity for x = c(1, 1)
d1 <- dnorm(1, mean = mu1[1] / mu1[2], sd = 1)
d2 <- dnorm(1, mean = mu2[1] / mu2[2], sd = 1)
limit_prob <- d1 / (d1 + d2)

png(file.path(out_dir, "scale_invariance.png"), width = 7, height = 4.5,
    units = "in", res = 200)
par(mar = c(4.2, 4.2, 3, 1))
plot(a_vec, prob_vec, type = "l", lwd = 2,
     ylim = range(c(prob_vec, limit_prob)),
     xlab = "Scaling factor a applied to the y-coordinate",
     ylab = "P(x belongs to cluster 1)",
     main = "Change in posterior probability with scaling")
abline(h = limit_prob, col = "red", lwd = 2, lty = 2)
legend("bottomright", bty = "n", lwd = 2, lty = c(1, 2),
       col = c("black", "red"),
       legend = c("Posterior probability", "Limit as a -> infinity"))
invisible(dev.off())
