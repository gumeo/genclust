#' Simple dataset for testing
#'
#' @description
#' This method provides a simulated example where we have
#' variants for two traits. The data is used in examples to
#' explain how the method works.
#'
#' @param seed_param An integer used as a random seed.
#'
#' @returns
#' A \code{data.frame} with the example dataset.
#'
#' @examples
#'
#' my_data <- example_dataset()
#' head(my_data)
#' table(my_data$cluster_index)
#' @export
example_dataset <- function(seed_param = 42) {
  set.seed(seed_param)
  n_variants_per_cluster <- c(50, 50, 50, 50)
  n_variants <- sum(n_variants_per_cluster)

  # Create three clusters, with hard-coded directions
  mu1 <- c(0, 1)
  mu2 <- c(1, 0)
  mu3 <- (1 / sqrt(2)) * c(1, 1)
  mu4 <- (1 / sqrt(2)) * c(1, -1)

  # Helper function
  get_cluster <- function(n_var, mu_clust, index) {
    no_small_sample <- function(n_var) {
      s <- stats::rnorm(n_var)
      small_threshold <- 0.2
      if (any(abs(s) < small_threshold)) {
        inds_small <- which(abs(s) < small_threshold)
        s[inds_small] <- no_small_sample(length(inds_small))
      }
      return(s)
    }
    s <- no_small_sample(n_var)
    # Create the standard error based on abs(s)
    # This is a bit arbitrary, but larger effects allow larger errors...
    se1 <- abs(abs(s) / 4 + stats::rnorm(n_var, sd = abs(s) / 20))
    se2 <- abs(abs(s) / 4 + stats::rnorm(n_var, sd = abs(s) / 20))
    cluster <- data.frame(beta1 = rep(0, n_var),
                          beta2 = rep(0, n_var),
                          se1 = rep(0, n_var),
                          se2 = rep(0, n_var),
                          cluster_index = index)
    for (i in seq_len(n_var)) {
      mean_val <- s[i] * mu_clust
      cluster$beta1[i] <- stats::rnorm(1, mean = mean_val[1], sd = se1[i])
      cluster$beta2[i] <- stats::rnorm(1, mean = mean_val[2], sd = se2[i])
      cluster$se1[i] <- se1[i]
      cluster$se2[i] <- se2[i]
    }
    return(cluster)
  }

  c1 <- get_cluster(n_variants_per_cluster[1], mu1, 1)
  c2 <- get_cluster(n_variants_per_cluster[2], mu2, 2)
  c3 <- get_cluster(n_variants_per_cluster[3], mu3, 3)
  c4 <- get_cluster(n_variants_per_cluster[4], mu4, 4)

  all_dat <- rbind(c1, c2, c3, c4)
  return(all_dat)
}
