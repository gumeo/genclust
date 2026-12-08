#' Clustering of genetic variants
#'
#' @description
#' This function takes as input betas, coefficients from genetic
#' associations and the corresponding standard errors. The
#' method fits a Gaussian mixture model of the form
#'
#' \deqn{x_i|z_i=k \sim \mathcal{N}(s_i\mathbf{\mu_k}, D_i)}
#'
#' \eqn{x_i} is the beta coefficients for the i-th variant and
#' \eqn{z_i} is the latent variable representing the clusters.
#' \eqn{s_i} is a scaling parameters, showing where the variant is
#' on the line that goes through zero spanned by \eqn{\mathbf{\mu_k}}.
#' The \eqn{D_i} covariance matrix is a diagnonal with the standard
#' errors of the i-th variant squared in the diagonal.
#'
#' @param beta_df An \eqn{N x p} matrix of betas. Rows represent a variants and columns phenotypes.
#' @param se_df An \eqn{N x p} matrix of standard errors of the betas.
#' @param n_clust A positive integer for the number of clusters the method should compute.
#' @param control A list with further control variables.
#'
#' @details The control list contains the following named entries
#'
#' \describe{
#'   \item{\code{num_iter}}{Maximum number of iterations of the EM-algorithm. Default 1000.}
#'   \item{\code{eps_mu}}{Stopping tolerance for change in mu
#'   (mu represents the estimated cluster directions) between iterations. This is the
#'   maximum absolute column sum, so we stop if the maximum change over the clusters is below this threshold.
#'   Default is \code{1e-12}, if NULL then the algorithm completes exactly \code{num_iter} iterations.}
#'   \item{\code{num_restarts}}{Number of restarts, the method can end up in a local minima,
#'   we return the model with the highest log-likelihood. Default 10.}
#'   \item{\code{randomize_non_fixed}}{If an initial_mu is supplied, we still randomize the mu directions
#'   that are not marked as fixed, set this to \code{FALSE} and \code{num_restarts} to 1 when comparing a
#'   run with a fixed start. Default TRUE.}
#'   \item{\code{initial_mu}}{Initial guess for the clusters provided by the user. Default \code{NULL}.}
#'   \item{\code{fixed_mu}}{Logical vector same length as number of clusters and columns of initial_mu.
#'   This parameter is only used if initial_mu is specified. If \code{fixed_mu[i]} is \code{TRUE},
#'   then we do not update the parameters of the i-th cluster. This gives the user the flexibility to
#'   hard-code some clusters and allows the algorithm to estimate the rest freely.}
#'   \item{\code{verbose}}{Logical, if \code{TRUE} the method prints convergence related information
#'   in each iteration of the EM-algorithm.}
#'   \item{\code{verbose_c}}{Logical, if \code{TRUE} the method prints convergence related information
#'   at the end of the run.}
#'   \item{\code{reorder_clusters}}{Logical, the returned clusters are ordered by value of the first
#'   coordinate in the cluster. This is to ensure consistency between runs. The default is \code{TRUE}.
#'   If you specify some of your own cluster directions, that are fixed, you might want to make the
#'   order consitent between input and output.}
#' }
#'
#' @returns
#' A list with the values:
#'
#' \describe{
#'   \item{\code{mu_mat}}{A \eqn{p x K} matrix representing the clusters. Each column represents a cluster,
#'   the cluster vectors are all scaled to have length 1 computed with \eqn{l_2}-norm. The \eqn{\mu_k} cluster
#'   directions are not unique, since the same vector multiplied by -1 represents the same cluster. We orient
#'   the clusters such that the maximum absolute coordinate is positive.}
#'   \item{\code{gamma_mat}}{A \eqn{n x K} matrix representing the expected probabilities of variants
#'   belonging to the K classes. The values in each row sum to one.}
#'   \item{\code{alpha_mat}}{A vector of length \eqn{K} with positive values that sum to 1.
#'   These values are the estimated proportions for the categorical distribution of the latent variables.}
#'   \item{\code{s_mat}}{A \eqn{n x K} matrix of the estimated scaling parameters.}
#'   \item{\code{loglik}}{The marginal log-likelihood,
#'   \eqn{\sum_i \log \sum_k \alpha_k \phi(x_i; s_{ik}\mu_k, D_i)}, of the final parameters.}
#'   \item{\code{num_param}}{The number of free parameters: \eqn{p - 1} for each estimated unit vector
#'   \eqn{\mu_k} plus \eqn{K - 1} mixing weights. The s scaling parameters are not counted, since they are
#'   determined by \eqn{\mu_k}.}
#'   \item{\code{final_eps}}{Maximum absolute column sum difference for the last two estimated mu matrices. Can use this to
#'   determine if algorithm converged or not.}
#'   \item{\code{converged}}{\code{TRUE} if \code{final_eps} is below \code{eps_mu}.}
#'   \item{\code{BIC}}{Bayesian Information Criterion, \eqn{-2 \ell + m \log n}, where \eqn{\ell} is
#'   \code{loglik}, \eqn{m} is \code{num_param} and \eqn{n} is the number of variants.}
#'   \item{\code{legacyBIC}}{The BIC as computed by genclust 0.4.0 and earlier, kept so results can be
#'   compared with earlier analyses. It is \eqn{-2 Q + K p \log n}, where
#'   \eqn{Q = \sum_i \sum_k \gamma_{ik} \log(\alpha_k \phi(x_i; s_{ik}\mu_k, D_i))} is the expected
#'   complete-data log-likelihood, using the \eqn{\gamma_{ik}} from the last E-step and the final
#'   \eqn{\alpha_k}, \eqn{\mu_k} and \eqn{s_{ik}}, and \eqn{K p} counts every entry of \code{mu_mat} as a
#'   parameter. At convergence, \eqn{Q} equals the marginal log-likelihood minus the entropy of the cluster assignments,
#'   so it penalises uncertain assignments, and \eqn{K p} overcounts the free parameters. Prefer
#'   \code{BIC} for new analyses. With \code{num_restarts > 1}, the restart is now chosen by the marginal
#'   log-likelihood, so the returned fit, and hence \code{legacyBIC}, can differ from what 0.4.0 returned.}
#' }
#'
#' @note The inputs beta_df and se_df should be matrices.
#' @examples
#'
#' my_data <- example_dataset()
#' my_results <- genclust(beta_df = my_data[,c("beta1", "beta2")],
#'                        se_df = my_data[,c("se1", "se2")], n_clust = 2)
#' @export
genclust <- function(beta_df, se_df, n_clust,
                     control = list()) {
  # Sensible defaults or NULL
  con <- list(
    num_iter = 1000,
    eps_mu = 1e-12,
    num_restarts = 10,
    randomize_non_fixed = TRUE,
    initial_mu = NULL,
    # Used with initial_mu to specify that some
    # mus do not change and should be fixed
    fixed_mu = rep(FALSE, n_clust),
    verbose = FALSE,
    verbose_c = FALSE, # Only for convergence
    reorder_clusters = TRUE
  )
  nms <- names(con)
  # Overwrite with user supplied input!
  con[(nms_inp <- names(control))] <- control
  # Report input that we cannot use in control list
  if (length(no_nms <- nms_inp[!nms_inp %in% nms])) {
    warning("Unknown names in control: ", paste(no_nms, collapse = ", "))
  }

  # Use fixing of some mus if both inputs ar supplied
  use_fixing <- (!is.null(con$fixed_mu) & !is.null(con$initial_mu))

  if (ncol(beta_df) < 2) {
    stop("Too few beta variables, need at least two!")
  }

  # make sure these are matrices
  beta_df <- as.matrix(beta_df)
  se_df <- as.matrix(se_df)
  n_variants <- nrow(beta_df)
  n_variables <- ncol(beta_df)
  has_converged <- NULL #(Only computed if eps is not NULL)

  results_list <- list()
  for(outer_iter in seq_len(con$num_restarts)) {
    # Random initialization
    random_mu_mat <- matrix(0, ncol = n_clust, nrow = ncol(beta_df))
    for (i in seq_len(n_clust)) {
      # Uniform sampling on sphere is achieved with normal
      vec <- stats::rnorm(ncol(beta_df))
      random_mu_mat[, i] <- vec * (1 / norm(vec, type = "2"))
    }

    # Initialize mu and do some input checking
    if (!is.null(con$initial_mu)) {
      mu_mat <- con$initial_mu
      if (ncol(mu_mat) != n_clust) {
        stop("n_clust is not same as number of columns in initial_mu!")
        # It is not obvious how we should handle this, better to fail
      }
      if (nrow(mu_mat) != ncol(beta_df)) {
        stop("Input mu needs to have same number of variables as columns in beta_df!")
      }
      # Randomize non-fixed (this is the default behavior)
      # You have to set randomize_non_fixed to false, to truly set the intial mu
      if(con$randomize_non_fixed) {
        for (i in seq_len(n_clust)) {
          if(!con$fixed_mu[i]) {
            mu_mat[, i] <- random_mu_mat[, i]
          }
        }
      }
    } else {
      mu_mat <- random_mu_mat
    }

    # We can compute the s for the initial mus
    s_mat <- beta_df %*% mu_mat

    # alpha is the latent exptected values, we initially assume
    # that all clusters are equally likely
    alpha_mat <- matrix(1 / n_clust, ncol = n_clust, nrow = 1)

    # Initialise gamma as zero
    gamma_mat <- matrix(0, ncol = n_clust, nrow = n_variants)

    # Inverse variance weighted betas, (used in the computations)
    scaled_beta <- beta_df / (se_df * se_df)
    old_mu <- mu_mat
    for (i in seq_len(con$num_iter)) {
      # E-step vectorised over variants
      for (k in seq_len(n_clust)) {

        # Compute this_mu for the current k
        this_mu <- matrix(rep(mu_mat[,k], each = nrow(se_df)), nrow = nrow(se_df))*s_mat[, k]

        # Compute the density factor on log-scale for all j's simultaneously
        vec_d <- stats::dnorm(beta_df,
                              mean = this_mu,
                              sd = se_df,
                              log = TRUE)

        internal_sum_v <- rowSums(vec_d) + log(alpha_mat[1, k])

        # Update gamma_mat
        gamma_mat[, k] <- internal_sum_v
      }

      # Normalize gamma_mat in log space, then exponentiate
      max_val <- apply(gamma_mat, 1, max)
      gamma_mat <- exp(gamma_mat - matrix(rep(max_val, times = n_clust), ncol = n_clust))
      gamma_mat <- gamma_mat / rowSums(gamma_mat)
      # M-step (might need few iterations to estimate s and mu)
      # Currently only using 1 iteration
      # Step 1 alpha
      alpha_mat[1, ] <- colSums(gamma_mat) * (1 / n_variants)
      # Step 2 s and mu (one for each k)
      old_mu <- mu_mat
      for (k in seq_len(n_clust)) {
        # Only update non-fixed mus
        if (!use_fixing || !(con$fixed_mu[k])) {
          # Multiplying by s makes sure that sign is correct
          # This comes naturally from the derivation
          x_hat <- colSums((scaled_beta * gamma_mat[, k]) *
                             s_mat[, k])
          # Adjust directions by amount of inv-variance scaling
          # And s squared
          x_hat <- x_hat * (1 / colSums((1 / (se_df * se_df)) *
                                          gamma_mat[, k] *
                                          s_mat[, k] * s_mat[, k]))
          # Now we just scale to norm 1
          x_hat <- x_hat * (1 / norm(x_hat, type = "2"))
          mu_mat[, k] <- x_hat
        }
      }
      # Update s after we have updated mu
      s_mat <- beta_df %*% mu_mat
      norm_this_iter <- norm(mu_mat - old_mu, type = "O")
      if(con$verbose) {
        print(paste0("Run number: ", outer_iter,", Finished iteration: ", i))
        print(paste0("Mu difference (1-norm): ", norm_this_iter))
      }
      if(!is.null(con$eps_mu)) {
        has_converged <- FALSE
        if(norm_this_iter < con$eps_mu) {
          has_converged <- TRUE
          if(con$verbose | con$verbose_c) {
            print(paste0("Run number: ", outer_iter,",Done after iteration: ", i,
                         " since mu difference is smaller than eps_mu: ", con$eps_mu))
          }
          break
        }
      }
    } # End main loop
    if(!is.null(con$eps_mu)) {
      if(con$verbose_c) {
        if(has_converged) {
          print("Algorithm converged")
        }else{
          print("Algorithm did not converged")
        }
      }
    }
    ####################################################################
    # Postprocessing of the solution
    ####################################################################
    # Flip mu such that largest coordinate is positive (just a convention)
    for (i in seq_len(n_clust)) {
      ind_max <- which.max(abs(mu_mat[, i]))
      if (mu_mat[ind_max, i] < 0) {
        mu_mat[, i] <- -mu_mat[, i]
      }
    }

    # Recompute s to reflect the change in sign
    s_mat <- beta_df %*% mu_mat
    # Compute the marginal log-likelihood, sum_i log sum_k alpha_k phi_ik,
    # for the final parameters. It is used to choose between restarts and
    # for the BIC (heuristic for comparing number of clusters).
    log_joint <- matrix(0, nrow = n_variants, ncol = n_clust)
    for(j in seq_len(n_clust)) {
      this_mu <- matrix(rep(mu_mat[,j], each = nrow(se_df)),
                        nrow = nrow(se_df))*s_mat[, j]
      log_joint[, j] <- rowSums(stats::dnorm(beta_df,
                                             mean = this_mu,
                                             sd = se_df,
                                             log = TRUE)) +
        log(alpha_mat[1, j])
    }

    # Log-sum-exp over clusters for numerical stability
    max_val <- apply(log_joint, 1, max)
    loglik <- sum(max_val + log(rowSums(exp(log_joint - max_val))))

    # Legacy BIC (genclust <= 0.4.0), kept for comparison with earlier
    # analyses: expected complete-data log-likelihood, using gamma from the
    # last E-step, and K * p parameters.
    legacy_loglik <- sum(gamma_mat * log_joint)
    legacy_bic <- -2 * legacy_loglik + n_clust * ncol(beta_df) * log(n_variants)

    # Order the clusters according to magnitude of 1st coordinate.
    # This is an arbitrary choice, but should ensure consistent
    # order between runs on the same data.
    if(con$reorder_clusters) {
      cluster_order <- order(mu_mat[1,])
      # Now reorder all data that is based on the clusters
      mu_mat <- mu_mat[, cluster_order]
      gamma_mat <- gamma_mat[, cluster_order]
      alpha_mat <- alpha_mat[, cluster_order]
      s_mat <- s_mat[, cluster_order]
      if(use_fixing) {
        # Inform use that the order might have changed
        # from the input
        warning(paste0("Note that order of clusters might",
                       " be different from what was specified",
                       " in the input! Set reorder_clusters to",
                       " FALSE to change this behavior"))
      }
    }

    # Free parameters: each estimated unit vector mu_k has p - 1 degrees
    # of freedom, and the K mixing weights sum to one (K - 1). Fixed mus
    # are not estimated. We do not count s, as it is determined by mu.
    n_estimated_mu <- if (use_fixing) sum(!con$fixed_mu) else n_clust
    num_param <- n_estimated_mu * (ncol(beta_df) - 1) + (n_clust - 1)
    out_object <- list(mu_mat = mu_mat, gamma_mat = gamma_mat,
                       alpha_mat = alpha_mat, s_mat = s_mat,
                       loglik = loglik,
                       num_param = num_param,
                       final_eps = norm_this_iter,
                       converged = has_converged,
                       BIC = -2*loglik + num_param * log(nrow(beta_df)),
                       legacyBIC = legacy_bic
    )
    results_list[[outer_iter]] <- out_object
  }

  # Return lowest negative loglik
  min_ind <- which.min(sapply(results_list, function(x){-x$loglik}))

  return(results_list[[min_ind]])
}
