#' Create cluster summary plots, barplot of projections onto
#' cluster directions and heatmaps, ordered per distance along
#' cluster direction.
#'
#' @description
#' This method takes as input results from the genclust
#' clustering methods and the beta matrix that was
#' supplied for the run of the clustering method.
#'
#' @param beta_df An \eqn{N x p} matrix of betas. Rows represent a variants and columns phenotypes.
#' @param cluster_results An object from a call to \code{genclust}.
#'
#' @returns
#' A list with two \code{ggplot} objects.
#'
#' @examples
#'
#' my_data <- example_dataset()
#' my_results <- genclust(beta_df = my_data[,c("beta1", "beta2")],
#'                        se_df = my_data[,c("se1", "se2")], n_clust = 2)
#' cluster_p <- cluster_summary_plots(my_data[,c("beta1", "beta2")],
#'                                    my_results)
#' @export
cluster_summary_plots <- function(beta_df, cluster_results) {

  # Helper function
  get_maximum_class_scalar <- function(gamma_mat, s_mat) {
    best_class <- apply(gamma_mat, MARGIN = 1, which.max)
    sign_vector <- rep(0, nrow(gamma_mat))
    for(i in seq_len(nrow(gamma_mat))) {
      sign_vector[i] <- s_mat[i, best_class[i]]
    }
    return(list(best_class = best_class,sign_vector = sign_vector))
  }

  sign_mat <- get_maximum_class_scalar(cluster_results$gamma_mat,
                                     cluster_results$s_mat)

  # Need to reorder by sign w.r.t. mu
  beta_df_s <- beta_df * (1 / sign(sign_mat$sign_vector))

  #colnames(beta_df_s) <- types_use

  # make one heatmap per cluster and patch them together
  df_order <- data.frame(bclass = sign_mat$best_class,
                         s_abs = abs(sign_mat$sign_vector))

  # Order by two columns
  order_index <- order(df_order$bclass, df_order$s_abs)
  df_order[order_index,]

  #########################################################
  # Barplot of cluster scalars
  #########################################################

  # plot of s values
  s_df <- df_order[order_index,]
  s_tab <- table(s_df$bclass)
  s_df$order_in_cluster <- unlist(lapply(s_tab, function(x){1:x}))

  gp_col <- ggplot2::ggplot(data = s_df, ggplot2::aes(x = order_in_cluster, y = s_abs, fill = factor(bclass))) +
    ggplot2::geom_col() + ggplot2::facet_wrap(~bclass, ncol = 1) +
    ggplot2::theme_bw() + ggplot2::ggtitle("Scaling parameter per cluster", "Cluster specific effects") +
    ggplot2::xlab("Index in cluster by s order") + ggplot2::ylab("abs(s)") +
    ggplot2::theme(legend.position = "top") + ggplot2::theme(legend.title = ggplot2::element_blank())

  #########################################################
  # Heatmap
  #########################################################

  # Remap to long format
  beta_plot <- beta_df_s[order_index, ]

  beta_plot <- cbind(beta_plot, s_df)
  colnames_use <- colnames(beta_plot)[-((ncol(beta_plot)-2):ncol(beta_plot))]
  df.l <- tidyr::pivot_longer(beta_plot, tidyselect::all_of(colnames_use), names_to = "key", values_to = "value")

  hm_plot <- ggplot2::ggplot(df.l, ggplot2::aes(x = factor(order_in_cluster), y = factor(key, levels = colnames(beta_df)))) +
    ggplot2::geom_tile(ggplot2::aes(fill = value)) +
    ggplot2::scale_fill_gradient2(low = "green",mid="white", high = "red") +
    ggplot2::facet_grid(cols = ggplot2::vars(bclass), scales = "free_x", space = "free_x")+
    ggplot2::theme(panel.grid.major = ggplot2::element_blank(), panel.grid.minor = ggplot2::element_blank()) +
    ggplot2::ylab("") + ggplot2::xlab("") + ggplot2::theme(legend.position = "top") +
    ggplot2::theme(legend.title = ggplot2::element_blank()) +
    ggplot2::ggtitle("Variant cluster effects (projection on cluster direction)",
                     "Variants sorted by magnitude in cluster direction")

  return(list(scales_per_cluster = gp_col,
              cluster_heatmap = hm_plot))
}

#' Visualize the vectors representing the clusters from
#' a call to genclust.
#'
#' @description
#' This method takes as input the mu_mat variable
#' from a call to genclust. These are the cluster
#' directions found by the method.
#'
#' @param mu_mat Matrix with cluster vectors as columns.
#' @param var_names Optional argument for names of the variables
#'                  (names of columns/variables in the beta matrix).
#' @param ncol Optional number of columns in the final plot, default 1.
#'
#' @returns
#' A \code{patchwork} assembly of \code{ggplot} plots.
#'
#' @examples
#'
#' my_data <- example_dataset()
#' my_results <- genclust(beta_df = my_data[,c("beta1", "beta2")],
#'                        se_df = my_data[,c("se1", "se2")], n_clust = 2)
#' clusters <- plot_classes(my_results$mu_mat)
#' @export
plot_classes <- function(mu_mat, var_names = NULL, ncol = 1) {
  gp_list <- list()
  for (i in 1:ncol(mu_mat)) {
    dmy_names <- paste0("Var", 1:nrow(mu_mat))
    df <- data.frame(
      variable = factor(dmy_names,
                        levels = dmy_names),
      value = mu_mat[, i]
    )
    if(!is.null(var_names)) {
      df$variable <- factor(var_names, levels = var_names)
    }
    gp_list[[i]] <- ggplot2::ggplot(df, ggplot2::aes(x = variable, y = value)) +
      ggplot2::geom_col() + ggplot2::theme_bw() + ggplot2::ggtitle(paste0("Cluster number: ", i)) +
      ggplot2::ylim(c(-1, 1)) + ggplot2::geom_hline(yintercept = 0) + ggplot2::xlab("")
  }
  return(patchwork::wrap_plots(gp_list, ncol = ncol))
}

#' Bayesian information criterion (BIC) for choosing the number of clusters
#'
#' @description
#' This function takes as input betas, coefficients from genetic
#' associations and the corresponding standard errors like \code{genclust}.
#' The method runs for the maximum number of clusters to try, and returns
#' a plot showing the BIC. The BIC curve can guide the user in choosing
#' the number of clusters for analysis.
#'
#' @param beta_df An \eqn{N x p} matrix of betas. Rows represent a variants and columns phenotypes.
#' @param se_df An \eqn{N x p} matrix of standard errors of the betas.
#' @param max_n_clust A positive integer for the maximum number of clusters to run.
#' @param verbose Logical, if \code{TRUE} print progress for each number of clusters.
#' @param control A list with further control variables passed to \code{genclust}, see \code{\link{genclust}}.
#'
#' @returns
#' An object with the results from the run and a \code{ggplot} object for visualizing the BIC curve.
#'
#' \describe{
#'   \item{\code{runs}}{A list of \code{max_n_clust} outputs from \code{genclust}, one for each number of clusters}
#'   \item{\code{bic_plot}}{A \code{ggplot} object of the BIC curve}
#' }
#'
#' @note The inputs beta_df and se_df should be matrices.
#' @examples
#'
#' my_data <- example_dataset()
#' my_results <- bic_analysis(beta_df = my_data[,c("beta1", "beta2")],
#'                            se_df = my_data[,c("se1", "se2")], max_n_clust = 8)
#' @export
bic_analysis <- function(beta_df, se_df, max_n_clust, verbose = FALSE,
                         control = list()) {
  cluster_counts <- seq_len(max_n_clust)
  # Run for each number of clusters
  all_res <- lapply(cluster_counts,
                    function(x) {
      if(verbose) {
        print(paste0("Running genclust for ", x,
                     " clusters.\n(max number of clusters in this run: ",
                     max_n_clust, ")"))
      }
      res_out <- genclust::genclust(beta_df = beta_df,
                                    se_df = se_df, n_clust = x,
                                    control = control)
    return(res_out)
  })

  BIC_vec <- sapply(all_res, function(x){x$BIC})
  plot_df <- data.frame(num_clust = factor(cluster_counts),
                        y = BIC_vec)

  gp <- ggplot2::ggplot(data = plot_df, ggplot2::aes(x = num_clust, y = y)) +
    ggplot2::geom_point() + ggplot2::ggtitle("BIC per number of clusters") +
    ggplot2::theme_bw() + ggplot2::xlab("Number of clusters") + ggplot2::ylab("BIC")
  return(list(runs = all_res,
              bic_plot = gp))
}
