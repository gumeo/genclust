
<!-- README.md is generated from README.Rmd. Please edit that file -->

# genclust

<!-- badges: start -->

<!-- badges: end -->

> **Note:** The package will be submitted to CRAN when the accompanying manuscript is accepted.

`genclust` is a package that implements methods to cluster genetic
variants based on phenotype associations.

We assume that we have a set of variants that associate with a common
trait, or e.g. all variants that associate with the traits that we are
investigating.

## Installation

Install the development version from GitHub with `remotes` (or `devtools`):

``` r
# install.packages("remotes")
remotes::install_github("gumeo/genclust")
```

Since the repository is private, you need a GitHub personal access token with
access to it, e.g. set as the `GITHUB_PAT` environment variable or passed via
the `auth_token` argument.

Alternatively, clone the repository and install from the local source:

``` r
remotes::install_local("path/to/genclust")
```

## Example

This is a basic example which runs on simulated data:

``` r
library(genclust)
set.seed(42)
all_dat <- example_dataset()
# Only use two clusters for this simple example
all_dat <- all_dat[all_dat$cluster_index %in% c(1,3),]
my_results <- genclust(beta_df = all_dat[,c("beta1", "beta2")],
                       se_df = all_dat[,c("se1", "se2")], n_clust = 2,
                       control = list(num_iter = 100))

# Let' look at the data
plot(all_dat$beta1, all_dat$beta2, col = all_dat$cluster_index,
     asp = 1, main = "Simulated data with 2 clusters/directions\nCrosses represent 1 SE",
     xlab = "beta_1", ylab = "beta_2")
abline(0, 1)
abline(h = 0)
abline(v = 0)
segments(
    all_dat$beta1, all_dat$beta2 - all_dat$se2,
    all_dat$beta1, all_dat$beta2 + all_dat$se2,
    col = all_dat$cluster_index
)
segments(
    all_dat$beta1 - all_dat$se1, all_dat$beta2,
    all_dat$beta1 + all_dat$se1, all_dat$beta2,
    col = all_dat$cluster_index
)
# Plot mu on top
arrows(0, 0, x1 = my_results$mu_mat[1, 1], y1 = my_results$mu_mat[2, 1], col = 'blue', lwd = 2)
arrows(0, 0, x1 = my_results$mu_mat[1, 2], y1 = my_results$mu_mat[2, 2], col = 'blue', lwd = 2)
```

<img src="man/figures/README-example-1.png" width="100%" />

``` r

# We can see the clusters (each column is a cluster)
print(my_results$mu_mat)
#>              [,1]      [,2]
#> [1,] -0.005416384 0.6783642
#> [2,]  0.999985331 0.7347258
print(str(my_results))
#> List of 10
#>  $ mu_mat   : num [1:2, 1:2] -0.00542 0.99999 0.67836 0.73473
#>  $ gamma_mat: num [1:100, 1:2] 0.985 1 0.997 0.998 0.363 ...
#>  $ alpha_mat: num [1:2] 0.519 0.481
#>  $ s_mat    : num [1:100, 1:2] 1.194 -0.591 0.379 0.726 0.301 ...
#>   ..- attr(*, "dimnames")=List of 2
#>   .. ..$ : chr [1:100] "1" "2" "3" "4" ...
#>   .. ..$ : NULL
#>  $ loglik   : num 51.2
#>  $ num_param: num 3
#>  $ final_eps: num 7.75e-13
#>  $ converged: logi TRUE
#>  $ BIC      : num -88.7
#>  $ legacyBIC: num -39.7
#> NULL

################################################
# Some example plotting functionality
################################################

# Get an idea of the number of variants per cluster
barplot(my_results$alpha_mat*nrow(all_dat), 
        main = "Estimated number of variants per cluster")
```

<img src="man/figures/README-example-2.png" width="100%" />

``` r

# Look at the probabilities (Do variants fall cleanly into clusters?)
heatmap(my_results$gamma_mat)

# Plot the classes
plot_classes(my_results$mu_mat)
```

<img src="man/figures/README-example-3.png" width="100%" /><img src="man/figures/README-example-4.png" width="100%" />

``` r

# Summary plots
c_plots <- cluster_summary_plots(all_dat[,c("beta1", "beta2")], my_results)

# Scalars in cluster
c_plots$scales_per_cluster
```

<img src="man/figures/README-example-5.png" width="100%" />

``` r

# Heatmap of clusters, ordered by magnitude along cluster direction
c_plots$cluster_heatmap
```

<img src="man/figures/README-example-6.png" width="100%" />

``` r

################################################
# Assess number of clusters
################################################

my_bic <- bic_analysis(beta_df = all_dat[,c("beta1", "beta2")],
                       se_df = all_dat[,c("se1", "se2")], max_n_clust = 8)
print(my_bic$bic_plot)
```

<img src="man/figures/README-example-7.png" width="100%" />
