
<!-- README.md is generated from README.Rmd. Please edit that file -->

# spatbiome

A collection of functions for spatial analysis of microbiome data.
Currently contains ARShift, a random shift test for bivariate point
patterns.

## Update Nov 27, 2026

spatbiome is now available on CRAN.

## Installation

You can install the development version of spatbiome from
[GitHub](https://github.com/) with:

``` r
pak::pak("asmita112358/spatbiome", dependencies = TRUE)
#> ✔ Updated metadata database: 7.39 MB in 11 files.
#> ℹ Updating metadata database✔ Updating metadata database ... done
#>  
#> → Package library at '/Library/Frameworks/R.framework/Versions/4.6/Resources/library'.
#> → Will update 1 package.
#> → Will download 1 package with unknown size.
#> + spatbiome 0.1.0 → 0.1.0 👷🏾‍♀️🔧 ⬇ (GitHub: e224238)
#> ℹ Getting 1 pkg with unknown size
#> ✔ Got spatbiome 0.1.0 (source) (583.92 kB)
#> ℹ Packaging spatbiome 0.1.0
#> ✔ Packaged spatbiome 0.1.0 (363ms)
#> ℹ Building spatbiome 0.1.0
#> ✔ Built spatbiome 0.1.0 (542ms)
#> ✔ Installed spatbiome 0.1.0 (github::asmita112358/spatbiome@e224238) (27ms)
#> ✔ 1 pkg + 61 deps: kept 53, upd 1, dld 1 (NA B) [19s]
library(spatbiome)
```

## Data generating functions and simulation scripts

The package includes the data-generating functions in scripts/datagen.R.
To locate this script and the results_in_paper directory in your
installed copy of spatbiome, run

``` r
system.file("results_in_paper", package = "spatbiome")
#> [1] "/Library/Frameworks/R.framework/Versions/4.6/Resources/library/spatbiome/results_in_paper"
system.file("scripts", package = "spatbiome")
#> [1] "/Library/Frameworks/R.framework/Versions/4.6/Resources/library/spatbiome/scripts"
```

These commands return the full paths to the files and directory. Open
datagen.R in RStudio with:

``` r
file.edit(system.file("scripts", "datagen.R", package = "spatbiome"))
```

An example data generating function is provided below. The function
`generate_LGCP` generates two Log Gaussian Cox Processes (LGCPs) in a
specified window. The user can choose to generate independent point
patterns or dependent point patterns where points of type 2 are placed
close to points of type 1.

``` r
generate_LGCP <- function(win, corrfun = "exponential",mu = 5, scale = 0.1, dependant = FALSE){

  data1 <- spatstat.random::rLGCP(corrfun, mu = mu, win = win, scale = scale, var = 1)

  if(dependant == FALSE){
    data2 <- spatstat.random::rLGCP(corrfun, mu = mu, win = win, scale = scale, var = 1)
  } else {
    data2 <- data1
    runif_sh <- spatstat.random::runifdisc(data1$n, radius = 0.1)
    data2$x <- data1$x + runif_sh$x
    data2$y <- data1$y + runif_sh$y

    keep <- spatstat.geom::inside.owin(data2$x, data2$y, win)
    data2 <- data2[keep]
  }

  spatstat.geom::marks(data1) <- factor(rep(1, spatstat.geom::npoints(data1)), levels = c(1, 2))
  spatstat.geom::marks(data2) <- factor(rep(2, spatstat.geom::npoints(data2)), levels = c(1, 2))

  data_all <- spatstat.geom::superimpose(data1, data2, W = win)
  spatstat.geom::marks(data_all) <- factor(spatstat.geom::marks(data_all), levels = c(1, 2))

  return(data_all)
}
```

## Example 1. Null hypothesis: independent point patterns

This is a basic example which demonstrates the implementation of ARShift
for two independent Log Gaussian point processes. The null hypothesis is
that the two point patterns are independent.

``` r
library(ggplot2)
X <- generate_LGCP(win = spatstat.geom::owin(c(0, 1), c(0, 1)), corrfun = "exponential", mu = 5, scale = 0.1, dependant = FALSE)
plot_X <- data.frame(X)
ggplot(plot_X, aes(x = x, y = y, color = marks)) + 
  geom_point() +
  labs(title = "Simulated independent LGCP", x = "X coordinate", y = "Y coordinate", color = "Point Type") +
  theme_minimal()
```

<img src="man/figures/README-unnamed-chunk-5-1.png" alt="" width="70%" />
Change the number of workers according to the number of cores available
in your machine.

``` r
res <- ARShift(data = X, i = "1", j = "2", n_perm = 499, workers = 5, type = "hom")
res
#> $p
#> [1] 0.58
#> 
#> $K
#>  [1] 0.000000e+00 4.151359e-05 7.264877e-05 2.075679e-04 3.736223e-04
#>  [6] 5.500550e-04 7.873294e-04 1.119438e-03 1.399655e-03 1.690250e-03
#> [11] 2.252800e-03 2.823212e-03 3.259479e-03 3.905780e-03 4.418819e-03
#> [16] 5.149775e-03 5.643988e-03 6.416189e-03 7.403278e-03 8.328365e-03
#> [21] 9.334767e-03 1.043507e-02 1.151158e-02 1.260919e-02 1.369649e-02
#> [26] 1.507625e-02 1.661211e-02 1.817178e-02 1.985225e-02 2.135672e-02
#> [31] 2.275690e-02 2.436544e-02 2.600962e-02 2.758251e-02 2.957649e-02
#> [36] 3.144905e-02 3.334557e-02 3.536367e-02 3.755264e-02 3.945873e-02
#> [41] 4.133838e-02 4.339123e-02 4.560763e-02 4.768318e-02 5.005764e-02
#> [46] 5.280454e-02 5.529672e-02 5.763978e-02 6.014651e-02 6.285482e-02
#> 
#> $r
#>  [1] 0.000000000 0.003061224 0.006122449 0.009183673 0.012244898 0.015306122
#>  [7] 0.018367347 0.021428571 0.024489796 0.027551020 0.030612245 0.033673469
#> [13] 0.036734694 0.039795918 0.042857143 0.045918367 0.048979592 0.052040816
#> [19] 0.055102041 0.058163265 0.061224490 0.064285714 0.067346939 0.070408163
#> [25] 0.073469388 0.076530612 0.079591837 0.082653061 0.085714286 0.088775510
#> [31] 0.091836735 0.094897959 0.097959184 0.101020408 0.104081633 0.107142857
#> [37] 0.110204082 0.113265306 0.116326531 0.119387755 0.122448980 0.125510204
#> [43] 0.128571429 0.131632653 0.134693878 0.137755102 0.140816327 0.143877551
#> [49] 0.146938776 0.150000000
#> 
#> $n_attempts
#> [1] 549
#> 
#> $n_valid
#> [1] 549
#> 
#> $n_perm
#> [1] 499
```

## Example 2. Alternative hypothesis: co-clustering point patterns

Here, points of type 2 are placed close to points of type 1 to mimic
association between point types.

``` r
X <- generate_LGCP(win = spatstat.geom::owin(c(0, 1), c(0, 1)), corrfun = "exponential", mu = 5, scale = 0.1, dependant = TRUE)
plot_X <- data.frame(X)
ggplot(plot_X, aes(x = x, y = y, color = marks)) + 
  geom_point() +
  labs(title = "Simulated dependent LGCP", x = "X coordinate", y = "Y coordinate", color = "Point Type") +
  theme_minimal()
```

<img src="man/figures/README-unnamed-chunk-7-1.png" alt="" width="70%" />

``` r
res <- ARShift(data = X, i = "1", j = "2", n_perm = 499, workers = 5, type = "hom")
res
#> $p
#> [1] 0.002
#> 
#> $K
#>  [1] 0.000000e+00 7.068137e-05 2.473848e-04 6.432005e-04 9.720387e-04
#>  [6] 1.453854e-03 2.165531e-03 2.972161e-03 3.813761e-03 4.723314e-03
#> [11] 5.756169e-03 6.833313e-03 8.169186e-03 9.470278e-03 1.097053e-02
#> [16] 1.248393e-02 1.417692e-02 1.584232e-02 1.768235e-02 1.954004e-02
#> [21] 2.152629e-02 2.374767e-02 2.602993e-02 2.822978e-02 3.065850e-02
#> [26] 3.350721e-02 3.609881e-02 3.852321e-02 4.110192e-02 4.410003e-02
#> [31] 4.688598e-02 4.955700e-02 5.246489e-02 5.547793e-02 5.828361e-02
#> [36] 6.115070e-02 6.391120e-02 6.687200e-02 7.000558e-02 7.299550e-02
#> [41] 7.596215e-02 7.922387e-02 8.243742e-02 8.551371e-02 8.903540e-02
#> [46] 9.247150e-02 9.579285e-02 9.917336e-02 1.026472e-01 1.061913e-01
#> 
#> $r
#>  [1] 0.000000000 0.003061224 0.006122449 0.009183673 0.012244898 0.015306122
#>  [7] 0.018367347 0.021428571 0.024489796 0.027551020 0.030612245 0.033673469
#> [13] 0.036734694 0.039795918 0.042857143 0.045918367 0.048979592 0.052040816
#> [19] 0.055102041 0.058163265 0.061224490 0.064285714 0.067346939 0.070408163
#> [25] 0.073469388 0.076530612 0.079591837 0.082653061 0.085714286 0.088775510
#> [31] 0.091836735 0.094897959 0.097959184 0.101020408 0.104081633 0.107142857
#> [37] 0.110204082 0.113265306 0.116326531 0.119387755 0.122448980 0.125510204
#> [43] 0.128571429 0.131632653 0.134693878 0.137755102 0.140816327 0.143877551
#> [49] 0.146938776 0.150000000
#> 
#> $n_attempts
#> [1] 549
#> 
#> $n_valid
#> [1] 549
#> 
#> $n_perm
#> [1] 499
```
