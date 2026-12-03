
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
#> ℹ Loading metadata database✔ Loading metadata database ... done
#>  
#> → Package library at '/Library/Frameworks/R.framework/Versions/4.6/Resources/library'.
#> ℹ No downloads are needed
#> ✔ 1 pkg + 40 deps: kept 36 [4.6s]
library(spatbiome)
```

## Reporting bugs

If you find a bug, [open an issue on
GitHub](https://github.com/asmita112358/spatbiome/issues/new). Please
include:

- A minimal R example that reproduces the bug using simulated or
  shareable data.
- What you expected to happen and what happened, including the exact
  error or warning.
- The output of `packageVersion("spatbiome")` and `sessionInfo()`.

## Convert a data frame to a multitype point pattern

Use one row per point. The `x` and `y` columns give its coordinates, and
`cell_type` gives its type. The observation window describes the region
where points were recorded. This example uses a 100 by 80 rectangle.

``` r
cells <- data.frame(
  x = c(15, 32, 74, 21, 58, 85),
  y = c(12, 46, 24, 57, 35, 63),
  cell_type = c("T_cell", "T_cell", "T_cell", "B_cell", "B_cell", "B_cell")
)

image_window <- spatstat.geom::owin(xrange = c(0, 100), yrange = c(0, 80))

cells_ppp <- spatstat.geom::ppp(
  x = cells$x,
  y = cells$y,
  window = image_window,
  marks = factor(cells$cell_type)
)

levels(spatstat.geom::marks(cells_ppp))
#> [1] "B_cell" "T_cell"
```

`cells_ppp` is ready to pass to `ARShift()` with `i = "T_cell"` and
`j = "B_cell"`.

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
res <- ARShift(data = X, i = "1", j = "2", n_perm = 499, workers = 2, type = "hom")
res
#> $p
#> [1] 0.66
#> 
#> $K
#>  [1] 0.000000e+00 0.000000e+00 3.050082e-05 9.150247e-05 3.965107e-04
#>  [6] 7.015189e-04 1.006527e-03 1.418067e-03 1.773758e-03 2.574436e-03
#> [11] 3.301849e-03 3.889896e-03 4.436804e-03 4.994011e-03 5.818115e-03
#> [16] 6.330628e-03 7.124290e-03 7.957739e-03 8.863316e-03 1.014697e-02
#> [21] 1.113674e-02 1.227787e-02 1.347574e-02 1.499429e-02 1.638944e-02
#> [26] 1.777474e-02 1.935588e-02 2.082422e-02 2.232978e-02 2.386958e-02
#> [31] 2.585193e-02 2.764077e-02 3.006986e-02 3.169951e-02 3.359233e-02
#> [36] 3.541599e-02 3.724895e-02 3.881927e-02 4.123451e-02 4.337575e-02
#> [41] 4.567119e-02 4.783392e-02 5.021363e-02 5.284607e-02 5.513789e-02
#> [46] 5.737658e-02 5.953936e-02 6.173257e-02 6.431897e-02 6.701376e-02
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
res <- ARShift(data = X, i = "1", j = "2", n_perm = 499, workers = 2, type = "hom")
res
#> $p
#> [1] 0.002
#> 
#> $K
#>  [1] 0.000000e+00 3.392763e-05 1.526743e-04 3.053487e-04 7.124803e-04
#>  [6] 1.123312e-03 1.664978e-03 2.318572e-03 3.041619e-03 3.795283e-03
#> [11] 4.653349e-03 5.562601e-03 6.788188e-03 7.776524e-03 9.365525e-03
#> [16] 1.055813e-02 1.191282e-02 1.302366e-02 1.467405e-02 1.662425e-02
#> [21] 1.854630e-02 2.063873e-02 2.292441e-02 2.475526e-02 2.686093e-02
#> [26] 2.913203e-02 3.151159e-02 3.363915e-02 3.620245e-02 3.877199e-02
#> [31] 4.138669e-02 4.361261e-02 4.618609e-02 4.861413e-02 5.107513e-02
#> [36] 5.389573e-02 5.642106e-02 5.946465e-02 6.220820e-02 6.474111e-02
#> [41] 6.773187e-02 7.060134e-02 7.367129e-02 7.653817e-02 7.918455e-02
#> [46] 8.223215e-02 8.542124e-02 8.787143e-02 9.126996e-02 9.471891e-02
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
