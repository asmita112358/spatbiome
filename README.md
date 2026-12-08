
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
#> ✔ 1 pkg + 40 deps: kept 33 [4.7s]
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

ARShift uses a point process object as input. The following section
describes how to convert a data frame or a matrix to a ppp object. The
`x` and `y` columns give its coordinates, and `cell_type` gives its
type. The observation window describes the region where points were
recorded. This example uses a 100 by 80 rectangle.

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
#> [1] 0.654
#> 
#> $K
#>  [1] 0.000000e+00 0.000000e+00 8.056719e-05 2.215598e-04 3.826942e-04
#>  [6] 6.058702e-04 9.482808e-04 1.443427e-03 1.969597e-03 2.593992e-03
#> [11] 3.157891e-03 3.652611e-03 4.287687e-03 4.926861e-03 5.748123e-03
#> [16] 6.719006e-03 7.830554e-03 8.828962e-03 1.013015e-02 1.116085e-02
#> [21] 1.229127e-02 1.353437e-02 1.455717e-02 1.607162e-02 1.746769e-02
#> [26] 1.869252e-02 1.978566e-02 2.118306e-02 2.282529e-02 2.477596e-02
#> [31] 2.620673e-02 2.814317e-02 3.000373e-02 3.205939e-02 3.437448e-02
#> [36] 3.649155e-02 3.832423e-02 4.056550e-02 4.290330e-02 4.521989e-02
#> [41] 4.751388e-02 4.966561e-02 5.190572e-02 5.449307e-02 5.683678e-02
#> [46] 5.965167e-02 6.260731e-02 6.508965e-02 6.851781e-02 7.136726e-02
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
#>  [1] 0.0000000000 0.0000000000 0.0001116445 0.0003349336 0.0004918502
#>  [6] 0.0009384283 0.0014966509 0.0019804438 0.0027619555 0.0033201781
#> [11] 0.0042505492 0.0049948460 0.0059996467 0.0069345848 0.0078355351
#> [16] 0.0091752694 0.0107161883 0.0119584492 0.0131865389 0.0147495623
#> [21] 0.0162923771 0.0185073162 0.0204723762 0.0223656335 0.0247204037
#> [26] 0.0268746762 0.0292029170 0.0315411107 0.0340364636 0.0359291815
#> [31] 0.0382798603 0.0406879649 0.0438688394 0.0463784459 0.0494076707
#> [36] 0.0518114281 0.0544045036 0.0572338668 0.0603911338 0.0640288306
#> [41] 0.0673228924 0.0701123576 0.0732434710 0.0763411526 0.0795704313
#> [46] 0.0826185254 0.0854833545 0.0884039599 0.0918704650 0.0955247400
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

## Example 3. Alternative hypothesis: co-clustering point patterns in an irregular window

Example irregular window is loaded from package MiSA. As in example 2,
points of type 2 are placed close to points of type 1 to mimic
association between point types.

``` r
#remotes::install_github("liuruoqian/MiSA", build_vignettes = TRUE)
library(MiSA)
W <- example_window
W_new <- example_window

#Optional downscaling. Results in manuscript use downscaled version.
W_new$bdry[[1]]$x <- scale(W$bdry[[1]]$x, center = 0, scale = 6000)
W_new$bdry[[1]]$y <- scale(W$bdry[[1]]$y, center = 0, scale = 6000)
W_new$xrange <- range(W_new$bdry[[1]]$x)
W_new$yrange <- range(W_new$bdry[[1]]$y)

X <- generate_LGCP(win = W_new, corrfun = "exponential", mu = 5.5, scale = 0.1, dependant = TRUE)
plot_X <- data.frame(X)
ggplot(plot_X, aes(x = x, y = y, color = marks)) +
  geom_point() +
  labs(title = "Simulated dependent LGCP in irregular window", x = "X coordinate", y = "Y coordinate", color = "Point Type") +
  theme_minimal()
```

<img src="man/figures/README-unnamed-chunk-9-1.png" alt="" width="70%" />

``` r
res <- ARShift(data = X, i = "1", j = "2", n_perm = 499, workers = 2, type = "hom")
res
#> $p
#> [1] 0.002
#> 
#> $K
#>  [1] 0.000000e+00 2.450021e-05 1.878349e-04 3.593364e-04 7.186728e-04
#>  [6] 1.094343e-03 1.568013e-03 2.104466e-03 2.678641e-03 3.333617e-03
#> [11] 4.155972e-03 5.013479e-03 5.990078e-03 7.046909e-03 8.069307e-03
#> [16] 9.106498e-03 1.041048e-02 1.176022e-02 1.299569e-02 1.430777e-02
#> [21] 1.585732e-02 1.755124e-02 1.900608e-02 2.058880e-02 2.245377e-02
#> [26] 2.437298e-02 2.612617e-02 2.817098e-02 3.014131e-02 3.229257e-02
#> [31] 3.447134e-02 3.678873e-02 3.906717e-02 4.136038e-02 4.362726e-02
#> [36] 4.564894e-02 4.825804e-02 5.065025e-02 5.337431e-02 5.612126e-02
#> [41] 5.885237e-02 6.118188e-02 6.362488e-02 6.631092e-02 6.908057e-02
#> [46] 7.171101e-02 7.456519e-02 7.704305e-02 7.992918e-02 8.291772e-02
#> 
#> $r
#>  [1] 0.000000000 0.002505016 0.005010032 0.007515047 0.010020063 0.012525079
#>  [7] 0.015030095 0.017535111 0.020040126 0.022545142 0.025050158 0.027555174
#> [13] 0.030060190 0.032565205 0.035070221 0.037575237 0.040080253 0.042585269
#> [19] 0.045090284 0.047595300 0.050100316 0.052605332 0.055110348 0.057615363
#> [25] 0.060120379 0.062625395 0.065130411 0.067635427 0.070140442 0.072645458
#> [31] 0.075150474 0.077655490 0.080160506 0.082665521 0.085170537 0.087675553
#> [37] 0.090180569 0.092685585 0.095190600 0.097695616 0.100200632 0.102705648
#> [43] 0.105210664 0.107715679 0.110220695 0.112725711 0.115230727 0.117735743
#> [49] 0.120240758 0.122745774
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
