# Gaussian Laplace Toy dataset

A dataset containing two reference tables, simulated using either the a
Gaussian or a Laplace model.

## Usage

``` r
gaussian_laplace
```

## Format

Two lists `dataset_gaussian` and `dataset_laplace`, with entries:

- param:

  A matrix with 100,000 rows and 2 columns with the parameters used for
  the simulations

- sim:

  A data frame with the simulated summary statistics (350 columns) for
  each of the 100,000 rows of the param matrix.

- sim.fun:

  The simulation function used.

## Details

Each dataset contains 1000 lines. Parameters `mu` and `sigma` were drawn
uniformly between -10 and 10, and 1 and 4, respectively. For each set of
parameter:

- a Gaussian vector of size 350 was simulated with mean `mu` and
  standard deviation `sigma` using base function
  [`stats::rnorm`](https://rdrr.io/r/stats/Normal.html).

- a Laplace vector of size 350 was simulated with location `mu` and
  scale `sigma/sqrt(2)` using function
  [`VGAM::rlaplace`](https://rdrr.io/pkg/VGAM/man/laplaceUC.html). Then,
  for each vector, a set of 20 summary statistics was computed, taking
  the 20 first normalized L-moments using function
  [`lmom::samlmu`](https://rdrr.io/pkg/lmom/man/samlmu.html).
