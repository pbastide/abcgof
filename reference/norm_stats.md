# Normalize the reference table

This function applies the `norm` function to each of the Ntrain columns
of the training `sumstat` matrix. It then normalize each column of both
the `target` and `sumstat` matrices by dividing them by the norm:

`target[, j] = target[, j] / norm(sumstat[, j])` and
`sumstat[, j] = sumstat[, j] / norm(sumstat[, j])`

## Usage

``` r
norm_stats(target, sumstat, norm = sd)
```

## Arguments

- target:

  a matrix of observations, with dimension Nobs x Nstats.

- sumstat:

  a matrix of summary statistics from the training set, with dimension
  Ntrain x Nstats.

- norm:

  the normalization function. Default to
  [`sd`](https://rdrr.io/r/stats/sd.html).

## Value

A list, with the normalized `target` and `sumstat` matrices.
