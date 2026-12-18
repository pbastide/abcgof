# Get p value from diagnostic

Computes the empirical p values for a set of scores.

## Usage

``` r
get_p_val(diagnostic.calib, diagnostic.test)
```

## Arguments

- diagnostic.calib:

  a matrix of calibration scores, size Ncalib x Nscores.

- diagnostic.test:

  a matrix of test scores, size Ntest x Nscores.

## Value

A matrix of p values, size Ntest x Nscores.
