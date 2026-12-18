# Get p value from diagnostic

Computes the empirical p values for a set of scores.

## Usage

``` r
get_p_val_vec(diagnostic.calib, diagnostic.test)
```

## Arguments

- diagnostic.calib:

  a matrix of calibration scores, size Ncalib x Nscores.

- diagnostic.test:

  a vector of test scores, length Nscores.

## Value

A vector of p values of length Nscores.
