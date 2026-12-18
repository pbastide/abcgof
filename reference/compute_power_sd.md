# Compute power

Computes the approximate standard deviation of the power. This estimate
ignores the variability of the pvalues themselves, and is probably too
small.

## Usage

``` r
compute_power_sd(gfit_obj)
```

## Arguments

- gfit_obj:

  an object from the
  [`gfit`](https://pbastide.github.io/abcgof/reference/gfit.md) or
  [`postgfit`](https://pbastide.github.io/abcgof/reference/postgfit.md)
  functions.

## Value

The same object, with an added pow_sd slot.
