# Compute power

Computes the power of a test.

## Usage

``` r
compute_power(gfit_obj, level = 0.05)
```

## Arguments

- gfit_obj:

  an object from the
  [`gfit`](https://pbastide.github.io/abcgof/reference/gfit.md) or
  [`postgfit`](https://pbastide.github.io/abcgof/reference/postgfit.md)
  functions.

- level:

  the level of the test. Default to 0.05.

## Value

The same object, with an added power slot.
