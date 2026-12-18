# Mean kNN for one new point

Compute the mean kNN for the new point with respect to the data set of
reference for various values of k.

## Usage

``` r
meankNN(new, set.ref, k_all, ...)
```

## Arguments

- new:

  The vector that represents the new point

- set.ref:

  The ensemble of points in the reference data set (row by row :
  `set.ref[j,]` represents the j_th point)

- k_all:

  specify the values of k

- ...:

  further arguments to be passed to the function (ignored).

## Value

vector of mean kNN values for the new point with the respect to the
reference data set, for each k in k_all.
