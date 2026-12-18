# New k-dist

Compute the new k-dist for a point in the reference data set. It uses
the old k-distances and the distance to the new point.

## Usage

``` r
kdist.new(old.kdist, old.belowkdist, dist.new)
```

## Arguments

- old.kdist:

  k-dist computed without the new points.

- old.belowkdist:

  (k-1)-dist computed without the new points.

- dist.new:

  distance to the new point

## Value

new k-dist including the new point.
