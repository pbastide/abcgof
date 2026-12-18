# "Posterior" goodness of fit function

Internal function to compute the posterior GoF. The data should already
be formatted and normalized. Unless you are an advanced user, you should
probably use
[`postgfit`](https://pbastide.github.io/abcgof/reference/postgfit.md).

## Usage

``` r
gof.fit.post(
  data.test,
  data.calib,
  data.ref,
  data.ref.replica,
  k = c(2, 3, 5, 8, 14, 20),
  k_range = range(k),
  eps = 1/100,
  score = c("lof", "kNN"),
  ncores = 1
)
```

## Arguments

- data.test:

  a normalized matrix of observations, with dimension Nobs x Nstats.

- data.calib:

  a normalized matrix of reference summary statistics from the training
  set, with dimension Ncalib x Nstats.

- data.ref:

  a normalized matrix of reference summary statistics from the training
  set, with dimension Ntrain x Nstats.

- data.ref.replica:

  a normalized matrix of reference replicate summary statistics from the
  training set, with dimension Ntrain x Nstats. Each line i of the
  replicate summary statistic should have been simulated with the same
  parameters as the one used for the same line i of the reference table.

- k:

  The kth-distance to be used to calculate LOFs of kNNs. k can be a
  vector which contains multiple k values based on which the score needs
  to be calculated.

- k_range:

  A vector of min and max values for k when using the "LOF max" score
  (see Details).

- eps:

  the proportion of data points used to approximate the posterior
  distribution of the reference table around each observation point.
  Default to 0.01.

- score:

  the score to use for calling outliers. Can be "lof", "kNN", or both.

- ncores:

  number of cores for parallel computations.

## Value

For each score, it a list with:

- `score.calib` a matrix of LOF scores for the calibration data (rows),
  for each possible value of k.

- `score.test` a matrix of LOF scores for the test data (rows), for each
  possible value of k.

- `pval` a matrix of p-values for the test data (rows), for each
  possible value of k.

- `n.ref` the number of particles in the reference dataset (number of
  rows of `sumstat`).

- `n.calib` the number of particles used for calibration (equal to
  `nb.replicate`).

- `k_range` the min and max values for k when using the "LOF max" score.
