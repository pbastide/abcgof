# "Frequentist" goodness of fit function

Internal function to compute the GoF using the LOF scores. The data
should already be formatted and normalized. Unless you are an advanced
user, you should probably use
[`freqgfit`](https://pbastide.github.io/abcgof/reference/freqgfit.md).

## Usage

``` r
gof.fit.freq(
  data.test.obs,
  data.test.new,
  data.ref,
  data.ref.replica,
  k = c(2, 3, 5, 8, 14, 20),
  k_range = range(k),
  eps = 1/100,
  split = 0.5,
  score = c("lof", "kNN"),
  ncores = 1
)
```

## Arguments

- data.test.obs:

  a normalized matrix of observations, with dimension Nobs x Nstats.

- data.test.new:

  a normalized matrix of new (replicated) observations, with dimension
  Nobs x Nstats.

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

- split:

  proportion of the posterior to be used for calibration. Default to
  0.5.

- score:

  the score to use for calling outliers. Can be "lof", "kNN", or both.

- ncores:

  number of cores for parallel computations.

## Value

For each score, a list, with

- `pval` a matrix of p-values for the test data (rows), for each
  possible value of k.
