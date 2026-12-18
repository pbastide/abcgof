# "Prior" goodness of fit function

Internal function to compute the GoF using the lof and mean kNN scores.
The data should already be formatted and normalized. Unless you are an
advanced user, you should probably use
[`gfit`](https://pbastide.github.io/abcgof/reference/gfit.md).

## Usage

``` r
gof.fit(
  data.test,
  data.ref,
  data.calib,
  k = c(2, 3, 5, 8, 14, 20),
  k_range = range(k),
  score = c("lof", "kNN"),
  ncores = 1,
  kdist = NULL,
  kid = NULL
)
```

## Arguments

- data.test:

  a normalized matrix of observations, with dimension Nobs x Nstats.

- data.ref:

  a normalized matrix of reference summary statistics from the training
  set, with dimension Ntrain x Nstats.

- data.calib:

  a normalized matrix of reference summary statistics from the training
  set, with dimension Ncalib x Nstats.

- k:

  The kth-distance to be used to calculate LOFs of kNNs. k can be a
  vector which contains multiple k values based on which the score needs
  to be calculated.

- k_range:

  A vector of min and max values for k when using the "LOF max" score
  (see Details).

- score:

  the score to use for calling outliers. Can be "lof", "kNN", or both.

- ncores:

  number of cores for parallel computations.

- kdist:

  (optional) a pre-computed matrix of k-distances: `kdist[i,k]` should
  contain the distance of particle i in the `data.ref` matrix to its
  k-th neighbor. See
  [`kNN`](https://michael.hahsler.net/dbscan/reference/kNN.html).

- kid:

  (optional) a pre-computed matrix of k-ids: `kid[i,k]` should contain
  the id of the k-th -neighbor of particle in the `data.ref` matrix. See
  [`kNN`](https://michael.hahsler.net/dbscan/reference/kNN.html).

## Value

An object of class `gfit`. For each score, it contains a list with:

- `score.calib` a matrix of LOF scores for the calibration data (rows),
  for each possible value of k (if `nboot=1`).

- `score.test` a matrix of LOF scores for the test data (rows), for each
  possible value of k (if `nboot=1`).

- `pval` a matrix of p-values for the test data (rows), for each
  possible value of k (if `nboot=1`), or an array of such matrices (if
  `nboot>1`).

- `n.ref` the number of particles in the reference dataset (number of
  rows of `sumstat`).

- `n.calib` the number of particles used for calibration (equal to
  `nb.replicate`).

- `n.boot` the number of bootstrap replicates.

- `k_range` the min and max values for k when using the "LOF max" score.

## Details

Matrices `kdist` and `kid` can be obtained through a call to
[`kNN`](https://michael.hahsler.net/dbscan/reference/kNN.html) on
`data.ref`. These are only needed for the lof score.
