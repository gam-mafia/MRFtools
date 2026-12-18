# Sequential MRF penalties from a numeric vector

Constructs a precision matrix for a one-dimensional sequence of
locations.

## Usage

``` r
# S3 method for class 'numeric'
mrf_penalty(
  object,
  model = c("rw1", "rw2", "rw2_d", "ar1", "ou", "prw2", "cprw2", "cprw2_d"),
  cyclic = FALSE,
  alpha = NULL,
  rho = NULL,
  at_nodes = NULL,
  node_labels = NULL,
  end_points = NULL,
  end_dist = NULL,
  delta = FALSE,
  ...,
  range = NULL,
  type
)
```

## Arguments

- object:

  Numeric vector of observation locations. Repeated locations share a
  node.

- model:

  Character string specifying the process. See Details.

- cyclic:

  Logical. If `TRUE`, treat the end points as neighbours.

- alpha:

  Positive decay parameter for the Ornstein-Uhlenbeck model.

- rho:

  Autoregressive coefficient for `"ar1"` (absolute value below 1), or
  the repeated root for `"prw2"` (strictly between 0 and 1).

- at_nodes:

  Numeric vector of node locations, including all locations in `object`
  and any additional locations for prediction. For proper walks,
  observations match the supplied grid exactly or, for floating-point
  roundoff, to a unique nearby node. Use the grid values themselves when
  constructing factors for fitting and prediction.

- node_labels:

  Optional character vector of unique labels. For proper second-order
  walks these correspond to `at_nodes` in the supplied order, or to the
  sorted unique observation locations if `at_nodes` is omitted.

- end_points:

  Optional numeric vector of length two giving the endpoints of a cycle.

- end_dist:

  Numeric distance closing the cycle.

- delta:

  numeric or logical; either the numeric value to add to the diagonal of
  the MRF penalty matrix, or a logical value indicating if such an
  adjustment should be made. The default is to not alter the diagonal of
  the penalty matrix.

- ...:

  arguments passed to other methods.

- range:

  Positive, finite practical correlation range for a proper second-order
  random walk, in the same units as `object`. Supply by name.

- type:

  character; deprecated. Use, `model` instead.

## Value

A labelled `mrf_penalty` matrix. Models ending in `_d` include
derivative nodes after all function values, with labels prefixed by
`d_`. For `"cprw2_d"` the derivatives are in the original covariate
units. For the proper models
[`get_obj()`](https://gam-mafia.github.io/MRFtools/reference/get_obj.md)
returns the sorted grid and
[`get_model()`](https://gam-mafia.github.io/MRFtools/reference/get_model.md)
returns the model and its resolved parameters.

## Details

- `"rw1"` is Brownian motion, `"ou"` is an Ornstein-Uhlenbeck process
  (requires `alpha`), and `"ar1"` is a discrete AR(1) process (requires
  `rho`).

- `"rw2"` and `"rw2_d"` are continuous-time intrinsic second-order
  random walks (the integrated Wiener process).

- `"prw2"` is the discrete stationary model \\(1 - \rho B)^2 f_t =
  \epsilon_t\\, where \\B\\ is the backshift operator. Supply exactly
  one of `range` and `rho`. The complete grid must be equally spaced.
  Use `at_nodes` to include missing steps. For spacing \\h\\, \\\rho =
  \exp(-\sqrt{12}h / r)\\ and the lag-one correlation is
  \\2\rho/(1+\rho^2)\\.

- `"cprw2"` and `"cprw2_d"` are exact stationary continuous-time models
  for arbitrary spacings. Supply `range` (\\r\\). The correlation at
  distance \\h\\ is \\(1 + \kappa h)\exp(-\kappa h)\\, with \\\kappa =
  \sqrt{12}/r\\ (Matern smoothness 3/2).

The three proper models require at least two distinct nodes and use
`cyclic = FALSE` and `delta = FALSE`. Function values have unit
stationary marginal variance before any constraints or rescaling by the
fitting software. The range is fixed when the penalty is constructed.

## Fitting proper walks in mgcv

For `Q <- get_penalty(penalty)`, check that
`identical(levels(node), colnames(Q))`. A different order can silently
apply the penalty to the wrong nodes. Retain all prediction and
derivative levels with `drop.unused.levels = FALSE`.

For three or more coefficients, fit the uncentred term with
`ti(node, bs = "mrf", k = nrow(Q), mc = FALSE, xt = list(penalty = Q))`.
For a two-node `"prw2"` or `"cprw2"` penalty, `ti()` resets `k = 2`. Use
`s(node, bs = "re", xt = list(S = list(Q), rank = 2L))` for this case.
This fits a random effect, so
[`get_mrf()`](https://gam-mafia.github.io/MRFtools/reference/get_mrf.md)
cannot extract it.

For slopes, predict at the derivative labels with `type = "terms"` and
select the proper walk's column to exclude the intercept and other
terms.

## Numerical considerations

Closely spaced nodes relative to the range can cause numerical rank
loss. For `"cprw2_d"`, the units of the derivatives also affect
conditioning. The constructor warns when mgcv may treat the penalty as
rank deficient and stops when the precision cannot be computed reliably.
Check the spacing, range and units if either occurs.

For closely spaced nodes, `"cprw2"` uses a Cholesky factorisation of the
value covariance to avoid losing precision when integrating out slopes.
This can take longer than the usual calculation on large grids.

The returned matrix is dense. At 5,000 locations the `"cprw2_d"` penalty
has 10,000 rows and columns and needs about 800 MB just for its entries.

## References

Kabbas, E., van Niekerk, J. and Rue, H. (2026). A Proper Random Walk
Spline Model for Bayesian Smoothing.
[doi:10.48550/arXiv.2611.16001](https://doi.org/10.48550/arXiv.2611.16001)

## Examples

``` r
# create some test data
x_cont <- seq(0,5, length = 10)
x_disc <- 1:10 

# linear rw1: 1st order continuous-time random walk
p1 <- mrf_penalty(x_cont)
p1
#> Markov Random Field penalty
#> Type: sequential
#> N   : 10

# cyclic rw1:
p2 <- mrf_penalty(x_cont, model = "rw1", cyclic = TRUE)
p2
#> Markov Random Field penalty
#> Type: cyclic
#> Type: sequential
#> N   : 10

# cyclic with user-specified end points
p3 <- mrf_penalty(x_cont, model = "rw1", cyclic = TRUE, end_points = c(0,6))
p3
#> Markov Random Field penalty
#> Type: cyclic
#> Type: sequential
#> N   : 10

# Continuous-time auto-regressive (I.e. "ou") model:
p4 <- mrf_penalty(x_cont, model = "ou",alpha = 2)
p4
#> Markov Random Field penalty
#> Type: sequential
#> N   : 10

# Discrete-time autoregressive model with negative 1st order autocorrelation
p5 <- mrf_penalty(x_disc, model = "ar1", rho = -0.5)

# A regular grid with two unobserved steps
p6 <- mrf_penalty(c(1, 2, 4, 6), model = "prw2", range = 3, at_nodes = 1:6)
get_model(p6)
#> $model
#> [1] "prw2"
#> 
#> $parameters
#> $parameters$range
#> [1] 3
#> 
#> $parameters$kappa
#> [1] 1.154701
#> 
#> $parameters$rho
#> [1] 0.3151519
#> 
#> $parameters$spacing
#> [1] 1
#> 
#> 

# Exact continuous-time penalties with and without derivative nodes
time <- c(0, 0.1, 0.5, 1.2, 2)
p7 <- mrf_penalty(time, model = "cprw2", range = 1)
p8 <- mrf_penalty(time, model = "cprw2_d", range = 1, at_nodes = c(time, 0.8))
# Map observations and prediction times to the same ordered levels
grid <- get_obj(p8)
labels <- get_labels(p8)
node <- factor(labels[match(time, grid)], levels = labels)
stopifnot(!anyNA(node), identical(levels(node), colnames(p8)))
slope <- factor(labels[length(grid) + match(0.8, grid)], levels = labels)
```
