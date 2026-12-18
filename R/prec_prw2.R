# The range convention is shared with the continuous Matern 3/2 process.
# On a lattice, rho is the repeated AR root.
resolve_prw2_parameters <- function(model, grid, range, rho) {
  dists <- diff(grid)
  if (!length(dists) || any(!is.finite(dists)) || any(dists <= 0)) {
    stop("Supply at least two distinct nodes with finite, positive spacings.",
         call. = FALSE)
  }
  if (model == "prw2") {
    spacing <- mean(dists)
    # Subtracting nearby times far from zero can lose significant digits.
    tol <- max(sqrt(.Machine$double.eps) * spacing,
               .Machine$double.eps * max(abs(grid)))
    if (any(abs(dists - spacing) > tol)) {
      stop("The `prw2` grid must be regularly spaced. Include missing steps ",
           "in `at_nodes` or use `cprw2` for irregular locations.", call. = FALSE)
    }
    if (is.null(range) == is.null(rho)) {
      stop("Supply exactly one of `range` and `rho` for `prw2`.", call. = FALSE)
    }
  } else if (!is.null(rho)) {
    stop("Supply `range` for continuous proper walks. `rho` requires a discrete grid.",
         call. = FALSE)
  }

  if (!is.null(rho)) {
    if (!is.numeric(rho) || length(rho) != 1L || !is.finite(rho) ||
        rho <= 0 || rho >= 1) {
      stop("`rho` must be a single number strictly between 0 and 1.", call. = FALSE)
    }
    kappa <- -log(rho) / spacing
    range <- sqrt(12) / kappa
  } else {
    if (!is.numeric(range) || length(range) != 1L || !is.finite(range) || range <= 0) {
      stop("`range` must be a single positive finite number.", call. = FALSE)
    }
    kappa <- sqrt(12) / range
  }
  if (!is.finite(kappa) || !is.finite(range) || range <= 0) {
    stop("Cannot represent this `range` in the supplied units.", call. = FALSE)
  }
  # Innovation variances shrink cubically relative to the unit marginal
  # variance. Below this scale even the stationary boundary can be lost.
  if (kappa * min(dists) < .Machine$double.eps^(1 / 3)) {
    stop("The `range` is too long relative to the smallest grid spacing ",
         "to construct a reliable precision matrix.", call. = FALSE)
  }

  params <- list(range = range, kappa = kappa)
  if (model == "prw2") {
    params$rho <- if (is.null(rho)) exp(-kappa * spacing) else rho
    params$spacing <- spacing
  }
  params
}

# For a positive definite Q, max(diag(Q)) * max(diag(solve(Q))) is a
# lower bound on its condition number. The marginal variances are known.
check_prw2_precision <- function(Q, max_variance) {
  bound <- max(Matrix::diag(Q)) * max_variance
  if (!is.finite(bound) || bound >= 1 / .Machine$double.eps) {
    stop("The precision matrix is numerically singular. Check the `range`, ",
         "grid spacing and covariate units.", call. = FALSE)
  }
  if (bound >= .Machine$double.eps^(-0.8)) {
    warning("mgcv may treat this precision matrix as rank deficient. ",
            "Check the `range`, grid spacing and covariate units.", call. = FALSE)
  }
}

# Stationary repeated-root AR(2) on a regular grid, with unit marginal variance.
prec_prw2 <- function(n, rho) {
  gap <- (1 - rho) * (1 + rho)
  innovation_var <- gap^3 / (1 + rho^2)
  # In innovation units, the first two nodes contribute their joint precision.
  # Adding this separately handles short grids where the two boundaries overlap.
  initial <- Matrix::sparseMatrix(
    i = c(1L, 1L, 2L), j = c(1L, 2L, 2L),
    x = gap * c(1 + rho^2, -2 * rho, 1 + rho^2),
    dims = c(n, n), symmetric = TRUE
  )
  rows <- seq_len(n - 2L)
  difference <- Matrix::sparseMatrix(
    i = rep(rows, 3L), j = c(rows, rows + 1L, rows + 2L),
    x = rep(c(rho^2, -2 * rho, 1), each = length(rows)),
    dims = c(n - 2L, n)
  )
  (initial + Matrix::crossprod(difference)) / innovation_var
}
