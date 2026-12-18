# Exact matches take precedence. For times rounded differently by seq() or
# arithmetic, count nodes within a few units of floating-point roundoff.
check_prw2_nodes <- function(object, at_nodes) {
  unmatched <- object[!object %in% at_nodes]
  if (!length(unmatched)) {
    return(invisible(NULL))
  }
  nodes <- sort(as.numeric(at_nodes))
  # A sequence through zero may miss it by a fraction of a step times eps.
  # Cap this allowance so a very wide interval cannot mask a missing node.
  scale <- min(1, diff(nodes))
  tol <- 4 * .Machine$double.eps * pmax(abs(unmatched), scale)
  lower <- findInterval(unmatched - tol, nodes, left.open = TRUE)
  upper <- findInterval(unmatched + tol, nodes)
  if (any(upper - lower != 1L)) {
    stop("Each location in `object` must match a unique node in `at_nodes`.",
         call. = FALSE)
  }
}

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
    # Cap that allowance so a large offset cannot hide unequal steps.
    tol <- max(sqrt(.Machine$double.eps) * spacing,
               .Machine$double.eps * max(abs(grid)))
    tol <- min(tol, 1e-5 * spacing)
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
    if (!is.numeric(rho) || !is.null(dim(rho)) || length(rho) != 1L ||
        !is.finite(rho) || rho <= 0 || rho >= 1) {
      stop("`rho` must be a single number strictly between 0 and 1.", call. = FALSE)
    }
    kappa <- -log(rho) / spacing
    range <- sqrt(12) / kappa
  } else {
    if (!is.numeric(range) || !is.null(dim(range)) || length(range) != 1L ||
        !is.finite(range) || range <= 0) {
      stop("`range` must be a single positive finite number.", call. = FALSE)
    }
    kappa <- sqrt(12) / range
  }
  if (!is.finite(kappa) || !is.finite(range) || range <= 0) {
    stop("Cannot represent this `range` in the supplied units.", call. = FALSE)
  }
  # A single pair of values loses precision quadratically. The discrete
  # innovations and the continuous state innovations shrink cubically.
  # Close continuous values are handled directly on the covariance scale.
  uses_innovations <- model == "cprw2_d" || (model == "prw2" && length(dists) > 1L)
  min_step <- if (uses_innovations) {
    .Machine$double.eps^(1 / 3)
  } else {
    sqrt(.Machine$double.eps)
  }
  if (kappa * min(dists) < min_step) {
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

stop_prw2_singular <- function(e = NULL) {
  stop("The precision matrix is numerically singular. Check the `range`, ",
       "grid spacing and covariate units.", call. = FALSE)
}

check_prw2_precision <- function(Q, variance_sum) {
  # The largest eigenvalues of Q and its covariance are bounded by the
  # maximum absolute row sum of Q and the known covariance trace. Skip the
  # eigendecomposition when their product rules out numerical rank loss.
  bound <- norm(Q, type = "I") * variance_sum
  if (!is.finite(bound)) {
    stop_prw2_singular()
  }
  rank_tol <- .Machine$double.eps^0.8  # mgcv's full-rank MRF basis
  if (bound < 1 / rank_tol) {
    return(invisible(NULL))
  }

  ev <- eigen(Q, symmetric = TRUE, only.values = TRUE)$values
  if (min(ev) <= .Machine$double.eps * max(ev)) {
    stop_prw2_singular()
  }
  if (min(ev) <= rank_tol * max(ev)) {
    # Near machine precision the smallest eigenvalue can have the wrong sign.
    tryCatch(chol(Q), error = stop_prw2_singular)
    warning("The precision matrix may be inaccurate and mgcv may treat it ",
            "as rank deficient. Check the `range`, grid spacing and ",
            "covariate units.", call. = FALSE)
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
