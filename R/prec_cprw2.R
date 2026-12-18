# Exact Matern 3/2 state transitions for (f, f' / kappa). Both coordinates
# have stationary variance one and the initial state has identity precision.
prec_cprw2 <- function(grid, kappa, derivs = FALSE) {
  n <- length(grid)
  z <- kappa * diff(grid)

  # For a close pair the Schur complement subtracts terms of order z^-3.
  # Once roundoff on that scale exceeds sqrt(eps), work with the value
  # covariance directly. The gamma survival function is (1 + z) exp(-z)
  # and also handles lags that overflow to infinity.
  if (!derivs && min(z) < .Machine$double.eps^(1 / 6)) {
    lag <- kappa * abs(outer(grid, grid, "-"))
    covariance <- stats::pgamma(lag, shape = 2, lower.tail = FALSE)
    return(tryCatch(chol2inv(chol(covariance)), error = stop_prw2_singular))
  }

  decay <- exp(-z)
  z_decay <- z * decay
  z_decay[is.infinite(z)] <- 0

  # For each interval, subtract A times the previous state from the next,
  # where A = exp(-z) * rbind(c(1 + z, z), c(-z, 1 - z)).
  # Stack all values first, then all derivatives, as for rw2_d.
  prev <- seq_len(n - 1L)
  curr <- prev + 1L
  transition <- Matrix::sparseMatrix(
    i = c(curr, curr, n + curr, n + curr),
    j = c(prev, n + prev, prev, n + prev),
    x = c(decay + z_decay, z_decay, -z_decay, decay - z_decay),
    dims = c(2L * n, 2L * n)
  )
  difference <- Matrix::Diagonal(2L * n) - transition

  # V = I - A A' loses precision for close nodes. Its (1,1) element is
  # 1 - exp(-2z) * (1 + 2z + 2z^2), the lower gamma probability below.
  v11 <- stats::pgamma(2 * z, shape = 3)
  v12 <- 2 * z_decay^2
  v22 <- v11 + 4 * z_decay * decay
  determinant <- v11 * v22 - v12^2
  innovation_precision <- Matrix::bandSparse(
    2L * n, k = c(0L, n), symmetric = TRUE,
    diagonals = list(
      c(1, v22 / determinant, 1, v11 / determinant),
      c(0, -v12 / determinant)
    )
  )
  joint <- Matrix::forceSymmetric(
    Matrix::crossprod(difference, innovation_precision %*% difference)
  )
  if (!derivs) {
    return(calc_subprec(joint, indices = seq_len(n)))
  }

  # Express f' per unit of the original covariate.
  transform <- Matrix::Diagonal(x = rep(c(1, 1 / kappa), each = n))
  Matrix::forceSymmetric(transform %*% joint %*% transform)
}
