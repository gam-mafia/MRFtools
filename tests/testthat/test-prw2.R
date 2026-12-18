test_that("discrete PRW2 has the stationary covariance, including at the ends", {
  rho <- 0.6
  spacing <- 0.25
  kappa <- -log(rho) / spacing
  for (n in c(2L, 3L, 8L)) {
    x <- seq_len(n) * spacing
    pen <- mrf_penalty(x, model = "prw2", rho = rho)
    Q <- get_penalty(pen)
    lag <- abs(outer(seq_len(n), seq_len(n), "-"))
    cov <- (1 + lag * (1 - rho^2) / (1 + rho^2)) * rho^lag

    expect_true(isSymmetric(Q))
    expect_true(all(Q[lag > 2] == 0))
    expect_equal(unname(solve(Q)), cov)
    expect_equal(get_model(pen), list(
      model = "prw2",
      parameters = list(range = sqrt(12) / kappa, kappa = kappa,
                        rho = rho, spacing = spacing)
    ))
    by_range <- mrf_penalty(x, model = "prw2", range = sqrt(12) / kappa)
    expect_equal(get_penalty(by_range), Q)
  }
})

test_that("the discrete PRW2 penalty approaches RW2 on the innovation scale", {
  rho <- 0.999
  Q <- get_penalty(mrf_penalty(1:7, model = "prw2", rho = rho))
  innovation_var <- (1 - rho^2)^3 / (1 + rho^2)
  rw2 <- crossprod(diff(diag(7), differences = 2))
  expect_equal(unname(Q) * innovation_var, rw2, tolerance = 0.003)
})

test_that("a discrete stationary pair does not need a third innovation", {
  rho <- 0.999995
  Q <- get_penalty(mrf_penalty(1:2, "prw2", rho = rho))
  pair <- diag(2)
  pair[1, 2] <- pair[2, 1] <- 2 * rho / (1 + rho^2)
  expect_equal(unname(solve(Q)), pair, tolerance = 1e-4)
})

test_that("a regular grid can have a large time origin", {
  x <- seq(0, 1, by = 0.1)
  reference <- mrf_penalty(x, "prw2", range = 0.5)
  shifted <- mrf_penalty(1e9 + x, "prw2", range = 0.5)
  expect_equal(unname(get_penalty(shifted)), unname(get_penalty(reference)))
})

test_that("continuous PRW2 matches the Matérn covariance and its derivatives", {
  x <- c(-1.5, -0.4, 0, 0.7, 1.9)
  kappa <- sqrt(12) / 2
  lag <- outer(x, x, "-")
  z <- kappa * abs(lag)
  values <- (1 + z) * exp(-z)
  # Differentiate the kernel with respect to the column coordinate.
  cross <- kappa^2 * lag * exp(-z)
  derivs <- kappa^2 * (1 - z) * exp(-z)
  joint <- rbind(cbind(values, cross), cbind(t(cross), derivs))

  pen <- mrf_penalty(x, model = "cprw2", range = 2)
  pen_d <- mrf_penalty(x, model = "cprw2_d", range = 2)
  Q_d <- get_penalty(pen_d)
  node <- rep(seq_along(x), 2)
  expect_true(all(Q_d[abs(outer(node, node, "-")) > 1] == 0))
  expect_equal(unname(solve(get_penalty(pen))), values)
  expect_equal(unname(solve(Q_d)), joint)
  expect_equal(get_model(pen_d), list(
    model = "cprw2_d", parameters = list(range = 2, kappa = kappa)
  ))
  labels <- c(as.character(x), paste0("d_", x))
  expect_identical(get_labels(pen_d), labels)
  expect_identical(dimnames(pen_d), list(labels, labels))
})

test_that("continuous innovations remain accurate at close and distant nodes", {
  # With kappa = 1, the variance of f(h) given f(0) and f'(0) is
  # the integral of the squared impulse response, (2 t exp(-t))^2.
  h <- 0.0005
  pen <- mrf_penalty(c(0, h), "cprw2_d", range = sqrt(12))
  terminal <- c(2, 4)
  innovation <- solve(get_penalty(pen)[terminal, terminal])
  target <- stats::integrate(function(t) (2 * t * exp(-t))^2, 0, h)$value
  expect_equal(innovation[1, 1] / target, 1)

  distant <- mrf_penalty(c(0, 1000), "cprw2_d", range = sqrt(12))
  expect_equal(unname(get_penalty(distant)), diag(4))
})

test_that("marginalising slopes preserves covariance at isolated close pairs", {
  grids <- list(c(0, 1, 1.00001, 2), c(0, 6.1e-6, 1, 2))
  for (x in grids) {
    Q <- get_penalty(mrf_penalty(x, "cprw2", range = sqrt(12)))
    h <- abs(outer(x, x, "-"))
    covariance <- (1 + h) * exp(-h)
    expect_silent(chol(Q))
    expect_lt(max(abs(solve(Q) - covariance)), 1e-4)
    expect_lt(max(abs(Q %*% covariance - diag(length(x)))), 1e-4)
  }
})

test_that("long ranges distinguish mgcv rank loss from numerical singularity", {
  for (model in c("prw2", "cprw2", "cprw2_d")) {
    expect_silent(mrf_penalty(1:100, model, range = 10))
    expect_warning(
      p <- mrf_penalty(1:100, model, range = 10000),
      "mgcv.*rank deficient"
    )
    Q <- get_penalty(p)
    expect_silent(chol(Q))
    ev <- eigen(Q, symmetric = TRUE, only.values = TRUE)$values
    expect_lt(min(ev), max(ev) * .Machine$double.eps^0.8)
    expect_error(mrf_penalty(1:100, model, range = 150000), "numerically singular")
  }
})

test_that("extreme ranges give explicit numerical diagnostics", {
  for (model in c("prw2", "cprw2", "cprw2_d")) {
    expect_error(mrf_penalty(1:5, model, range = 1e20), "range")
    expect_warning(mrf_penalty(1:5, model, range = 1e5), "rank deficient")
  }
  expect_error(mrf_penalty(1:5, "cprw2_d", range = 1e-200), "range")
  for (model in c("prw2", "cprw2")) {
    independent <- mrf_penalty(1:5, model, range = 1e-200)
    expect_equal(unname(get_penalty(independent)), diag(5))
  }
})

test_that("grids align with labels and continuous refinement preserves marginals", {
  x <- c(3, 0, 3)
  grid <- c(2, 0, 3, 1)
  pen <- mrf_penalty(x, model = "prw2", range = 3, at_nodes = grid,
                     node_labels = c("c", "a", "d", "b"))
  expect_s3_class(pen, "sequential_mrf_penalty")
  expect_equal(get_obj(pen), 0:3)
  expect_identical(get_labels(pen), letters[1:4])
  ordered <- mrf_penalty(0:3, model = "prw2", range = 3)
  expect_equal(unname(get_penalty(pen)), unname(get_penalty(ordered)))

  coarse <- mrf_penalty(x, model = "cprw2", range = 3, node_labels = c("a", "d"))
  fine <- mrf_penalty(x, model = "cprw2", range = 3, at_nodes = c(0, 0.3, 2, 3))
  expect_equal(get_obj(coarse), c(0, 3))
  expect_identical(get_labels(coarse), c("a", "d"))
  expect_equal(unname(solve(get_penalty(fine))[c(1, 4), c(1, 4)]),
               unname(solve(get_penalty(coarse))))
})

test_that("changing time units rescales only the derivative coordinates", {
  x <- 0:4
  for (model in c("prw2", "cprw2", "cprw2_d")) {
    Q <- get_penalty(mrf_penalty(x, model = model, range = 4))
    Q12 <- get_penalty(mrf_penalty(12 * x + 5, model = model, range = 48))
    if (model == "cprw2_d") {
      Q <- Q * tcrossprod(rep(c(1, 12), each = length(x)))
    }
    expect_equal(unname(Q12), unname(Q))
  }
})

test_that("PRW2 validates its parameters and grid", {
  expect_error(mrf_penalty(1:4, "prw2"), "range|rho")
  expect_error(mrf_penalty(1:4, "prw2", range = 1, rho = 0.2), "range|rho")
  for (rho in c(-0.2, 0, 1, Inf, NA)) {
    expect_error(mrf_penalty(1:4, "prw2", rho = rho), "rho")
  }
  expect_error(mrf_penalty(1:4, "cprw2", range = 1, rho = 0.2), "rho")
  expect_error(mrf_penalty(c(1, 2, 4), "prw2", range = 1), "regular|spac")
  expect_error(mrf_penalty(c(1, 1), "cprw2", range = 1), "distinct|two|2")
  expect_error(mrf_penalty(c(1, 2, Inf), "cprw2", range = 1), "finite")
  expect_error(mrf_penalty(1:3, "cprw2", range = 1, at_nodes = 1:2), "at_nodes")
  expect_error(mrf_penalty(1:3, "cprw2", range = 1, at_nodes = c(1:3, 3)), "at_nodes")
  expect_error(mrf_penalty(1:3, "prw2", range = 1, at_nodes = c(1:3, 4.5)), "spaced")
  expect_error(mrf_penalty(1:2, "cprw2_d", range = 1, node_labels = c("a", "d_a")),
               "node_labels")
  expect_error(mrf_penalty(1:4, "cprw2", range = c(1, 2)), "range")
  expect_error(mrf_penalty(1:4, "cprw2", range = 2, kappa = 1), "kappa")
  expect_error(mrf_penalty(1:3, "prw2", range = 1, node_labels = c("a", "a", "b")),
               "node_labels")
  expect_error(mrf_penalty(1:4, "prw2", range = 1, end_points = c(1, 4)), "end_points")
  expect_error(mrf_penalty(1:4, "prw2", range = 1, end_dist = 1), "end_dist")
  for (model in c("prw2", "cprw2", "cprw2_d")) {
    for (range in c(0, -1, NA, Inf)) {
      expect_error(mrf_penalty(1:4, model, range = range), "range")
    }
    expect_error(mrf_penalty(1:4, model, range = 1, cyclic = TRUE), "cyclic")
    expect_error(mrf_penalty(1:4, model, range = 1, delta = 0.1), "delta")
    expect_error(mrf_penalty(1:4, model, range = 1, alpha = 1), "alpha")
  }
})
