test_that("a one-margin ti() fits the uncentred proper random walk", {
  skip_if_not_installed("mgcv")

  # Observations and the supplied grid are in different, unsorted orders.
  # Leave a gap at the fourth node and forecast the final node.
  observed <- rep(c(7, 1, 3, 2, 6, 5), each = 4L)
  supplied <- c(5, 2, 4, 8, 7, 1, 3, 6)
  predict_nodes <- function(nodes, model) {
    x <- nodes[observed]
    penalty <- mrf_penalty(
      x, model = model, range = 2.5, at_nodes = nodes[supplied],
      node_labels = letters[supplied]
    )
    Q <- get_penalty(penalty)
    p <- nrow(Q)
    grid <- get_obj(penalty)
    labels <- get_labels(penalty)
    as_node <- function(time, slope = FALSE) {
      i <- match(time, grid)
      if (slope) i <- i + length(grid)
      factor(labels[i], levels = labels)
    }
    dat <- data.frame(
      node = as_node(x),
      y = sin(2 * x) + rep(c(-0.1, 0, 0.1, 0), 6L)
    )
    expect_identical(levels(dat$node), colnames(Q))
    expect_identical(as.character(dat$node), letters[observed])
    fit <- mgcv::gam(
      y ~ ti(node, bs = "mrf", k = nrow(Q), mc = FALSE, xt = list(penalty = Q)),
      data = dat, drop.unused.levels = FALSE, method = "REML"
    )
    expect_length(coef(fit), p + 1L)
    margin <- get_mrf(fit, "ti(node)")
    expect_s3_class(margin, "mrf.smooth")
    expect_equal(margin$xt$penalty, Q)
    newdata <- data.frame(node = as_node(nodes))
    pred <- predict(fit, newdata, se.fit = TRUE)

    # Solve the Gaussian model directly with an unpenalised intercept.
    # Convert the fitted smoothing parameter back to the original Q scale.
    lambda <- fit$sp[[1L]] * fit$smooth[[1L]]$S[[1L]][1, 1] / Q[1, 1]
    P <- matrix(0, p + 1L, p + 1L)
    P[-1, -1] <- lambda * Q
    Xp <- cbind(1, diag(p)[seq_along(nodes), ])
    X <- Xp[observed, ]
    V <- solve(crossprod(X) + P)
    beta <- drop(V %*% crossprod(X, dat$y))
    mu <- drop(Xp %*% beta)
    se <- sqrt(diag(Xp %*% V %*% t(Xp)) * fit$sig2)
    expect_equal(as.numeric(pred$fit), mu, tolerance = 1e-8)
    expect_equal(as.numeric(pred$se.fit), se, tolerance = 1e-8)
    if (model == "cprw2_d") {
      # Predict the slope inside the gap, excluding the intercept.
      newdata <- data.frame(node = as_node(nodes[4L], slope = TRUE))
      expect_identical(as.character(newdata$node), "d_d")
      slope <- predict(fit, newdata, type = "terms", se.fit = TRUE)
      i <- 1L + length(nodes) + 4L
      expect_equal(as.numeric(slope$fit), beta[i], tolerance = 1e-8)
      expect_equal(as.numeric(slope$se.fit), sqrt(V[i, i] * fit$sig2), tolerance = 1e-8)
    }
    pred
  }

  predict_nodes(1:8, "prw2")
  nodes <- c(0, 0.35, 1, 1.4, 1.8, 2.45, 3.2, 4)
  values <- predict_nodes(nodes, "cprw2")
  joint <- predict_nodes(nodes, "cprw2_d")
  expect_equal(joint$fit, values$fit, tolerance = 1e-5)
  expect_equal(joint$se.fit, values$se.fit, tolerance = 1e-5)
})

test_that("a random effect fits a two-node proper walk without centring", {
  skip_if_not_installed("mgcv")

  x <- rep(c(2, 0), each = 4L)
  for (model in c("prw2", "cprw2")) {
    Q <- get_penalty(mrf_penalty(x, model = model, range = 3))
    dat <- data.frame(node = factor(x, levels = colnames(Q)),
                      y = x + rep(c(-0.1, 0, 0.1, 0), 2L))
    fit <- mgcv::gam(
      y ~ s(node, bs = "re", xt = list(S = list(Q), rank = 2L)),
      data = dat, method = "REML", sp = 0.4,
      control = mgcv::gam.control(scalePenalty = FALSE)
    )
    X <- cbind(1, diag(2)[as.integer(dat$node), ])
    P <- matrix(0, 3, 3)
    P[-1, -1] <- 0.4 * Q
    expected <- solve(crossprod(X) + P, crossprod(X, dat$y))
    expect_equal(unname(coef(fit)), as.numeric(expected))
  }
})

test_that("get_mrf extracts a direct MRF and rejects other smooths", {
  skip_if_not_installed("mgcv")

  dat <- data.frame(node = factor(rep(1:6, each = 4L)), x = 1:24)
  dat$y <- sin(dat$x) + as.numeric(dat$node)
  Q <- get_penalty(mrf_penalty(1:6, model = "prw2", rho = 0.6))
  fit <- mgcv::gam(
    y ~ s(node, bs = "mrf", xt = list(penalty = Q)) + s(x, k = 4),
    data = dat, method = "REML"
  )
  expect_identical(get_mrf(fit, "s(node)"), fit$smooth[[1L]])
  expect_error(get_mrf(fit, "s(x)"), "exactly one MRF")
})
