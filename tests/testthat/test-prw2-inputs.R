test_that("decimal observations align with the supplied PRW2 grid", {
  grid <- seq(0, 0.5, by = 0.1)
  x <- c(1:4, 3) / 10
  for (model in c("prw2", "cprw2", "cprw2_d")) {
    pen <- mrf_penalty(x, model, range = 0.5, at_nodes = rev(grid))
    expect_identical(get_obj(pen), grid)
    expect_equal(get_penalty(pen), get_penalty(mrf_penalty(grid, model, range = 0.5)))
    expect_error(mrf_penalty(c(0, 0.3 + 1e-10), model, range = 0.5,
                             at_nodes = grid), "at_nodes")
  }
  # A sequence straddling zero can place its middle node just above zero.
  grid <- seq(-0.3, 0.3, by = 0.1)
  pen <- mrf_penalty(c(-0.3, 0, 0.3), "prw2", range = 0.5, at_nodes = grid)
  expect_identical(get_obj(pen), grid)
  expect_error(mrf_penalty(1, "cprw2", range = 1, at_nodes = c(0, 1e16)),
               "at_nodes")
})

test_that("a large time origin cannot mask missing or ambiguous steps", {
  grid <- 1e16 + c(0, 2, 6, 8)
  expect_error(mrf_penalty(grid, "prw2", range = 10, node_labels = letters[1:4]),
               "regularly spaced")
  expect_error(mrf_penalty(1e16 + 2, "cprw2", range = 10,
                           at_nodes = 1e16 + c(0, 4), node_labels = c("a", "b")),
               "unique node")
  # Exact matches remain valid even if the coordinates are very close.
  grid <- 1e16 + c(0, 2, 4, 6)
  pen <- mrf_penalty(grid, "prw2", range = 10, at_nodes = grid,
                     node_labels = letters[1:4])
  expect_identical(get_obj(pen), grid)
})

test_that("proper walks require vector labels and scalar parameters", {
  for (model in c("prw2", "cprw2", "cprw2_d")) {
    expect_error(mrf_penalty(1:4, model, range = 2,
                             node_labels = matrix(letters[1:4], 2)), "node_labels")
    expect_error(mrf_penalty(1:4, model, range = matrix(2)), "range")
  }
  expect_error(mrf_penalty(1:4, "prw2", rho = matrix(0.7)), "rho")
})

test_that("named node labels produce factor-compatible PRW2 penalties", {
  skip_if_not_installed("mgcv")
  labels <- c(first = "A", second = "B", third = "C", fourth = "D")
  for (model in c("prw2", "cprw2", "cprw2_d")) {
    pen <- mrf_penalty(1:4, model, range = 2, at_nodes = 4:1,
                       node_labels = rev(labels))
    expected <- LETTERS[1:4]
    if (model == "cprw2_d") {
      expected <- c(expected, paste0("d_", expected))
    }
    expect_identical(get_labels(pen), expected)
    Q <- get_penalty(pen)
    data <- data.frame(node = factor(LETTERS[1:4], levels = get_labels(pen)))
    spec <- mgcv::ti(node, bs = "mrf", k = nrow(Q), mc = FALSE,
                     xt = list(penalty = Q))
    smooth <- mgcv::smoothCon(spec, data, absorb.cons = TRUE)[[1L]]
    expect_equal(ncol(smooth$X), nrow(Q))
  }
})
