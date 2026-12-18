

#' @title Sequential MRF penalties from a numeric vector
#'
#' @param object Numeric vector of observation locations. Repeated locations
#'   share a node.
#' @param model Character string specifying the process. See Details.
#' @param cyclic Logical. If `TRUE`, treat the end points as neighbours.
#' @param rho Autoregressive coefficient for `"ar1"` (absolute value below 1),
#'   or the repeated root for `"prw2"` (strictly between 0 and 1).
#' @param alpha Positive decay parameter for the Ornstein-Uhlenbeck model.
#' @param range Positive, finite practical correlation range for a proper
#'   second-order random walk, in the same units as `object`. Supply by name.
#' @param at_nodes Numeric vector of node locations, including all locations in
#'   `object` and any additional locations for prediction. For proper walks,
#'   observations match the supplied grid exactly or, for floating-point
#'   roundoff, to a unique nearby node. Use the grid values themselves when
#'   constructing factors for fitting and prediction.
#' @param node_labels Optional character vector of unique labels. For proper
#'   second-order walks these correspond to `at_nodes` in the supplied order,
#'   or to the sorted unique observation locations if `at_nodes` is omitted.
#' @param end_points Optional numeric vector of length two giving the endpoints
#'   of a cycle.
#' @param end_dist Numeric distance closing the cycle.
#'
#' @inheritParams mrf_penalty.factor
#'
#' @export
#'
#' @description
#' Constructs a precision matrix for a one-dimensional sequence of locations.
#'
#' @details
#' * `"rw1"` is Brownian motion, `"ou"` is an Ornstein-Uhlenbeck process
#'   (requires `alpha`), and `"ar1"` is a discrete AR(1) process (requires `rho`).
#' * `"rw2"` and `"rw2_d"` are continuous-time intrinsic second-order random
#'   walks (the integrated Wiener process).
#' * `"prw2"` is the discrete stationary model
#'   \eqn{(1 - \rho B)^2 f_t = \epsilon_t}, where \eqn{B} is the backshift
#'   operator. Supply exactly one of `range` and `rho`. The complete grid must
#'   be equally spaced. Use `at_nodes` to include missing steps. For spacing
#'   \eqn{h}, \eqn{\rho = \exp(-\sqrt{12}h / r)} and the lag-one correlation
#'   is \eqn{2\rho/(1+\rho^2)}.
#' * `"cprw2"` and `"cprw2_d"` are exact stationary continuous-time models
#'   for arbitrary spacings. Supply `range` (\eqn{r}). The correlation at
#'   distance \eqn{h} is \eqn{(1 + \kappa h)\exp(-\kappa h)}, with
#'   \eqn{\kappa = \sqrt{12}/r} (Matern smoothness 3/2).
#'
#' The three proper models require at least two distinct nodes and use
#' `cyclic = FALSE` and `delta = FALSE`. Function values have unit stationary
#' marginal variance before any constraints or rescaling by the fitting
#' software. The range is fixed when the penalty is constructed.
#'
#' @section Fitting proper walks in mgcv:
#' For `Q <- get_penalty(penalty)`, check that
#' `identical(levels(node), colnames(Q))`. A different order can silently
#' apply the penalty to the wrong nodes. Retain all prediction and derivative
#' levels with `drop.unused.levels = FALSE`.
#'
#' For three or more coefficients, fit the uncentred term with
#' `ti(node, bs = "mrf", k = nrow(Q), mc = FALSE, xt = list(penalty = Q))`.
#' For a two-node `"prw2"` or `"cprw2"` penalty, `ti()` resets `k = 2`.
#' Use `s(node, bs = "re", xt = list(S = list(Q), rank = 2L))` for this
#' case. This fits a random effect, so [get_mrf()] cannot extract it.
#'
#' For slopes, predict at the derivative labels with `type = "terms"` and
#' select the proper walk's column to exclude the intercept and other terms.
#'
#' @section Numerical considerations:
#' Closely spaced nodes relative to the range can cause numerical rank loss.
#' For `"cprw2_d"`, the units of the derivatives also affect conditioning.
#' The constructor warns when mgcv may treat the penalty as rank deficient
#' and stops when the precision cannot be computed reliably. Check the
#' spacing, range and units if either occurs.
#'
#' For closely spaced nodes, `"cprw2"` uses a Cholesky factorisation of the
#' value covariance to avoid losing precision when integrating out slopes.
#' This can take longer than the usual calculation on large grids.
#'
#' The returned matrix is dense. At 5,000 locations the `"cprw2_d"` penalty
#' has 10,000 rows and columns and needs about 800 MB just for its entries.
#'
#' @return A labelled `mrf_penalty` matrix. Models ending in `_d` include
#'   derivative nodes after all function values, with labels prefixed by
#'   `d_`. For `"cprw2_d"` the derivatives are in the original covariate units.
#'   For the proper models [get_obj()] returns the sorted grid and [get_model()]
#'   returns the model and its resolved parameters.
#'
#' @references Kabbas, E., van Niekerk, J. and Rue, H. (2026).
#'   A Proper Random Walk Spline Model for Bayesian Smoothing.
#'   \doi{10.48550/arXiv.2611.16001}
#'
#' @examples
#' # create some test data
#' x_cont <- seq(0,5, length = 10)
#' x_disc <- 1:10 
#' 
#' # linear rw1: 1st order continuous-time random walk
#' p1 <- mrf_penalty(x_cont)
#' p1
#'
#' # cyclic rw1:
#' p2 <- mrf_penalty(x_cont, model = "rw1", cyclic = TRUE)
#' p2
#'
#' # cyclic with user-specified end points
#' p3 <- mrf_penalty(x_cont, model = "rw1", cyclic = TRUE, end_points = c(0,6))
#' p3
#' 
#' # Continuous-time auto-regressive (I.e. "ou") model:
#' p4 <- mrf_penalty(x_cont, model = "ou",alpha = 2)
#' p4
#' 
#' # Discrete-time autoregressive model with negative 1st order autocorrelation
#' p5 <- mrf_penalty(x_disc, model = "ar1", rho = -0.5)
#'
#' # A regular grid with two unobserved steps
#' p6 <- mrf_penalty(c(1, 2, 4, 6), model = "prw2", range = 3, at_nodes = 1:6)
#' get_model(p6)
#'
#' # Exact continuous-time penalties with and without derivative nodes
#' time <- c(0, 0.1, 0.5, 1.2, 2)
#' p7 <- mrf_penalty(time, model = "cprw2", range = 1)
#' p8 <- mrf_penalty(time, model = "cprw2_d", range = 1, at_nodes = c(time, 0.8))
#' # Map observations and prediction times to the same ordered levels
#' grid <- get_obj(p8)
#' labels <- get_labels(p8)
#' node <- factor(labels[match(time, grid)], levels = labels)
#' stopifnot(!anyNA(node), identical(levels(node), colnames(p8)))
#' slope <- factor(labels[length(grid) + match(0.8, grid)], levels = labels)
`mrf_penalty.numeric` <- function(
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
) {
  delta <- check_delta(delta)
  model <- match.arg(model)
  proper <- model %in% c("prw2", "cprw2", "cprw2_d")
  if (proper) {
    rlang::check_dots_empty()
    if (!isFALSE(cyclic) || !is.null(end_points) || !is.null(end_dist)) {
      stop("Proper walks do not support `cyclic`, `end_points` or `end_dist`.", call. = FALSE)
    }
    if (!isTRUE(delta == 0) || !is.null(alpha)) {
      stop("Proper walks require zero `delta` and no `alpha`.", call. = FALSE)
    }
    if (!is.null(dim(object)) || any(!is.finite(object))) {
      stop("`object` must be a vector of finite locations.", call. = FALSE)
    }
    if (!is.null(at_nodes) && (!is.numeric(at_nodes) || !is.null(dim(at_nodes)) ||
        any(!is.finite(at_nodes)) || anyDuplicated(at_nodes))) {
      stop("`at_nodes` must contain unique, finite numeric locations.", call. = FALSE)
    }
  } else if (!is.null(range)) {
    stop("`range` applies only to proper second-order walks.", call. = FALSE)
  }
  
  if (model == "ou") {
    #ou model needs to have 'alpha' specified
    assertthat::assert_that(
      is.numeric(alpha),
      length(alpha) == 1,
      alpha > 1e-5
    )
  }
  
  if (model == "ar1") {
    #ou model needs to have 'rho' specified
    assertthat::assert_that(
      is.numeric(rho),
      length(rho) == 1,
      abs(rho) < (1-1e-6),
      #data and end distances should be (to numerical precision) integers for OU models
      rlang::is_integerish(object),
      rlang::is_null(end_dist) || rlang::is_integerish(end_dist)
    )
  }

  #remove duplicated object values
  object <- object[!duplicated(object)]
  
  # Include prediction nodes. Proper walks use the supplied grid verbatim
  # so a difference due to roundoff cannot introduce an extra node.
  if (proper && !is.null(at_nodes)) {
    check_prw2_nodes(object, at_nodes)
    object <- at_nodes
  } else if (!is.null(at_nodes)) {
    if (any(!object %in% at_nodes)) {
      stop("`at_nodes` must include all values in `object`.", call. = FALSE)
    }
    new_nodes <- at_nodes[!at_nodes %in% object]
    object <- c(object, new_nodes)
  }
  
  #make sure the values are sorted
  object <- sort(object)
  n <- length(object)

  if (proper) {
    if (is.null(node_labels)) {
      node_labels <- as.character(object)
    } else if (!is.character(node_labels) || !is.null(dim(node_labels)) ||
               length(node_labels) != n) {
      stop("Supply one character `node_labels` entry per node.", call. = FALSE)
    } else if (!is.null(at_nodes)) {
      node_labels <- node_labels[order(at_nodes)]
    }
    # mgcv compares the complete dimnames, including any names attribute,
    # with a factor's unnamed levels.
    node_labels <- unname(node_labels)
    if (model == "cprw2_d") {
      node_labels <- c(node_labels, paste0("d_", node_labels))
    }
    if (anyNA(node_labels) || any(!nzchar(node_labels)) || anyDuplicated(node_labels)) {
      stop("All `node_labels`, including derivative labels, must be unique and non-empty.",
           call. = FALSE)
    }

    # Keep distances in the units of range, before median scaling below.
    grid <- as.numeric(object)
    params <- resolve_prw2_parameters(model, grid, range, rho)
    pen <- if (model == "prw2") {
      prec_prw2(n, params$rho)
    } else {
      prec_cprw2(grid, params$kappa, derivs = model == "cprw2_d")
    }
    pen <- as.matrix(pen)
    variance_sum <- if (model == "cprw2_d") n * (1 + params$kappa^2) else n
    check_prw2_precision(pen, variance_sum)
    config <- mrf_config(
      type = "sequential", model = model, params = params,
      node_labels = node_labels, delta = delta, obj = object
    )
    return(as_mrf_penalty(pen, config))
  }
  
  #dealing with possible misspecification of end_dist, end_points for cyclic
  #penalties
  if (cyclic) {
    if (!is.null(end_dist)) {
      if (!(length(end_dist) == 1 & end_dist[1] > 0)) {
        stop(
          "`end_dist` should be a single numeric value greater than zero if specified",
          class(object)[[1L]],
          ">",
          call. = FALSE
        )
      }
    }
    if (!is.null(end_points)) {
      if (!(length(end_points) == 2 & is.numeric(end_points))) {
        stop(
          "`end_points` should be a numeric vector with 2 elements",
          class(object)[[1L]],
          ">",
          call. = FALSE
        )
      }
      if (end_points[1] > object[1] | end_points[2] < object[n]) {
        stop(
          "The range of the evaluated points can not be larger than range of `end_points`",
          class(object)[[1L]],
          ">",
          call. = FALSE
        )
      }
    } else {
      #if end points not declared, set them to the end points of the object
      end_points <- base::range(object)
    }
  }
  
  #figuring out how to label the axes of the penalty matrix
  if (is.null(node_labels)) {
    node_labels <- as.character(object)
  } else {
    if (length(at_nodes) != length(node_labels)) {
      stop("at_nodes and node_labels need to be the same length")
    }
    if (length(unique(node_labels)) != length(node_labels)) {
      stop("all levels have to be unique")
    }
  }
  
  #indices to identify pairwise differences
  i <- 1:(n - 1)
  j <- 2:n
  
  #calculate distances between values
  diffs <- diff(object)
  
  if (cyclic) {
    if (is.null(end_dist)) {
      #find the smallest observed distance in the data set. 
      end_dist <- min(diffs)
    }
    # set the distance between the first and last observed value to the
    # distance between them, accounting for potentially excluded end points
    # in the observed data
    obs_end_diff <- end_dist + sum(abs(base::range(object) - end_points))
    i <- c(i, 1)
    j <- c(j, n)
    diffs <- c(diffs, obs_end_diff)
  }
  
  #rescaling differences to avoid issues with very large or very small values
  #leading to numerical issues
  diffs <- diffs/stats::median(diffs)
  
  if (model == "rw1"){
    pen <- prec_rw1(start = i, end = j, n = n, dists = diffs)
  } else if(model == "ou"){
    pen <- prec_ou(start = i, end = j, n = n, dists = diffs, alpha = alpha)
  } else if(model == "ar1"){
    pen <- prec_ar1(start = i, end = j, n = n, dists = diffs, rho = rho)
  } else if (model %in% c("rw2_d", "rw2")){
    deriv <- model == "rw2_d"
    if(cyclic){
      end_dist <- diffs[n]
    } else{
      end_dist <- Inf
    }
      #rw2 penalties handle differences differently from the other models
      pen <- prec_rw2(diffs[1:(n-1)],n = n, end_dist = end_dist, deriv)
      if(deriv){
        node_labels <- c(node_labels, paste0("d_", node_labels))
      }
    } else message(stop("Model type '", model, "' is not yet implemented.")) 
  
  if (cyclic) {
    type <- c("cyclic", "sequential")
    params <- list(
      rho = rho,
      alpha  = alpha,
      cyclic = cyclic,
      end_points = end_points,
      end_dist = end_dist
    )
  } else {
    type = "sequential"
    params <- list(rho = rho, alpha = alpha)
  }
  
  pen_config <- mrf_config(
    type = type,
    model = model,
    params = params,
    node_labels = node_labels,
    delta = delta,
    obj = NULL
  )
  
  pen <- as_mrf_penalty(as.matrix(pen), config = pen_config)
  
  pen
}
