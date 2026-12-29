#######################################################################################
#' ROT Bandwidth selection
#'
#' Internal Function
#' @param y_data Numeric matrix/data frame, the raw data of independent.
#' @param x_data Numeric matrix/data frame, the raw data of covariates.
#' @param y_grid Numeric vector, the evaluation points.
#' @param x Numeric, specifies the evaluation point(s) in the x-direction.
#' @param p Integer, polynomial order.
#' @param q Integer, polynomial order.
#' @param mu Integer, order of derivative.
#' @param nu Integer, order of derivative.
#' @param kernel_type String, the kernel.
#' @param regularize Boolean.
#' @return bandwidth sequence
#' @keywords internal
bw_rot <- function(y_data, x_data, y_grid, x, p, q, mu, nu, kernel_type, regularize) {
  .select_bw(y_data, x_data, y_grid, x, p, q, mu, nu, kernel_type, regularize, "mse-rot")
}

#######################################################################################
#' IROT Bandwidth selection
#'
#' Internal Function
#' @param y_data Numeric matrix/data frame, the raw data of independent.
#' @param x_data Numeric matrix/data frame, the raw data of covariates.
#' @param y_grid Numeric vector, the evaluation points.
#' @param x Numeric, specifies the evaluation point(s) in the x-direction.
#' @param p Integer, polynomial order.
#' @param q Integer, polynomial order.
#' @param mu Integer, order of derivative.
#' @param nu Integer, order of derivative.
#' @param kernel_type String, the kernel.
#' @param regularize Boolean.
#' @return bandwidth sequence
#' @keywords internal
bw_irot <- function(y_data, x_data, y_grid, x, p, q, mu, nu, kernel_type, regularize) {
  .select_bw(y_data, x_data, y_grid, x, p, q, mu, nu, kernel_type, regularize, "imse-rot")
}

# Minimize the sum of squared leading biases plus the leading variance.
# Search globally first because the two bias terms may have opposite signs.
.minimize_bw <- function(terms, a, b, r, upper, lower) {
  left <- log(max(lower, 0.001))
  right <- log(upper)
  for (step in 1:4) {
    h <- exp(seq(left, right, length.out = 101))
    loss <- (outer(terms[, 1], h^a) + outer(terms[, 2], h^b))^2 +
      outer(terms[, 3], h^(-r))
    i <- which.min(colSums(loss))
    left <- log(h[max(1, i - 1)])
    right <- log(h[min(101, i + 1)])
  }
  max(lower, h[i])
}

.select_bw <- function(y_data, x_data, y_grid, x, p, q, mu, nu, kernel_type, regularize, bw_type) {
  n <- length(y_data)
  d <- ncol(x_data)
  sx <- apply(x_data, 2, stats::sd)
  sy <- stats::sd(y_data)
  dx <- sweep(sweep(x_data, 2, x), 2, sx, "/")
  dy <- (y_data - mean(y_data)) / sy
  points <- (y_grid - mean(y_data)) / sy
  if (choose(d + q, q) > n || p + 1 > n) {
    warning("Insufficient rows for the local design. Using the full support.")
    upper <- max(2, abs(dx), max(dy) - min(points), max(points) - min(dy)) * 1.01
    return(rep(upper, length(points)))
  }
  design <- cbind(1, dx)
  beta <- as.vector(MASS::ginv(design, tol = max(dim(design)) * .Machine$double.eps) %*% dy)
  sigma <- sqrt(mean((dy - design %*% beta)^2))
  px <- .powers(d, q)
  py <- .powers(1, p)
  a <- q + 1 - nu
  b <- p + 1 - mu
  r <- d + 2 * nu + max(2 * mu - 1, 0)
  base <- n^(-1 / (2 * min(a, b) + r))
  dist <- apply(abs(dx), 1, max)
  xmin <- sort(dist)[min(n, 20 + nrow(px))]
  floors <- vapply(points, function(t) max(xmin, sort(abs(dy - t))[min(n, 21 + p)]),
                   numeric(1)) * (1 + 1e-7)
  upper <- max(2, dist, max(dy) - min(points), max(points) - min(dy)) * 1.01
  pilot <- pmax(base, floors)
  lower <- if (regularize) floors else numeric(length(points))
  terms <- matrix(NA_real_, length(points), 3)
  shift <- -as.vector(dx %*% beta[-1])
  slope <- sum(apply(px[rowSums(px) == nu, , drop = FALSE], 1,
                     function(m) prod((-beta[-1] / sx)^m)))
  idx <- order(dy)
  for (k in seq_along(points)) {
    if (sigma <= 1e-10) break
    t <- points[k]
    for (h in c(pilot[k], upper)) {
      xf <- .local_map(dx / h, px, nu, sx * h, kernel_type)
      yf <- .local_map(matrix((dy - t) / h), py, mu, h, kernel_type)
      if (!is.null(xf) && !is.null(yf)) break
    }
    if (is.null(xf) || is.null(yf)) next
    wx <- as.vector(crossprod(xf$L, xf$e))
    wy <- as.vector(crossprod(yf$L, yf$e))
    bx <- sum(wx * shift^(q + 1)) * normal_dgps(t, mu + q + 1, beta[1], sigma) / factorial(q + 1)
    by <- sum(wy * (dy - t)^(p + 1)) * slope * normal_dgps(t, nu + p + 1, beta[1], sigma) / factorial(p + 1)
    if (mu > 0) {
      v <- sum(diff(dy[idx]) * cumsum(wy[idx])[-n]^2) * normal_dgps(t, 1, beta[1], sigma)
    } else {
      prob <- normal_dgps(t, 0, beta[1], sigma)
      v <- prob * (1 - prob)
    }
    terms[k, ] <- c(bx / h^a, by / h^b, v * sum(wx^2) * h^r)
  }
  valid <- rowSums(!is.finite(terms)) == 0 & terms[, 3] > 0
  if (!all(valid)) warning("Gaussian reference unavailable at some points. Using the pilot where needed.")
  if (bw_type == "imse-rot") {
    common <- if (any(valid)) {
      .minimize_bw(terms[valid, , drop = FALSE], a, b, r, upper, max(lower))
    } else max(pilot)
    return(rep(common, length(points)))
  }
  vapply(seq_along(points), function(i) {
    if (valid[i]) .minimize_bw(terms[i, , drop = FALSE], a, b, r, upper, lower[i]) else pilot[i]
  }, numeric(1))
}

#######################################################################################
#' S matrix
#' Internal Function
#'
#' Generate Matrix
#' @param eval_pt evaluation point
#' @param p Nonnegative integer, polynomial order.
#' @param kernel_type String, kernel type
#' @return a (p+1)-by-(p+1) matrix
#' @keywords internal
S_exact <- function(lower = -1, upper = 1, eval_pt, p, kernel_type) {
  if (length(eval_pt) == 1) {
    # generating upper and lower limits of integration
    lower_lim <- max(lower, -1)
    upper_lim <- min(upper, 1)
    # looping over range of polynomials for which we need to evaluate integral
    poly_list <- matrix(0L, nrow = 2 * p + 1, ncol = 1)
    if (lower_lim < upper_lim) {
      for (i in 0:(2 * p)) {
        # evaluating integral
        poly_list[i + 1, 1] <- int_val(i, lower_lim, upper_lim, kernel_type)
      }
    }
    # initialize matrix of polynomials to be filled
    poly_mat <- matrix(0L, nrow = (p + 1), ncol = (p + 1))
    for (j in 1:(p + 1)) {
      # fill matrix by selecting (p+1) consecutive elemnts of vector to fill each column
      poly_mat[, j] <- poly_list[j:(j + p)]
    }
    # matrix with all the denominators (factorials)
    fact_mat <- factorial(c(0:p)) %*% t(factorial(c(0:p)))
    # completing the S_y matrix
    s_y <- stats::dnorm(eval_pt[1]) * poly_mat / fact_mat
  } else {
    # generating matrix of polynomial orders
    poly_list <- c(0)
    for (i in 1:p) {
      vec_len <- sum(basis_vec(eval_pt, p, i))
      poly_list <- append(poly_list, rep(i, vec_len), after = length(poly_list))
    }
    poly_mat <- matrix(0L, nrow = length(poly_list), ncol = length(poly_list))
    poly_mat[, 1] <- poly_list
    poly_mat[1, ] <- poly_list
    # filling matrix and scaling
    for (i in 2:length(poly_list)) {
      for (j in 2:length(poly_list)) {
        if (i == j) {
          poly_mat[i, j] <- int_val(
            l = poly_mat[1, j] + poly_mat[i, 1], a = -1,
            b = 1, kernel_type = kernel_type
          ) / (factorial(poly_mat[1, j]) * factorial(poly_mat[i, 1]))
        } else {
          poly_mat[i, j] <- int_val(
            l = poly_mat[1, j] + poly_mat[i, 1], a = -1,
            b = 1, kernel_type = kernel_type
          )^2 / (factorial(poly_mat[1, j]) * factorial(poly_mat[i, 1]))
        }
      }
    }
    # matrix with all the denominators (factorials)
    # fact_mat = factorial(c(0:p))%*%t(factorial(c(0:p)))
    s_y <- poly_mat
  }
  # return the S matrix
  return(s_y)
}

#' @title T matrix
#' Internal Function
#' Generate Matrix
#' @param eval_pt evaluation point
#' @param p Nonnegative integer, polynomial order.
#' @param kernel_type String, kernel type
#' @return a (p+1)-by-(p+1) matrix
#' @keywords internal
T_y_exact <- function(lower = -1, upper = 1, eval_pt, p, kernel_type = "uniform") {
  # ##########################################
  # TODO: need to adapt for other kernels
  # ##########################################
  # initialize empty array for filling with integrated values
  v <- matrix(0L, nrow = (p + 1), ncol = (p + 1))
  # limits of integration
  a <- max(lower, -1)
  b <- min(upper, 1)
  # looping over range of polynomials for which we need to integrate
  if (a < b) {
    for (i in 0:p) {
      for (j in 0:p) {
        # integral evaulation
        if (kernel_type == "uniform") {
          # computing all numerators and denominators
          num1 <- -(b^(i + j + 3) - a^(i + j + 3))
          denom1 <- (i + 1) * (i + 2) * (i + j + 3)
          num2 <- -(a^(i + 2) * (b^(j + 1) - a^(j + 1)))
          denom2 <- ((i + 2) * (j + 1))
          num3 <- b^(i + 1) * (b^(j + 2) - a^(j + 2))
          denom3 <- (i + 2) * (j + 2)
          # computing final integral value
          v[i + 1, j + 1] <- (num1 / denom1 + num2 / denom2 + num3 / denom3) / 4
        } else if (kernel_type == "triangular") {

        } else if (kernel_type == "epanechnikov") {

        }
      }
    }
  }
  # matrix with all the denominators (factorials)
  fact_mat <- factorial(c(0:p)) %*% t(factorial(c(0:p)))
  # completing the S_y matrix
  t_y <- v / fact_mat
  return(t_y)
}

#' @title C matrix
#' Internal Function
#' @param eval_pt evaluation point.
#' @param m derivative order.
#' @param p Nonnegative integer, polynomial order.
#' @param kernel_type String, kernel type
#' @return a (p+1)-by-1 matrix
#' @keywords internal
c_exact <- function(lower = -1, upper = -1, eval_pt, m, p, kernel_type) {
  if (length(eval_pt) == 1) {
    # initialize empty array for filling with integrated values
    v <- matrix(0L, nrow = p + 1, ncol = 1)
    # setting limits of integration
    lower_lim <- max(lower, -1)
    upper_lim <- min(upper, 1)
    if (lower_lim < upper_lim) {
      for (i in 0:p) {
        # evaluted integrals
        v[i + 1, 1] <- int_val(i + m, lower_lim, upper_lim, kernel_type) / (factorial(m))
      }
    }
  } else {
    v <- sum(basis_vec(eval_pt, p, i))
  }
  return(v)
}

dmvnorm_deriv1 <- function(X, mu = rep(0, ncol(X)), sigma = diag(ncol(X))) {
  fn <- function(x) -1 * c((1 / sqrt(det(2 * pi * sigma))) * exp(-0.5 * t(x - mu) %*% solve(sigma) %*% (x - mu))) * solve(sigma, (x - mu))
  out <- t(apply(X, 1, fn))
  return(out)
}
# Internal Function
#
# Generate Matrix
# @param eval_pt evaluation point
# @param p Nonnegative integer, polynomial order.
# @param kernel_type String, kernel type
# @return a (p+1)-by-(p+1) matrix
# @keywords internal
# S_x_exact = function(eval_pt, p, kernel_type){
#   # generating upper and lower limits of integration
#   lower_lim = -1
#   upper_lim = 1
#   # looping over range of polynomials for which we need to evaluate integral
#   poly_list = matrix(0L, nrow = 2*p+1, ncol = 1)
#   if (lower_lim < upper_lim){
#     for (i in 0:(2*p)){
#       # evaluating integral
#       poly_list[i+1, 1] = int_val(i, lower_lim, upper_lim, kernel_type)
#     }
#   }
#   # initialize matrix of polynomials to be filled
#   poly_mat = matrix(0L, nrow = (p+1), ncol = (p+1))
#   for (j in 1:(p+1)){
#     # fill matrix by selecting (p+1) consecutive elemnts of vector to fill each column
#     poly_mat[, j] = poly_list[j:(j+p)]
#   }
#   # matrix with all the denominators (factorials)
#   fact_mat = factorial(c(0:p))%*%t(factorial(c(0:p)))
#   # completing the S_y matrix
#   s_y = poly_mat/fact_mat
#   # return the S_y matrix
#   return(s_y)
# }
################################################################################
#' Internal function.
#'
#' Calculates density and higher order derivatives for Gaussian models.
#'
#' @param x Scalar, point of evaluation.
#' @param v Nonnegative integer, the derivative order (0 indicates cdf, 1 indicates pdf, etc.).
#' @param mean Scalar, the mean of the normal distribution.
#' @param sd Strictly positive scalar, the standard deviation of the normal distribution.
#'
#' @keywords internal

normal_dgps <- function(x, v, mean, sd) {
  z <- (x - mean) / sd
  if (v == 0) return(stats::pnorm(z))
  h0 <- 1
  h1 <- z
  if (v > 2) for (i in 2:(v - 1)) {
    h2 <- z * h1 - (i - 1) * h0
    h0 <- h1
    h1 <- h2
  }
  hermite <- if (v == 1) 1 else h1
  (-1)^(v - 1) * hermite * stats::dnorm(z) / sd^v
}
