#######################################################################################
# This file contains code for basic utility functions used in other computations
#######################################################################################

#' @title Polynomial order vector
#' @description Generates list of all combinations
#' of length less than or equal to d of numbers that add up to n.
#' @param n Total value of each combination
#' @param d Maximum length of combinations
mvec <- function(n, d) {
  if (d == 1) {
    mvec <- n
  } else {
    pvec <- print_all_sumC(n)
    for (j in 1:length(pvec)) {
      if (length(pvec[[j]]) < d) {
        pvec[[j]] <- append(pvec[[j]], rep(0, d - length(pvec[[j]])))
      }
    }
    v <- c()
    for (i in 1:length(pvec)) {
      v <- append(v, combinat::permn(pvec[[i]]))
    }
    v <- v[lengths(v) <= d]
    mvec <- unique(c(v, combinat::permn(c(n, rep(0, d - 1)))))
  }
  return(mvec)
}

#' @title  Polynomial basis vector expansion
#' @description Generate polynomial basis vector up to order p.
#' has multivariate functionality as described in the main paper
#' normalized by factorials in denominator.
#' NOTE: currently works only up to 4th degree polynomial expansion for multivariate \code{x}.
#' @param x A number or vector.
#' @param p A number (integer).
#' @return Polynomial basis of \code{x} up to degree \code{p}.
#' @examples poly_base(x = 2, p = 5)
#' @export
poly_base <- function(x, p) {
  E <- .powers(length(x), .check_order(p, if (length(x) > 1) 4 else 20))
  v <- apply(E, 1, function(k) prod(as.numeric(x)^k / factorial(k)))
  if (length(x) == 1) matrix(v, nrow = 1) else v
}

#' @title Unit basis vector
#' @description Function to generate unit basis vector according to polynomial order
#' and derivative order. This function returns unit vector that is the same size
#' as the vector returned by \code{poly_base(x, p)}.
#' @param x Sample input scalar or vector.
#' @param p Polynomial order.
#' @param mu Derivative order.
#' @return Vector of appropriate length with ones corresponding to entries of order \code{mu}.
#' @examples basis_vec(x = 2, p = 5, mu = 1)
#' @export
basis_vec <- function(x, p, mu) {
  E <- .powers(length(x), .check_order(p, if (length(x) > 1) 4 else 20))
  matrix(as.numeric(rowSums(E) == .check_order(mu, p)))
}

#' @title Lp integral (Internal Function)
#' @description Local polynomial integral evaluation
#' calculation of elements of S_y and middle integral (evaluating integral at end points).
#' @param l Degree of polynomial being integrated.
#' @param a Lower limit of integration.
#' @param b Upper limit of integration.
#' @param kernel_type Type of kernel function. Choose from "uniform", "triangular", "epanechnikov".
#' @return Value of integral.
#' @keywords internal
int_val <- function(l, a, b, kernel_type) {
  if (kernel_type == "triangular") {
    if (a >= 0 && b >= 0) {
      num <- a^(l + 1) * (-2 + a + (-1 + a) * l) + b^(l + 1) * (2 + l - b * (1 + l))
      denom <- (l + 1) * (l + 2)
      v <- num / denom
    } else if (a < 0 && b > 0) {
      num1 <- -a^(l + 1) * (2 + a + l + a * l)
      denom1 <- 2 + 3 * l + l * l
      num2 <- (2 + l) * b^(l + 1) - (l + 1) * b^(l + 2)
      denom2 <- (l + 1) * (l + 2)
      v <- num1 / denom1 + num2 / denom2
    } else if (a < 0 && b < 0) {
      num <- -a^(l + 1) * (2 + a + l + a * l) + b^(l + 1) * (2 + l + b + b * l)
      denom <- (l + 1) * (l + 2)
      v <- num / denom
    }
  } else if (kernel_type == "uniform") {
    v <- 0.5 * (b^(l + 1) - a^(l + 1)) / (l + 1)
  } else if (kernel_type == "epanechnikov") {
    num <- (l + 1) * a^(l + 3) - (l + 3) * a^(l + 1) + b^(l + 1) * (3 + l - (b^2) * (l + 1))
    denom <- (l + 1) * (l + 3)
    v <- 0.75 * num / denom
  }
  return(v)
}

#' @title Kernel Evaluation function (Internal Function)
#' @description Function that evaluates product kernel at x based on the chosen function.
#' @param x Evaluation point.
#' @param kernel_type Type of kernel function. Choose from "uniform", "triangular", "epanechnikov".
#' @return Kernel evaluated at \code{x}.
#' @keywords internal
kernel_eval <- function(x, kernel_type) {
  if (kernel_type == "uniform") {
    k <- ifelse(abs(x) <= 1, 0.5, 0)
  } else if (kernel_type == "triangular") {
    k <- (1 - abs(x)) * ifelse(abs(x) <= 1, 1, 0)
  } else if (kernel_type == "epanechnikov") {
    k <- 0.75 * (1 - x^2) * ifelse(abs(x) <= 1, 1, 0)
  }
  k <- prod(k)
  return(k)
}

#' @title Matrix invertibility check
#' @description Function to check intertibility of matrix.
#' @return TRUE if matrix is invertible.
#' @param m Matrix
#' @keywords internal
check_inv <- function(m) class(try(solve(m), silent = T)) == "matrix"

.check_order <- function(v, limit = 20) {
  if (!is.numeric(v) || length(v) != 1 || !is.finite(v) || v != floor(v) || v < 0 || v > limit)
    stop("Invalid derivative or polynomial order.")
  v
}

.flag <- function(v) {
  if (!is.logical(v) || length(v) != 1 || is.na(v)) stop("Expected TRUE or FALSE.")
  v
}

.powers <- function(d, p) {
  if (!d) stop("At least one covariate is required.")
  degree <- function(d, k) {
    if (d == 1) return(matrix(k, 1, 1))
    if (k == 0) return(matrix(0, 1, d))
    do.call(rbind, lapply(k:0, function(j) cbind(j, degree(d - 1, k - j))))
  }
  do.call(rbind, lapply(0:p, function(k) {
    E <- degree(d, k)
    E[order(rowSums(E > 0)), , drop = FALSE]
  }))
}

.sample_inputs <- function(x_data, y_data, x, y_grid, ng, grid_spacing, p, q, mu, nu,
                           kernel_type, bw = NULL) {
  X <- as.matrix(x_data)
  y <- as.matrix(y_data)
  if (!is.numeric(X) || !is.numeric(y) || ncol(y) != 1 || nrow(y) != nrow(X) || !ncol(X))
    stop("Supply one numeric outcome and at least one numeric covariate per row.")
  keep <- stats::complete.cases(X, y)
  if (any(!keep)) warning(sum(!keep), " incomplete rows omitted.")
  X <- X[keep, , drop = FALSE]
  y <- y[keep, 1]
  if (length(y) < 2 || any(!is.finite(X)) || any(!is.finite(y)))
    stop("At least two finite observations are required.")
  if (stats::sd(y) <= 0 || any(apply(X, 2, stats::sd) <= 0))
    stop("Each variable must have positive sample standard deviation.")
  if (is.null(x)) x <- apply(X, 2, stats::median)
  if (!is.numeric(x) || length(x) != ncol(X) || any(!is.finite(x)))
    stop("Supply one finite evaluation point per covariate.")
  if (!grid_spacing %in% c("", "even", "es", "quantile")) stop("Invalid grid spacing.")
  if (is.null(y_grid)) {
    if (is.null(ng)) ng <- if (length(bw) > 1) length(bw) else 19
    if (.check_order(ng, Inf) < 1) stop("ng must be a positive integer.")
    lim <- stats::quantile(y, c(.1, .9))
    y_grid <- if (grid_spacing == "quantile") {
      stats::quantile(y, seq(.1, .9, length.out = ng))
    } else seq(lim[1], lim[2], length.out = ng)
  }
  if (!is.numeric(y_grid) || !length(y_grid) || any(!is.finite(y_grid)) ||
      (is.matrix(y_grid) && min(dim(y_grid)) > 1)) stop("Expected a nonempty finite grid vector.")
  if (is.null(p)) p <- if (is.null(mu)) 2 else mu + 1
  if (is.null(q)) q <- if (is.null(nu)) 1 else nu + 1
  if (is.null(mu)) mu <- min(1, p)
  if (is.null(nu)) nu <- 0
  if (.check_order(mu) > .check_order(p) ||
      .check_order(nu) > .check_order(q, if (ncol(X) > 1) 4 else 20))
    stop("Derivative order cannot exceed polynomial order.")
  kernel <- match.arg(tolower(kernel_type[1]), c("epanechnikov", "triangular", "uniform"))
  list(x_data = X, y_data = y, x = as.vector(x), y_grid = as.vector(y_grid),
       p = p, q = q, mu = mu, nu = nu, kernel_type = kernel)
}
