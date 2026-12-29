#######################################################################################
# This file contains code for generating point estimates (Internal Functions)
#######################################################################################

#' @title lpcde_fn: Conditional density estimator.
#' @description Function for estimating the density function and its derivatives.
#' @param y_data Response variable dataset, vector.
#' @param x_data Covariate dataset, vector or matrix.
#' @param y_grid Numeric vector, specifies the grid of evaluation points along y-direction.
#' @param x Numeric vector or matrix, specifies the grid of evaluation points along x-direction.
#' @param p Polynomial order for y.
#' @param q Polynomial order for covariates.
#' @param p_RBC Nonnegative integer, specifies the order of the local polynomial for \code{Y} used to
#' construct bias-corrected point estimates. (Default is \code{p+1}.)
#' @param q_RBC Nonnegative integer, specifies the order of the local polynomial for \code{X} used to
#' construct bias-corrected point estimates. (Default is \code{q+1}.)
#' @param bw Numeric, bandwidth vector.
#' @param mu Degree of derivative with respect to y.
#' @param nu Degree of derivative with respect to x.
#' @param kernel_type Kernel function choice.
#' @param cov_flag Flag for covariance estimation option.
#' @param rbc Boolean for whether to return RBC estimate and standard errors.
#' @param nonneg,normalize Apply optional density constraints.
#' @return Conditional density estimate at all grid points.
#' @keywords internal
#' @importFrom Rdpack reprompt
lpcde_fn <- function(y_data, x_data, y_grid, x, p, q, p_RBC, q_RBC, bw, mu, nu,
                     cov_flag, kernel_type, rbc = FALSE, nonneg = FALSE, normalize = FALSE) {
  fit <- function(py, qx) {
    .local_fit(x_data, y_data, x, y_grid, bw, py, qx, mu, nu, kernel_type,
               cov_flag, nonneg, normalize)
  }
  a <- fit(p, q)
  b <- if (!rbc || (p == p_RBC && q == q_RBC)) a else fit(p_RBC, q_RBC)
  list(est = cbind(y_grid, bw, est = a$est, est_RBC = b$est, se = a$se, se_RBC = b$se),
       CovMat = list(CovMat = a$cov, CovMat_RBC = b$cov), x = x,
       eff_n = .counts(x_data, y_data, x, y_grid, bw),
       singular_flag = a$singular_flag || b$singular_flag)
}

.counts <- function(X, y, x, grid, bw) {
  dx <- apply(abs(sweep(sweep(X, 2, x), 2, apply(X, 2, stats::sd), "/")), 1, max)
  sy <- stats::sd(y)
  vapply(seq_along(grid), function(i) {
    sum(dx <= bw[i] & abs(y - grid[i]) / sy <= bw[i])
  }, integer(1))
}

# Linear map from responses to coefficients of a weighted polynomial.
.local_map <- function(z, powers, derivative, scale, kernel) {
  inside <- rowSums(abs(z) > 1) == 0
  if (sum(inside) < nrow(powers)) return(NULL)
  z[!inside, ] <- 0
  w <- as.numeric(inside)
  design <- matrix(1, nrow(z), nrow(powers))
  for (j in seq_len(ncol(z))) {
    if (kernel == "triangular") w <- w * (1 - abs(z[, j]))
    if (kernel == "epanechnikov") w <- w * (1 - z[, j]^2)
    design <- design * outer(z[, j], powers[, j], "^")
  }
  s <- svd(sqrt(w) * design)
  if (min(s$d) <= .Machine$double.eps * max(dim(design)) * max(s$d)) return(NULL)
  L <- s$v %*% (t(s$u * sqrt(w)) / s$d)
  e <- numeric(nrow(powers))
  for (i in which(rowSums(powers) == derivative)) {
    e[i] <- prod(factorial(powers[i, ]) / scale^powers[i, ])
  }
  list(design = design, L = L, e = e)
}

.trapezoids <- function(grid) {
  idx <- order(grid)
  widths <- diff(grid[idx])
  if (!length(widths) || any(widths <= 0)) {
    stop("Normalization requires at least two distinct, nonrepeated grid points.")
  }
  w <- numeric(length(grid))
  w[idx] <- (c(0, widths) + c(widths, 0)) / 2
  w
}

.local_fit <- function(X, y, x, grid, bw, p, q, mu, nu, kernel, cov_flag, nonneg, normalize) {
  n <- length(y)
  ng <- length(grid)
  sx <- apply(X, 2, stats::sd)
  sy <- stats::sd(y)
  idx <- order(y)
  dx <- sweep(sweep(X[idx, , drop = FALSE], 2, x), 2, sx, "/")
  y <- y[idx]
  first <- match(y, y)
  last <- findInterval(y, y)
  if (choose(ncol(X) + q, q) > n || p + 1 > n) {
    missing <- rep(NA_real_, ng)
    cov <- if (cov_flag == "off") NA else matrix(NA_real_, ng, ng)
    return(list(est = missing, se = missing, cov = cov, singular_flag = TRUE))
  }
  px <- .powers(ncol(X), q)
  py <- .powers(1, p)
  inference <- cov_flag != "off"
  values <- matrix(NA_real_, 1 + n * inference, ng)
  for (i in seq_along(grid)) {
    h <- bw[i]
    xf <- .local_map(dx / h, px, nu, sx * h, kernel)
    yf <- .local_map(matrix((y - grid[i]) / sy / h), py, mu, sy * h, kernel)
    if (is.null(xf) || is.null(yf)) next
    B <- xf$design
    A <- yf$design
    # All first-stage coefficients at the last index of each tied group.
    P <- apply(t(xf$L), 2, cumsum)[last, , drop = FALSE]
    D <- yf$L %*% P
    values[1, i] <- crossprod(yf$e, D %*% xf$e)
    if (!inference) next
    rx <- 1 - rowSums(B * t(xf$L))
    ry <- 1 - rowSums(A * t(yf$L))
    # Refit high-leverage deletions to distinguish rank loss from cancellation.
    unstable <- which(rx < 1e-6 | ry < 1e-6)
    rx[unstable] <- ry[unstable] <- 1
    # A rank-one deletion in both regressions. The reverse sum includes
    # every threshold greater than or equal to the deleted outcome.
    lx <- as.vector(crossprod(xf$L, xf$e)) / rx
    ly <- as.vector(crossprod(yf$L, yf$e)) / ry
    tail_map <- apply(t(yf$L), 2, function(a) rev(cumsum(rev(a))))[first, , drop = FALSE]
    delta <- B %*% t(D) - tail_map
    cross <- rowSums(A * delta) - rowSums(B * P) + 1
    values[-1, i] <- values[1, i] + lx * (delta %*% yf$e) +
      ly * ((A %*% D - P) %*% xf$e + lx * cross)
    for (j in unstable) {
      xj <- .local_map(dx[-j, , drop = FALSE] / h, px, nu, sx * h, kernel)
      yj <- .local_map(matrix((y[-j] - grid[i]) / sy / h), py, mu, sy * h, kernel)
      if (is.null(xj) || is.null(yj)) {
        values[j + 1, i] <- NA_real_
        break
      }
      ends <- last[-j] - (last[-j] >= j)
      cdf <- cumsum(crossprod(xj$L, xj$e))[ends]
      values[j + 1, i] <- crossprod(yj$e, yj$L %*% cdf)
    }
  }
  if (nonneg) values[values < 0] <- 0
  if (normalize) {
    mass <- as.vector(values %*% .trapezoids(grid))
    bad <- !is.finite(mass) | mass <= 0
    if (any(bad)) {
      warning("Nonpositive or unavailable density mass. Affected normalized fits are missing.")
      mass[bad] <- NA_real_
    }
    values <- values / mass
    if (bad[1]) values[] <- NA_real_
  }
  se <- rep(NA_real_, ng)
  cov <- NA
  if (inference) {
    loo <- values[-1, , drop = FALSE]
    centered <- sweep(loo, 2, colMeans(loo))
    if (cov_flag == "diag") {
      cov <- matrix(NA_real_, ng, ng)
      diag(cov) <- (n - 1) / n * colSums(centered^2)
    } else {
      cov <- (n - 1) / n * crossprod(centered)
    }
    se <- sqrt(diag(cov))
  }
  list(est = values[1, ], se = se, cov = cov, singular_flag = any(!is.finite(values)))
}

#' @title Estimator construction
#' @description Function for estimating the density function and its derivatives.
#' @param y_data Response variable dataset, vector.
#' @param x_data Covariate dataset, vector or matrix.
#' @param y_grid Numeric vector, specifies the grid of evaluation points along y-direction.
#' @param x Numeric vector or matrix, specifies the grid of evaluation points along x-direction.
#' @param p Polynomial order for y.
#' @param q Polynomial order for covariates.
#' @param h Numeric, bandwidth vector.
#' @param mu Degree of derivative with respect to y.
#' @param nu Degree of derivative with respect to x.
#' @param kernel_type Kernel function choice.
#' @return Conditional density estimate at all grid points.
#' @keywords internal
fhat <- function(x_data, y_data, x, y_grid, p, q, mu, nu, h, kernel_type) {
  fit <- .local_fit(x_data, y_data, x, y_grid, h, p, q, mu, nu, kernel_type, "off", FALSE, FALSE)
  list(est = fit$est, eff.n = .counts(x_data, y_data, x, y_grid, h), singular_flag = fit$singular_flag)
}

#' @title cov_hat: covariance estimator
#' @description Function for estimating the variance-covariance matrix.
#' @param y_data Response variable dataset, vector.
#' @param x_data Covariate dataset, vector or matrix.
#' @param y_grid Numeric vector, specifies the grid of evaluation points along
#' y-direction.
#' @param x Numeric vector or matrix, specifies the grid of evaluation points
#' along x-direction.
#' @param p Polynomial order for y.
#' @param q Polynomial order for covariates.
#' @param h Numeric, bandwidth vector.
#' @param mu Degree of derivative with respect to y.
#' @param nu Degree of derivative with respect to x.
#' @param kernel_type Kernel function choice.
#' @param cov_flag Flag for covariance estimation option.
#' @return Covariance matrix for all the grid points
#' @keywords internal
cov_hat <- function(x_data, y_data, x, y_grid, p, q, mu, nu, h, kernel_type, cov_flag) {
  fit <- .local_fit(x_data, y_data, x, y_grid, h, p, q, mu, nu, kernel_type, cov_flag, FALSE, FALSE)
  list(cov = fit$cov, singular_flag = fit$singular_flag)
}

#' @title bx
#' @description Function for estimating the constants in the estimation formula
#' @param datavec Dataset, vector.
#' @param s_mat S_hat matrix.
#' @param q Polynomial order.
#' @param kernel_type Kernel function choice.
#' @return Vector of products for each data point.
#' @keywords internal
b_x <- function(datavec, s_mat, e_vec, q, kernel_type) {
  datavec <- as.matrix(datavec)
  eff_n <- length(datavec[, 1])
  if (ncol(datavec) == 1) {
    x <- datavec[, 1]
    r <- matrix(1, nrow = eff_n, ncol = q + 1)
    if (q > 0) {
      for (j in 1:q) {
        r[, j + 1] <- r[, j] * x / j
      }
    }
    if (kernel_type == "uniform") {
      k <- ifelse(abs(x) <= 1, 0.5, 0)
    } else if (kernel_type == "triangular") {
      k <- (1 - abs(x)) * ifelse(abs(x) <= 1, 1, 0)
    } else if (kernel_type == "epanechnikov") {
      k <- 0.75 * (1 - x^2) * ifelse(abs(x) <= 1, 1, 0)
    }
    return(matrix(as.vector((r * k) %*% (s_mat %*% e_vec)), nrow = 1))
  }

  Rq <- matrix(0L, ncol = eff_n)
  for (i in 1:eff_n) {
    Rq[i] <- (poly_base(datavec[i, ], q) * kernel_eval(datavec[i, ], kernel_type)) %*% (s_mat %*% e_vec)
  }
  return(Rq)
}
