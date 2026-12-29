############################################################################################
# This file contains code for generating conditional density estimate (External Functions)
############################################################################################

#' @title Local polynomial conditional density estimation
#' @description \code{\link{lpcde}} implements the local polynomial regression based
#' conditional density (and derivatives). The estimator proposed in
#' \insertCite{bernoulli}{lpcde}.
#' Robust bias-corrected inference methods, both pointwise (confidence intervals) and
#' uniform (confidence bands), are also implemented.
#' @param x_data Numeric matrix/data frame, the raw data of covariates.
#' @param y_data Numeric outcome vector or one-column matrix. Incomplete rows are omitted jointly.
#' @param y_grid Numeric grid in original outcome units. The default is 19 evenly spaced
#' points from the tenth to the ninetieth sample percentile.
#' @param x Numeric, specifies the grid of evaluation points in the x-direction. When set to default,
#' the evaluation point will be chosen as the median of the x data. To generate
#' estimates for multiple conditioning values, please loop over the x values and
#' evaluate the lpcde function at each point.
#' @param bw One positive bandwidth or one per grid point. Both supplied and
#' selected values multiply each variable's own sample standard deviation.
#' If omitted, use \code{\link{lpbwcde}}.
#' @param p Nonnegative integer, specifies the order of the local polynomial for \code{Y} used to
#' construct point estimates. (Default is \code{2}.)
#' @param q Nonnegative integer, specifies the order of the local polynomial for \code{X} used to
#' construct point estimates. (Default is \code{1}.)
#' @param p_RBC Nonnegative integer, specifies the order of the local polynomial for \code{Y} used to
#' construct bias-corrected point estimates. (Default is \code{p+1}.)
#' @param q_RBC Nonnegative integer, specifies the order of the local polynomial for \code{X} used to
#' construct bias-corrected point estimates. (Default is \code{q+1}.)
#' @param mu Nonnegative integer, specifies the derivative with respect to \code{Y} of the
#' distribution function to be estimated. \code{0} for the distribution function,
#' \code{1} (default) for the density function, etc.
#' @param nu Nonnegative total derivative order in the covariates (default 0).
#' For multiple covariates the result sums each partial derivative of this total
#' order once, expressed in the original coordinates.
#' @param rbc Boolean. TRUE (default) for bias correction, required for valid uniform inference.
#' @param kernel_type String, specifies the kernel function, should be one of
#' \code{"triangular"}, \code{"uniform"}, and \code{"epanechnikov"}(default).
# @param var_type String, specifies the type of variance estimator to be used.
# choose from \code{"ustat"} or \code{"asymp"}.
#' @param bw_type Gaussian-reference rule of thumb. Use \code{"imse-rot"} (default)
#' for one common bandwidth or \code{"mse-rot"} for a bandwidth at each point.
#' @param ng Int, number of grid points to be used. generates evenly space points over the support of the data.
#' @param grid_spacing String, If equal to "quantile" will generate quantile-spaced grid evaluation points, otherwise will generate equally spaced points.
#' @param normalize If TRUE, divide each density fit and its deletion replicates by
#' their respective trapezoidal integrals on the sorted grid. Supply at least two
#' distinct points without duplicates. Missing or nonpositive mass gives missing results.
#' @param nonneg If TRUE, truncate each density fit and its deletion replicates at zero
#' before any normalization. Both options require \code{mu=1} and \code{nu=0}.
#' @param cov_flag String, specifies covariance computation. Must be one of "full" (default), "diag" or "off".
#' @return
#' \item{Estimate}{ A matrix containing (1) \code{grid} (grid points),\cr
#' (2) \code{bw} (bandwidths),\cr
#' (3) \code{est} (point estimates with p-th and q-th order local polynomial),\cr
#' (4) \code{est_RBC} (point estimates with p_RBC-th and q_RBC-th order local polynomial),\cr
#' (5) \code{se} (standard error corresponding to \code{est}. Set to NA if cov_flag="off").
#' (6) \code{se_RBC} (standard error corresponding to \code{est_RBC}). Set to NA if cov_flag="off"}
#' \item{CovMat}{Conventional and bias-corrected jackknife covariance matrices.
#' Uncomputed entries are missing.}
#' \item{eff_n}{Counts in the joint window including its endpoints.}
#' \item{singular_flag}{Whether any estimate or requested standard error is unavailable.}
#' \item{opt}{A list containing options passed to the function.}
#' @details The first regression uses inclusive outcome indicators. The second uses
#' all rows in the outcome window, including those outside the covariate window.
#' The delete-one jackknife holds scales, evaluation points and bandwidths fixed.
#' Missing estimates or standard errors signal unidentified fits. Joint counts at
#' most five trigger a warning. Uniform bands require full covariance and use
#' the estimable part of the requested grid. A positive standard error is needed
#' for studentization. Constrained fits near zero can have nonregular inference.
#'
#' The point estimates, denoted by \code{est}, are constructed using local polynomial estimates of order \code{p} and \code{q},
#'  while the centering of the confidence intervals/bands, denoted by \code{est_RBC},
#'  are constructed using local polynomial estimates of order
#'  \code{p_RBC} and \code{q_RBC}. The confidence intervals/bands take the form:
#'  \code{[est_RBC - cv * SE(est_RBC) , est_RBC + cv * SE(est_RBC)]}, where \code{cv} denotes
#'  the appropriate critical value and \code{SE(est_RBC)} denotes a standard error estimate for
#'  the centering of the confidence interval/band. As a result, the confidence intervals/bands
#'  may not be centered at the point estimates because they have been bias-corrected.
#'  Setting \code{p_RBC} equal to \code{p} and \code{q_RBC} to \code{q}, results on centered
#'  at the point estimate confidence intervals/bands, but requires undersmoothing for
#'  valid inference (i.e., (I)MSE-optimal bandwidth for the density point estimator cannot
#'  be used). Hence the bandwidth would need to be specified manually when \code{q=p},
#'  and the point estimates will not be (I)MSE optimal. See Cattaneo, Jansson and Ma
#'  (2020a, 2020b) for details, and also Calonico, Cattaneo, and Farrell (2018, 2020)
#'  for robust bias correction methods.
#'
#'  Sometimes the density point estimates may lie outside
#'  of the confidence intervals/bands, which can happen if the underlying distribution exhibits
#'  high curvature at some evaluation point(s). One possible solution in this case is to
#'  increase the polynomial order \code{p} or to employ a smaller bandwidth.
#'
#' @author
#' Matias D. Cattaneo (maintainer). \email{matias.d.cattaneo@gmail.com}.
#'
#' Rajita Chandak. \email{rajita.chandak@gmail.com}.
#'
#' Michael Jansson. \email{michael.jansson.berkeley@gmail.com}.
#'
#' Xinwei Ma. \email{xinweima.pku@gmail.com}.
#'
#' @seealso Supported methods: \code{\link{coef.lpcde}}, \code{\link{confint.lpcde}},
#' \code{\link{plot.lpcde}}, \code{\link{print.lpcde}},
#' \code{\link{summary.lpcde}}, \code{\link{vcov.lpcde}}
#'
#'
#' @examples
#' # Density estimation example
#' n <- 500
#' x_data <- matrix(rnorm(n, mean = 0, sd = 1))
#' y_data <- matrix(rnorm(n, mean = x_data, sd = 1))
#' y_grid <- seq(from = -1, to = 1, length.out = 5)
#' model1 <- lpcde::lpcde(x_data = x_data, y_data = y_data, y_grid = y_grid, x = 0, bw = 0.5)
#' # summary of estimation
#' summary(model1)
#'
#' @references
#' \insertRef{bernoulli}{lpcde}\cr
#' \insertRef{JASA}{lpcde}\cr
#' \insertRef{rbc}{lpcde}\cr
#' \insertRef{lpdensitypaper}{lpcde}
#' @export
lpcde <- function(x_data, y_data, y_grid = NULL, x = NULL, bw = NULL, p = NULL, q = NULL,
                  p_RBC = NULL, q_RBC = NULL, mu = NULL, nu = NULL, rbc = TRUE, ng = NULL,
                  cov_flag = c("full", "diag", "off"),
                  normalize = FALSE, nonneg = FALSE, grid_spacing = "",
                  kernel_type = c("epanechnikov", "triangular", "uniform"),
                  bw_type = NULL) {
  inputs <- .sample_inputs(x_data, y_data, x, y_grid, ng, grid_spacing, p, q, mu, nu,
                           kernel_type, bw)
  x_data <- inputs$x_data
  y_data <- inputs$y_data
  x <- inputs$x
  y_grid <- inputs$y_grid
  ng <- length(y_grid)
  p <- inputs$p
  q <- inputs$q
  mu <- inputs$mu
  nu <- inputs$nu
  kernel_type <- inputs$kernel_type
  cov_flag <- match.arg(tolower(cov_flag[1]), c("full", "diag", "off"))
  if (!.flag(rbc)) {
    p_RBC <- p
    q_RBC <- q
  }
  if (is.null(p_RBC)) p_RBC <- p + 1
  if (is.null(q_RBC)) q_RBC <- q + 1
  if (.check_order(p_RBC) < p || .check_order(q_RBC, if (ncol(x_data) > 1) 4 else 20) < q)
    stop("RBC orders must be at least as large as estimation orders.")
  if ((.flag(nonneg) | .flag(normalize)) && (mu != 1 || nu != 0))
    stop("Constraints require density estimation (mu=1, nu=0).")
  if (is.null(bw)) {
    if (is.null(bw_type)) bw_type <- "imse-rot"
    bw_type <- match.arg(tolower(bw_type[1]), c("imse-rot", "mse-rot"))
    bw <- do.call(.select_bw, c(inputs, list(bw_type = bw_type, regularize = TRUE)))
  } else {
    if (!is.numeric(bw) || !length(bw) || any(!is.finite(bw)) || any(bw <= 0) ||
        (is.matrix(bw) && min(dim(bw)) > 1)) stop("Bandwidths must be finite and positive.")
    if (!length(bw) %in% c(1, ng)) stop("Supply one bandwidth or one per grid point.")
    bw <- rep(as.vector(bw), length.out = ng)
    bw_type <- "user provided"
  }
  lpcdest <- lpcde_fn(y_data, x_data, y_grid, x, p, q, p_RBC, q_RBC, bw, mu, nu,
                      cov_flag, kernel_type, rbc, nonneg, normalize)
  rownames(lpcdest$est) <- seq_len(ng)
  Result <- list(
    Estimate = lpcdest$est,
    CovMat = lpcdest$CovMat,
    eff_n = lpcdest$eff_n, singular_flag = lpcdest$singular_flag,
    opt = list(
      p = p, q = q, p_RBC = p_RBC, q_RBC = q_RBC,
      mu = mu, nu = nu, kernel = kernel_type, n = length(y_data), ng = ng,
      bw_type = bw_type, bw = bw, xeval = x, cov_flag = cov_flag,
      y_data_min = min(y_data), y_data_max = max(y_data),
      x_data_min = min(x_data), x_data_max = max(x_data),
      grid_min = min(y_grid), grid_max = max(y_grid)
    )
  )

  if (any(lpcdest$eff_n <= 5)) {
    warning("Some joint windows contain five or fewer observations.")
  }
  if (lpcdest$singular_flag == TRUE) {
    warning("Unidentified estimates or jackknife standard errors are missing.")
  }

  class(Result) <- c("lpcde")
  return(Result)
}
