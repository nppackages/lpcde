##################################################################################################
#' @title Data-driven bandwidth selection for local polynomial conditional density estimators
#'
#' @description  \code{\link{lpbwcde}} implements the bandwidth selection methods for local
#'   polynomial based conditional density (and derivatives) estimation proposed and studied
#'   in \insertCite{bernoulli}{lpcde}.
#'
#'   Companion command: \code{\link{lpcde}} for estimation and robust bias-corrected inference.
#'
#'   Related \code{Stata} and \code{R} packages useful for nonparametric estimation and inference are
#'   available at \url{https://nppackages.github.io/}.
#'
#' @param x_data Numeric matrix/data frame, the raw data of covariates.
#' @param y_data Numeric outcome vector or one-column matrix. Incomplete rows are omitted jointly.
#' @param y_grid Numeric grid in original outcome units. The default is 19 evenly spaced
#' points from the tenth to the ninetieth sample percentile.
#' @param x Numeric, specifies the evaluation point in the x-direction. Default is median of the dataset.
#' @param p Nonnegative integer, specifies the order of the local polynomial for \code{Y} used to
#' construct point estimates. (Default is \code{2}.)
#' @param q Nonnegative integer, specifies the order of the local polynomial for \code{X} used to
#' construct point estimates. (Default is \code{1}.)
#' @param mu Nonnegative integer, specifies the derivative with respect to \code{Y} of the
#' distribution function to be estimated. \code{0} for the distribution function,
#' \code{1} (default) for the density function, etc.
#' @param nu Nonnegative total derivative order in the covariates (default 0).
#' For multiple covariates the result sums each partial derivative of this total
#' order once, expressed in the original coordinates.
#' @param grid_spacing String, If equal to "quantile" will generate quantile-spaced grid evaluation points, otherwise will generate equally spaced points.
#' @param ng Int, number of grid points to be used in generating bandwidth estimates.
#' @param kernel_type String, specifies the kernel function, should be one of
#' \code{"triangular"}, \code{"uniform"} or \code{"epanechnikov"}.
#' @param bw_type Gaussian-reference rule of thumb. Use \code{"imse-rot"} (default)
#' for one common bandwidth or \code{"mse-rot"} for a bandwidth at each point.
#' @param regularize Logical, default TRUE. Apply separate lower bounds using
#' 20 plus the number of coefficients in each local regression, capped at sample size.
#' @details Bandwidths are in sample standard deviations of each variable.
#' The Gaussian reference fits a linear conditional mean with constant residual variance.
#' Pilot local polynomial weights estimate the first omitted Taylor terms and
#' the variance from nested outcome indicators. A log-scale search minimizes
#' their approximate mean squared error pointwise or averaged over the grid.
#' If the reference is degenerate the pilot is used with a warning.
#' @return
#' \item{BW}{A matrix containing (1) \code{y_grid} (grid point), (2) \code{bw} (bandwidth) and (3) \code{nh} (joint window count)}
#' \item{opt}{A list containing options passed to the function.}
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
#' @seealso Supported methods: \code{\link{coef.lpbwcde}},
#' \code{\link{print.lpbwcde}}, \code{\link{summary.lpbwcde}}.
#'
#' @examples
#' # Generate a random sample
#' set.seed(42)
#' x_data <- rnorm(2000)
#' y_data <- rnorm(2000, mean = x_data)
#' x <- 0
#'
#' # Construct bandwidth
#' bw1 <- lpbwcde(y_data = y_data, x_data = x_data, x = x, bw_type = "mse-rot")
#' summary(bw1)
#'
#' # Display bandwidths for a subset of y_grid points
#' summary(bw1, y_grid = bw1$BW[2:5, "y_grid"])
#'
#' @references
#' \insertRef{bernoulli}{lpcde}
#'
#' @export
#'
lpbwcde <- function(y_data, x_data, x = NULL, y_grid = NULL, p = NULL, q = NULL, grid_spacing = "", ng = NULL,
                    mu = NULL, nu = NULL, kernel_type = c("epanechnikov", "triangular", "uniform"),
                    bw_type = c("imse-rot", "mse-rot"), regularize = NULL) {
  inputs <- .sample_inputs(x_data, y_data, x, y_grid, ng, grid_spacing, p, q, mu, nu, kernel_type)
  if (is.null(regularize)) regularize <- TRUE
  bw_type <- match.arg(tolower(bw_type[1]), c("imse-rot", "mse-rot"))
  bw <- do.call(.select_bw, c(inputs, list(bw_type = bw_type, regularize = .flag(regularize))))
  grid <- inputs$y_grid
  nh <- .counts(inputs$x_data, inputs$y_data, inputs$x, grid, bw)
  BW <- cbind(y_grid = grid, bw = bw, nh = nh)
  rownames(BW) <- seq_along(grid)
  opt <- c(inputs[c("x", "p", "q", "mu", "nu", "kernel_type")],
           list(n = length(inputs$y_data), ng = length(grid), bw_type = bw_type,
                data_min = min(inputs$y_data), data_max = max(inputs$y_data),
                grid_min = min(grid), grid_max = max(grid)))
  structure(list(BW = BW, opt = opt), class = "lpbwcde")
}
