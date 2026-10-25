#' Simulate a Time-varying Panel With a Group Structure in the Slope Coefficients
#'
#' @description Simulate a time-varying panel with group-specific slope coefficients and optional \eqn{AR(1)} innovations.
#'
#' @param N The number of cross-sectional units. Default is 50.
#' @param n_periods The number of simulated time periods \eqn{T}. Default is 40.
#' @param intercept Logical. If \code{TRUE}, a time-varying intercept is generated. Default is \code{TRUE}.
#' @param p The total number of coefficient functions, including the optional intercept and lagged outcome. When both options are enabled, use \eqn{p \geq 3} (see Details). Default is 1.
#' @param n_groups The number of groups \eqn{K}. Default is 3.
#' @param d The polynomial degree used to construct the time-varying coefficients. Default is 3.
#' @param group_proportions A numeric vector of length \code{n_groups} indicating the size of each group as a fraction of \eqn{N}. If \code{NULL}, groups are as equal in size as possible. Default is \code{NULL}.
#' @param error_spec Error specification. Options are
#' \describe{
#' \item{\code{"iid"}}{for \eqn{iid} errors.}
#' \item{\code{"AR"}}{for an \eqn{AR(1)} error process with an autoregressive coefficient of 0.5.}
#' }
#' Default is \code{"iid"}.
#' @param dynamic Logical. If \code{TRUE}, the panel includes the lagged outcome as a regressor. Default is \code{FALSE}.
#' @param locations A \eqn{p \times K} matrix of location parameters of a logistic distribution function used to construct the time-varying coefficients. If left empty, the location parameters are drawn randomly. Default is \code{NULL}.
#' @param scales A \eqn{p \times K} matrix of scale parameters of a logistic distribution function used to construct the time-varying coefficients. If left empty, the scale parameters are drawn randomly. Default is \code{NULL}.
#' @param polynomial_coef A \eqn{p \times d \times K} array of coefficients for the polynomials used to construct the time-varying coefficients. If left empty, the polynomial coefficients are drawn randomly. Default is \code{NULL}.
#' @param sd_error Standard deviation of the error innovations. Default is 1.
#'
#' @details
#' With both \code{dynamic = TRUE} and \code{intercept = TRUE}, the current implementation requires \eqn{p \geq 3} to construct the lag and intercept columns correctly; smaller values do not give the stated model.
#'
#' Apart from the first observation of each unit when \code{dynamic = TRUE}, the scalar dependent variable \eqn{y_{it}} is generated according to the time-varying panel data model
#' \deqn{y_{it} = \gamma_i + \bold{\beta}^\prime_{i} (t/T) \bold{x}_{it} + u_{it}, \quad i = 1, \dots, N, \; t = 1, \dots, T,}
#' where \eqn{\gamma_i} is an individual fixed effect and \eqn{\bold{x}_{it}} is a \eqn{p \times 1} vector of explanatory variables.
#' The \eqn{p \times 1} coefficient vector \eqn{\bold{\beta}_i (t/T)} follows the group pattern
#' \deqn{\bold{\beta}_i \left( \frac{t}{T} \right) = \sum_{k = 1}^K \bold{\alpha}_k \left( \frac{t}{T} \right) \bold{1} \{i \in G_k \},}
#' with \eqn{\cup_{k = 1}^K G_k = \{1, \dots, N\}}, \eqn{G_k \cap G_j = \emptyset}, and \eqn{\sup_{v \in [0,1]} \| \bold{\alpha}_k(v) - \bold{\alpha}_j(v) \| \neq 0} for any \eqn{k \neq j}, \eqn{k,j = 1, \dots, K}. The total number of groups \eqn{K} is determined by \code{n_groups}.
#'
#' The individual fixed effects \eqn{\gamma_i} and non-constant, non-lagged predictors are drawn independently from \eqn{N(0,1)}. The optional intercept is one, and the lagged outcome is constructed from the simulated responses.
#'
#' With \code{error_spec = "iid"}, the errors \eqn{u_{it}} are independent normal draws with standard deviation \code{sd_error}. With \code{error_spec = "AR"}, they follow an \eqn{AR(1)} process with coefficient 0.5 and innovations of the same standard deviation.
#'
#' If \code{locations = NULL}, the location parameters are drawn from \eqn{\sim Unif[0.3, 0.9]}.
#' If \code{scales = NULL}, the scale parameters are drawn from \eqn{\sim Unif[0.01, 0.09]}.
#' If \code{polynomial_coef = NULL}, the polynomial coefficients are drawn from \eqn{Unif[-20, 20]} and shifted so that the coefficients of each polynomial sum to 1.
#' Before any dynamic rescaling, each coefficient function is \eqn{\alpha_{k,l}(t/T) = 3 F(t/T, location_{k,l}, scale_{k,l}) + \sum_{j=1}^d a_{j,k,l} (t/T)^j}, where \eqn{F} is the logistic distribution function. If \code{dynamic = TRUE}, the first coefficient function in each group is divided by its maximum absolute value plus \eqn{10^{-4}}.
#'
#' @examples
#' # Simulate a time-varying panel subject to a time trend and a group structure
#' set.seed(1)
#' sim <- sim_tv_DGP(N = 20, n_periods = 50, p = 1)
#' y <- sim$y
#' X <- sim$X
#'
#' @author Paul Haimerl
#'
#' @seealso \code{\link{sim_DGP}} for simulating a static panel data set, \code{\link{fuse_time}} for jointly estimating the latent group structure and group-specific time-varying coefficients, and \code{\link{grouped_tv_plm}} for estimation given an observed group structure.
#'
#' @return A list holding
#' \item{\code{alpha}}{a \eqn{T \times p \times K} array of group-specific time-varying parameters.}
#' \item{\code{beta}}{a \eqn{T \times p \times N} array of individual time-varying parameters.}
#' \item{\code{groups}}{a vector indicating the group memberships \eqn{(g_1, \dots, g_N)}, where \eqn{g_i = k} if \eqn{i \in} group \eqn{k}.}
#' \item{\code{y}}{a vector of \eqn{NT} outcomes, ordered by unit and then time.}
#' \item{\code{X}}{a matrix of explanatory variables, ordered by unit and then time.}
#' \item{\code{data}}{a data.frame containing the outcome and explanatory variables in the same order.}
#' @export
sim_tv_DGP <- function(N = 50, n_periods = 40, intercept = TRUE, p = 1, n_groups = 3, d = 3, dynamic = FALSE, group_proportions = NULL, error_spec = "iid", locations = NULL, scales = NULL, polynomial_coef = NULL, sd_error = 1) {
  #------------------------------#
  #### Checks                 ####
  #------------------------------#

  error_spec <- match.arg(error_spec, c("iid", "AR"))

  if (intercept) {
    p_star <- p
    p <- p - 1
  } else {
    p_star <- p
  }
  if (dynamic) {
    p <- p - 1
  }
  p <- max(p, 0)

  simChecks(
    dyn = TRUE, N = N, n_groups = n_groups, group_proportions = group_proportions, p = p_star, locations = locations,
    scales = scales, polynomial_coef = polynomial_coef, d = d, intercept = intercept, dynamic = dynamic
  )

  #------------------------------#
  #### Generate parameters    ####
  #------------------------------#

  # Draw the functional forms
  K <- n_groups
  if (is.null(locations)) locations <- matrix(stats::runif(p_star * K, .3, .9), ncol = K)
  if (is.null(scales)) scales <- matrix(stats::runif(p_star * K, .01, .09), ncol = K)
  if (is.null(polynomial_coef)) {
    polynomial_coef <- array(stats::runif(p_star * d * K, -20, 20), dim = c(p_star, d, K))
    polynomial_coef <- aperm(apply(polynomial_coef, c(1, 3), function(x) x - mean(x) + 1 / d), c(2, 1, 3))
  }
  alpha_array <- array(NA, dim = c(n_periods, p_star, n_groups))
  for (k in 1:n_groups) {
    trend_mat_star <- trend_fctn(coef_mat = cbind(locations[, k], scales[, k]), n_periods = n_periods)
    alpha_mat <- poly_fctn(coef_mat = polynomial_coef[, , k], n_periods = n_periods)
    alpha_array[, , k] <- alpha_mat + 3 * trend_mat_star
  }
  if (dynamic) {
    alpha_array[, 1, ] <- sweep(alpha_array[, 1, ], 2, apply(alpha_array[, 1, ], 2, function(x) max(abs(x)) + 1e-4), "/")
  }

  #------------------------------#
  #### Simulate the groupings ####
  #------------------------------#

  if (is.null(group_proportions)) {
    group_vec <- rep(1:n_groups, length.out = N)
  } else {
    group_vec <- rep(1:n_groups, round(group_proportions * N))
    if (length(group_vec) != N) group_vec <- rep(group_vec, length.out = N)
  }
  groups_raw <- sample(group_vec, N, replace = FALSE)
  groups <- match(groups_raw, unique(groups_raw))
  beta_array <- alpha_array[, , groups]
  if (is.matrix(beta_array)) beta_array <- array(c(beta_array), dim = c(nrow(beta_array), 1, ncol(beta_array)))
  beta_mat <- matrix(aperm(beta_array, c(1, 3, 2)), ncol = dim(beta_array)[2])

  #------------------------------#
  #### Construct X and y      ####
  #------------------------------#

  # Draw the cross-sectional errors
  u <- stats::rnorm(N * n_periods, sd = sd_error)
  if (error_spec == "AR") {
    uList <- split(u, rep(1:((N * n_periods) %/% n_periods), each = n_periods, length.out = N * n_periods))
    u <- simAR(errorList = uList)
  }
  # Draw the fixed-effects
  gamma <- stats::rnorm(N)
  # Generate the regressors
  if (intercept & p == 0) {
    X <- as.matrix(rep(1, N * n_periods))
  } else {
    X <- matrix(stats::rnorm(N * p * n_periods), ncol = p)
    if (intercept) {
      X <- cbind(rep(1, N * n_periods), X)
    }
  }

  # Construct the observations
  if (!dynamic) {
    y <- rowSums(X * beta_mat) + u + rep(gamma, each = n_periods)
  } else {
    y <- rep(0, n_periods * N)
    X_ar <- as.matrix(rep(0, n_periods * N))
    if (p == 0) {
      X <- X_ar
      if (intercept) X <- cbind(rep(1, N * n_periods), X)
    } else {
      X <- cbind(X_ar, X)
    }
    for (i in 1:N) {
      indx <- (i - 1) * n_periods + 1
      # Initialize the first observation
      y[indx] <- u[indx]
      if (p > 0) {
        y[indx] <- y[indx] + sum(beta_mat[indx, -1] * X[indx, -1])
      }
      # Iterate through the time series
      for (t in 1:(n_periods - 1)) {
        X[indx + t, 1] <- y[indx + t - 1]
        y[indx + t] <- sum(X[indx + t, ] * beta_mat[indx + t, ]) + gamma[i] + u[indx + t]
      }
    }
  }
  data <- data.frame(y = c(y), X)
  return(list(alpha = alpha_array, beta = beta_array, groups = groups, y = y, X = X, data = data))
}


# Logarithmic CDF as a time trend
trend_fctn <- function(coef_mat, n_periods) {
  trends <- apply(coef_mat, 1, function(coefs, n_periods) {
    1 / (1 + exp(-(((1:n_periods) / n_periods) - coefs[1]) / coefs[2]))
  }, n_periods = n_periods)
  return(trends)
}

# Polynomial coefficient functions
poly_fctn <- function(coef_mat, n_periods) {
  if (!is.matrix(coef_mat)) coef_mat <- t(coef_mat)
  d <- ncol(coef_mat)
  beta_mat <- apply(coef_mat, 1, function(coefs, n_periods, d) {
    beta <- rowSums(sapply(1:d, function(x, coefs, n_periods) {
      coefs[x] * ((1:n_periods) / n_periods)^x
    }, coefs, n_periods))
  }, n_periods = n_periods, d = d)
  return(beta_mat)
}
