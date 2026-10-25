#' Simulate a Panel With a Group Structure in the Slope Coefficients
#'
#' @description Simulate a static or dynamic panel with group-specific slope coefficients, exogenous or endogenous regressors, and optional \eqn{AR(1)} or \eqn{GARCH(1,1)} innovations.
#'
#' @param N The number of cross-sectional units. Default is 50.
#' @param n_periods The number of simulated time periods \eqn{T}. Default is 40.
#' @param p The number of explanatory variables. Default is 2.
#' @param n_groups The number of groups \eqn{K}. Default is 3.
#' @param group_proportions A numeric vector of length \code{n_groups} indicating the size of each group as a fraction of \eqn{N}. If \code{NULL}, group sizes are as close to \eqn{N / K} as possible. Default is \code{NULL}.
#' @param error_spec Error specification. Options are
#' \describe{
#' \item{\code{"iid"}}{for \eqn{iid} errors.}
#' \item{\code{"AR"}}{for an \eqn{AR(1)} error process with an autoregressive coefficient of 0.5.}
#' \item{\code{"GARCH"}}{for a \eqn{GARCH(1,1)} error process with a 0.05 constant, a 0.05 ARCH, and a 0.9 GARCH coefficient.}
#' }
#' Default is \code{"iid"}.
#' @param dynamic Logical. If \code{TRUE}, the panel includes one stationary autoregressive lag of \eqn{y_{it}} as an explanatory variable (see Details for the \eqn{AR} coefficient). Default is \code{FALSE}.
#' @param dyn_panel `r lifecycle::badge("deprecated")` Use \code{dynamic} instead.
#' @param q The number of exogenous instruments when a panel with endogenous regressors is to be simulated. If a panel data set with exogenous regressors is to be generated, pass \code{NULL}. Default is \code{NULL}.
#' @param alpha_0 A \eqn{K \times p} matrix of group-specific coefficients. If \code{dynamic = TRUE}, the first column represents the stationary \eqn{AR} coefficient. If \code{NULL}, the coefficients are drawn randomly (see Details). Default is \code{NULL}.
#'
#' @details
#' The scalar dependent variable \eqn{y_{it}} is generated according to the panel data model
#' \deqn{y_{it} = \gamma_i + \bold{\beta}_i^\prime \bold{x}_{it} + u_{it}, \quad i = 1, \dots, N, \quad t = 1, \dots, T.}
#' \eqn{\gamma_i} represents an individual fixed effect and \eqn{\bold{x}_{it}} a \eqn{p \times 1} vector of regressors.
#' The individual slope coefficient vectors \eqn{\bold{\beta}_i} follow the group structure
#' \deqn{\bold{\beta}_i = \sum_{k = 1}^K \bold{\alpha}_k \bold{1} \{i \in G_k\},}
#' with \eqn{\cup_{k = 1}^K G_k = \{1, \dots, N\}}, \eqn{G_k \cap G_j = \emptyset}, and \eqn{\| \bold{\alpha}_k - \bold{\alpha}_j \| \neq 0} for any \eqn{k \neq j}, \eqn{k,j = 1, \dots, K}. The total number of groups \eqn{K} is determined by \code{n_groups}.
#'
#' If a panel data set with exogenous regressors is generated (set \code{q = NULL}), the explanatory variables are simulated according to
#' \deqn{x_{it,j} = 0.2 \gamma_i + e_{it,j}, \quad \gamma_i,e_{it,j} \sim i.i.d. N(0, 1), \quad j = 1, \dots, p,}
#' where \eqn{e_{it,j}} denotes a series of innovations. \eqn{\gamma_i} and \eqn{e_i} are independent of each other.
#'
#' If \code{alpha_0 = NULL}, the group-level slope parameters \eqn{\bold{\alpha}_{k}} are drawn from \eqn{\sim Unif[-2, 2]}.
#'
#' If \code{dynamic = TRUE}, \eqn{x_{it,j} = e_{it,j}}. When \code{alpha_0 = NULL}, the \eqn{AR} coefficients \eqn{\rho_i} are drawn uniformly from \eqn{(-0.99, 0.99)}. The outcome follows
#' \deqn{y_{it} = \rho_i y_{i,t-1} + \sum_j \beta_{ij} x_{it,j} + (1 - \rho_i)\gamma_i + u_{it}.}
#' The first lag is \eqn{y_{i0} = \sum_j \beta_{ij}x_{i0,j} + \gamma_i + u_{i0}}. The pre-period \eqn{x_{i0,j}} and \eqn{u_{i0}} are independent standard normal draws for all \code{q} and \code{error_spec} values. \eqn{\gamma_i} corresponds to \eqn{\eta_i} in Mehrabani (2023).
#' We refer to Mehrabani (2023, sec. 6) for details.
#'
#' When specifying an endogenous panel (set \code{q} to \eqn{q \geq p}), the \eqn{e_{it,j}} correlate with the cross-sectional innovations \eqn{u_{it}} by a magnitude of 0.5 to produce endogenous regressors (\eqn{\text{E}(u | \bold{X} ) \neq 0}). However, the endogenous regressors can be accounted for by exploiting the \eqn{q} instruments in \eqn{\bold{Z}}, for which \eqn{\text{E}(u| \bold{Z}) = 0} holds.
#' The instruments and the first-stage coefficients are generated in the same fashion as \eqn{\bold{X}} and \eqn{\bold{\alpha}} when \code{q = NULL}.
#'
#' The function nests, among others, the DGPs employed in the simulation study of Mehrabani (2023, sec. 6).
#'
#' @examples
#' # Simulate DGP 1 from Mehrabani (2023, sec. 6)
#' set.seed(1)
#' alpha_0_DGP1 <- matrix(c(0.4, 1, 1.6, 1.6, 1, 0.4), ncol = 2)
#' DGP1 <- sim_DGP(
#'   N = 50, n_periods = 20, p = 2, n_groups = 3,
#'   group_proportions = c(.4, .3, .3), alpha_0 = alpha_0_DGP1
#' )
#' @references
#' Mehrabani, A. (2023). Estimation and identification of latent group structures in panel data. *Journal of Econometrics*, 235(2), 1464-1482. \doi{10.1016/j.jeconom.2022.12.002}.
#'
#' @author Paul Haimerl
#'
#' @seealso \code{\link{sim_tv_DGP}} for simulating a time-varying panel data set, \code{\link{pagfl}} for jointly estimating the latent group structure and group-specific coefficients, and \code{\link{grouped_plm}} for estimation given an observed group structure.
#'
#' @return A list holding
#' \item{\code{alpha}}{the \eqn{K \times p} matrix of group-specific slope parameters. If \code{dynamic = TRUE}, the first column holds the \eqn{AR} coefficient.}
#' \item{\code{groups}}{a vector indicating the group memberships \eqn{(g_1, \dots, g_N)}, where \eqn{g_i = k} if \eqn{i \in} group \eqn{k}.}
#' \item{\code{y}}{a \eqn{NT \times 1} vector of the dependent variable, with \eqn{\bold{y}=( \bold{y}_1, \dots, \bold{y}_N)^\prime}, \eqn{\bold{y}_i = (y_{i1}, \dots, y_{iT})^\prime} and the scalar \eqn{y_{it}}.}
#' \item{\code{X}}{a \eqn{NT \times p} matrix of explanatory variables, with \eqn{\bold{X}=(\bold{X}_1^\prime, \dots, \bold{X}_N^\prime)^\prime}, \eqn{\bold{X}_i = (\bold{x}_{i1}, \dots, \bold{x}_{iT})^\prime} and the \eqn{p \times 1} vector \eqn{\bold{x}_{it}}.}
#' \item{\code{Z}}{a \eqn{NT \times q} matrix of instruments, where \eqn{q \geq p}, \eqn{\bold{Z}=(\bold{Z}_1^\prime, \dots, \bold{Z}_N^\prime)^\prime}, \eqn{\bold{Z}_i = (\bold{z}_{i1}, \dots, \bold{z}_{iT})^\prime} and \eqn{\bold{z}_{it}} is a \eqn{q \times 1} vector. If a panel with exogenous regressors is generated (\code{q = NULL}), \eqn{\bold{Z}} equals \code{NULL}.}
#' \item{\code{data}}{a \eqn{NT \times (p + 1)} data.frame of the outcome and \eqn{p} explanatory variables.}
#' @export
sim_DGP <- function(N = 50, n_periods = 40, p = 2, n_groups = 3, group_proportions = NULL, error_spec = "iid", dynamic = FALSE, dyn_panel = lifecycle::deprecated(), q = NULL, alpha_0 = NULL) {
  #------------------------------#
  #### Checks                 ####
  #------------------------------#

  if (lifecycle::is_present(dyn_panel)) {
    lifecycle::deprecate_warn("1.1.0", "sim_DGP(dyn_panel)", "sim_DGP(dynamic)", always = TRUE)
    dynamic <- dyn_panel
  }

  error_spec <- match.arg(error_spec, c("AR", "GARCH", "iid"))
  simChecks(
    dyn = FALSE, N = N, n_groups = n_groups, group_proportions = group_proportions, error_spec = error_spec,
    alpha_0 = alpha_0, dyn_panel = dynamic, q = q, p = p, dynamic = dynamic
  )

  #------------------------------#
  #### Generate parameters    ####
  #------------------------------#

  if (dynamic) p <- p - 1
  # Separate the AR coefficient from the slope parameters of exogenous explanatory variables
  if (is.null(alpha_0)) {
    alpha <- matrix(stats::runif(p * n_groups, -2, 2), ncol = p)
    if (dynamic) {
      alpha_ar <- stats::runif(n_groups, -.99, .99)
      alpha_0 <- cbind(alpha_ar, alpha)
    } else {
      alpha_0 <- alpha
      alpha_ar <- NULL
    }
  } else {
    if (dynamic) {
      alpha_ar <- as.matrix(alpha_0[, 1])
      alpha <- alpha_0[, -1, drop = FALSE]
    } else {
      alpha_ar <- NULL
      alpha <- alpha_0
    }
  }
  colnames(alpha_0) <- paste0("alpha_", 1:ncol(alpha_0))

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
  # Bring the vector into a stacked format (all p explanatory variables for i=1, p for i=2, ...)
  beta_vec <- as.matrix(c(t(alpha[groups, ])))

  #------------------------------#
  #### Construct X and y      ####
  #------------------------------#

  # Draw the cross-sectional errors
  u <- stats::rnorm(N * n_periods)
  # Draw the FE
  gamma <- rep(stats::rnorm(N), each = n_periods)
  # In case of an endogenous panel, correlate the errors with the regressor
  if (!is.null(q)) {
    corr_mat <- diag(p + 1)
    corr_mat[1, ][corr_mat[1, ] == 0] <- .5
    corr_mat[, 1][corr_mat[, 1] == 0] <- .5
    eps <- matrix(stats::rnorm(N * n_periods * p), ncol = p)
    U <- cbind(u, eps) %*% chol(corr_mat)
    u <- U[, 1]
    eps <- U[, -1]
  } else {
    eps <- NULL
  }
  # Generate the regressors
  XList <- simX(N = N, n_periods = n_periods, p = p, dyn_panel = dynamic, eps = eps, q = q)
  X <- XList$X
  Z <- XList$Z
  # Bring into a block-matrix format to make later computations easier
  X_tilde <- buildDiagX_block_dense(X = X, N = N, i_index = rep(1:N, each = n_periods), groups = 1:N)
  # Build a more elaborate error process
  if (error_spec != "iid") {
    uList <- split(u, rep(1:((N * n_periods) %/% n_periods), each = n_periods, length.out = N * n_periods))
    if (error_spec == "AR") {
      u <- simAR(errorList = uList)
    } else if (error_spec == "GARCH") {
      u <- simGARCH(errorList = uList)
    }
  }
  # Construct the observation
  if (dynamic) {
    beta_ar_vec <- c(alpha_ar[groups])
    y <- X_tilde %*% beta_vec + u + (1 - rep(beta_ar_vec, each = n_periods)) * gamma
    x0 <- matrix(stats::rnorm(N * p), ncol = p)
    u0 <- stats::rnorm(N)
    y0 <- rowSums(x0 * alpha[groups, , drop = FALSE]) +
      gamma[seq.int(1, by = n_periods, length.out = N)] + u0
    ARPanel <- generateARpanel(y = y, N = N, beta = beta_ar_vec, initial = y0)
    y <- ARPanel[, "y"]
    names(y) <- NULL
    X <- cbind(ARPanel[, "X"], X)
    rownames(X) <- NULL
  } else {
    y <- X_tilde %*% beta_vec + u + gamma
  }
  data <- data.frame(y = c(y), X)
  return(list(alpha = alpha_0, groups = groups, y = y, X = X, Z = Z, data = data))
}

simGARCH <- function(errorList) {
  n_periods <- length(errorList[[1]])
  # Construct a GARCH(1,1) process with coefficients as in Mehrabani (2023, sec. 6)
  errorGARCHList <- lapply(errorList, function(eps) {
    u <- c(eps[1], rep(NA, n_periods - 1))
    h <- rep(0, n_periods)
    for (i in 2:n_periods) {
      h[i] <- .05 + .05 * u[i - 1]^2 + .9 * h[i - 1]
      u[i] <- sqrt(h[i]) * eps[i]
    }
    return(u)
  })
  u <- c(do.call(rbind, errorGARCHList))
  return(u)
}

simAR <- function(errorList) {
  errorARList <- lapply(errorList, function(x) {
    # Create an AR(1) process with coefficients as in Mehrabani (2023, sec. 6)
    stats::filter(c(0, x), filter = .5, method = "recursive")[-1]
  })
  u <- c(t(do.call(rbind, errorARList)))
  return(u)
}

simX <- function(N, n_periods, p, dyn_panel, eps, q) {
  # Draw individual FE
  eta <- rep(stats::rnorm(N), each = n_periods)
  # Construct the predictor variables
  if (is.null(eps)) {
    # Draw the exogenous regressors
    X <- matrix(stats::rnorm(N * n_periods * p), ncol = p)
    Z <- NULL
  } else {
    # Draw the instruments and loadings
    Z <- matrix(stats::rnorm(N * n_periods * q), ncol = q)
    gamma <- matrix(stats::runif(q * p, -2, 2), ncol = p)
    # Construct the regressor
    X <- Z %*% gamma + eps
  }
  if (!dyn_panel) {
    X <- .2 * eta + X
  }
  return(list(X = X, Z = Z))
}

generateARpanel <- function(y, N, beta, initial) {
  n_periods <- length(y) / N
  # Create a list with one entry per individual
  yList <- split(c(y), rep(seq_len(N), each = n_periods))
  # Add the individual AR terms to the panel
  yARList <- Map(function(ar, yy, y0) {
    c(stats::filter(c(y0, yy), filter = ar, method = "recursive"))[-1]
  }, beta, yList, initial)
  # Create a regressor vector
  xARVec <- unlist(Map(function(y0, yy) c(y0, yy[-length(yy)]), initial, yARList), use.names = FALSE)
  out <- cbind(X = xARVec, y = unlist(yARList, use.names = FALSE))
  return(out)
}
