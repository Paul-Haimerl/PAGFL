#' Grouped Panel Data Model
#'
#' @description Estimate a panel data model subject to an observed group structure. Slope parameters are homogeneous within groups but heterogeneous across groups.
#' This function supports both static and dynamic panel data models, with or without endogenous regressors.
#'
#' @param formula A formula specifying the model to estimate.
#' @param data A \code{data.frame} or \code{matrix} containing panel data. Without \code{index}, the panel must be balanced and ordered in long format \eqn{\bold{Y}=(Y_1^\prime, \dots, Y_N^\prime)^\prime}, \eqn{Y_i = (Y_{i1}, \dots, Y_{iT})^\prime} with \eqn{Y_{it} = (y_{it}, x_{it}^\prime)^\prime}. Otherwise, \code{data} must contain variables identifying the cross-sectional unit \eqn{i} and time period \eqn{t} of each observation.
#' @param groups A numerical or character vector of length \eqn{N} that indicates the group membership of each cross-sectional unit \eqn{i}.
#' @param index A character vector naming the cross-sectional unit \eqn{i} and time period \eqn{t} variables, in that order. Data are sorted by these variables; a character time index may cause errors. For a balanced panel already ordered in long format, \code{index} may be omitted if \code{n_periods} is supplied.
#' @param n_periods The number of observed time periods \eqn{T}. May be omitted when \code{index} is supplied. Default is \code{NULL}.
#' @param method The estimation method. Options are
#' \describe{
#' \item{\code{"PLS"}}{Penalised least squares (\emph{PLS}), recommended for (weakly) exogenous regressors (Mehrabani, 2023, sec. 2.2).}
#' \item{\code{"PGMM"}}{Penalised generalised method of moments (\emph{PGMM}), used with endogenous regressors. A matrix \eqn{\bold{Z}} of exogenous instruments must be supplied (Mehrabani, 2023, sec. 2.3).}
#' } Default is \code{"PLS"}.
#' @param Z A \eqn{NT \times q} \code{matrix} or \code{data.frame} of exogenous instruments, where \eqn{q \geq p}, \eqn{\bold{Z}=(z_1^\prime, \dots, z_N^\prime)^\prime}, \eqn{z_i = (z_{i1}, \dots, z_{iT})^\prime} and \eqn{z_{it}} is a \eqn{q \times 1} vector. \code{Z} is only required when \code{method = "PGMM"} is selected. When using \code{"PLS"}, the argument can be left empty or it is disregarded. Default is \code{NULL}.
#' @param global_coef A character vector containing the variable names of explanatory variables whose coefficient is common to all cross-sectional units instead of group-specific (see Details). Requires \code{method = "PLS"}. Default is \code{NULL}.
#' @param ind_coef A character vector containing the variable names of explanatory variables whose coefficient is specific to each cross-sectional unit instead of group-specific (see Details). Requires \code{method = "PLS"}. Default is \code{NULL}.
#' @param bias_correc Logical. If \code{TRUE}, applies the split-panel jackknife bias correction of Dhaene and Jochmans (2015) to the slope parameters. Recommended for dynamic panels. When \code{global_coef} is supplied, group-specific and global coefficients are corrected jointly. The correction is skipped with a warning if the global coefficients are not identified on one half of the panel. Default is \code{FALSE}.
#' @param rho A tuning parameter balancing the fitness and penalty terms in the IC. If left unspecified, the heuristic \eqn{\rho = 0.07 \frac{\log(NT)}{\sqrt{NT}}} of Mehrabani (2023, sec. 6) is used. We recommend the default.
#' @param verbose Logical. If \code{TRUE}, messages are shown. Default is \code{TRUE}.
#' @param parallel Logical. If \code{TRUE}, certain operations are parallelised across multiple cores. The number of workers defaults to all logical cores and can be set via \code{RcppParallel::setThreadOptions()} or the \code{RCPP_PARALLEL_NUM_THREADS} environment variable. Default is \code{TRUE}.
#' @param ... Additional arguments.
#'
#' @details
#' Consider the grouped panel data model
#' \deqn{y_{it} = \gamma_i^0 + \bold{\beta}^{0 \prime}_{i} \bold{x}_{it} + \epsilon_{it}, \quad i = 1, \dots, N, \; t = 1, \dots, T,}
#' where \eqn{y_{it}} is the scalar dependent variable, \eqn{\gamma_i^0} is an individual fixed effect, \eqn{\bold{x}_{it}} is a \eqn{p \times 1} vector of (weakly) exogenous explanatory variables, and \eqn{\epsilon_{it}} denotes a zero-mean error.
#' The coefficient vector \eqn{\bold{\beta}_i^0} follows the observed group pattern
#' \deqn{\bold{\beta}_i^0 = \sum_{k = 1}^K \bold{\alpha}_k^0 \bold{1} \{i \in G_k \},}
#' with \eqn{\cup_{k = 1}^K G_k = \{1, \dots, N\}}, \eqn{G_k \cap G_j = \emptyset}, and \eqn{\| \bold{\alpha}_k^0 - \bold{\alpha}_j^0 \| \neq 0} for any \eqn{k \neq j}, \eqn{k,j = 1, \dots, K}. The group structure \eqn{G_1, \dots, G_K} is determined by the argument \code{groups}.
#'
#' Using \emph{PLS}, the group-specific coefficients of group \eqn{k, \, k = 1, \dots, K} are obtained by \emph{OLS}
#' \deqn{\hat{\bold{\alpha}}_k = \left( \sum_{i \in G_k} \sum_{t = 1}^T \tilde{\bold{x}}_{it} \tilde{\bold{x}}_{it}^\prime \right)^{-1} \sum_{i \in G_k} \sum_{t = 1}^T \tilde{\bold{x}}_{it} \tilde{y}_{it},}
#' The within transformation \eqn{\tilde{a}_{it} = a_{it} - T^{-1} \sum_{t=1}^T a_{it}}, \eqn{a = \{y, \bold{x}\}}, removes the individual fixed effects \eqn{\gamma_i^0}.
#'
#' In case of \emph{PGMM}, the slope coefficients are derived as
#' \deqn{
#' \hat{\alpha}_k = \left( \left[ \sum_{i \in G_k} T^{-1} \sum_{t = 1}^T \bold{z}_{it} \Delta \bold{x}_{it} \right]^\prime \bold{W}_k \left[ \sum_{i \in G_k} T^{-1} \sum_{t = 1}^T \bold{z}_{it} \Delta \bold{x}_{it} \right] \right)^{-1}
#' }
#' \deqn{
#' \quad \quad \left[ \sum_{i \in G_k} T^{-1} \sum_{t = 1}^T \bold{z}_{it} \Delta \bold{x}_{it} \right]^\prime \bold{W}_k \left[ \sum_{i \in G_k} T^{-1} \sum_{t = 1}^T \bold{z}_{it} \Delta y_{it} \right],
#' }
#' where \eqn{\bold{W}_k} is a \eqn{q \times q} symmetric positive-definite weight matrix and \eqn{\Delta} denotes the first-difference operator \eqn{\Delta \bold{x}_{it} = \bold{x}_{it} - \bold{x}_{it-1}} (first-difference transformation).
#'
#' Variables named in \code{global_coef} obtain a coefficient \eqn{\bold{\theta}^0} that is common to all cross-sectional units instead of a group-specific one, and variables named in \code{ind_coef} obtain a coefficient \eqn{\bold{\psi}_i^0} specific to each unit, so that
#' \deqn{y_{it} = \gamma_i^0 + \bold{\alpha}^{0 \prime}_{g_i} \bold{x}_{it} + \bold{\theta}^{0 \prime} \bold{w}_{it} + \bold{\psi}^{0 \prime}_{i} \bold{r}_{it} + \epsilon_{it},}
#' where \eqn{\bold{w}_{it}} collects the global and \eqn{\bold{r}_{it}} the individual regressors. Both blocks carry no fusion penalty and are concentrated out of the criterion. The individual block is block-diagonal across units and is concentrated out first, so the two may be combined. At least one regressor must retain a group-specific coefficient.
#'
#' Each \eqn{\bold{\psi}_i^0} is identified from unit \eqn{i}'s observations, so unit \eqn{i} needs more than \eqn{p + q} observed periods, and consistency requires \eqn{T \to \infty}. The individual block adds \eqn{N q} incidental parameters; the classification results in the references are derived without such a block. A regressor that is time-invariant within a unit is collinear with that unit's fixed effect and results in an error.
#'
#' @examples
#' # Simulate a panel with a group structure
#' set.seed(1)
#' sim <- sim_DGP(N = 20, n_periods = 80, p = 2, n_groups = 3)
#' y <- sim$y
#' X <- sim$X
#' groups <- sim$groups
#' df <- cbind(y = c(y), X)
#'
#' # Estimate the grouped panel data model
#' estim <- grouped_plm(y ~ ., data = df, groups = groups, n_periods = 80, method = "PLS")
#' summary(estim)
#'
#' # Let's pass a panel data set with explicit cross-sectional and time indicators
#' i_index <- rep(1:20, each = 80)
#' t_index <- rep(1:80, 20)
#' df <- data.frame(y = c(y), X, i_index = i_index, t_index = t_index)
#' estim <- grouped_plm(
#'   y ~ .,
#'   data = df, index = c("i_index", "t_index"), groups = groups, method = "PLS"
#' )
#' summary(estim)
#' @references
#' Dhaene, G., & Jochmans, K. (2015). Split-panel jackknife estimation of fixed-effect models. *The Review of Economic Studies*, 82(3), 991-1030. \doi{10.1093/restud/rdv007}.
#'
#' Mehrabani, A. (2023). Estimation and identification of latent group structures in panel data. *Journal of Econometrics*, 235(2), 1464-1482. \doi{10.1016/j.jeconom.2022.12.002}.
#'
#' @author Paul Haimerl
#'
#' @seealso \code{\link{pagfl}} for jointly estimating the latent group structure and group-specific coefficients, \code{\link{grouped_tv_plm}} for the time-varying extension, and \code{\link{sim_DGP}} for simulating a suitable panel data set.
#'
#' @return An object of class \code{gplm} holding
#' \item{\code{model}}{a \code{data.frame} containing the dependent and explanatory variables as well as cross-sectional and time indices,}
#' \item{\code{coefficients}}{a \eqn{K \times p} matrix of the group-specific parameter estimates,}
#' \item{\code{coefficients_global}}{a \eqn{1 \times q} matrix of the coefficients common to all cross-sectional units, for the \eqn{q} regressors named in \code{global_coef}. Only present if \code{global_coef} is supplied,}
#' \item{\code{coefficients_ind}}{an \eqn{N \times q} matrix of the coefficients specific to each cross-sectional unit, for the \eqn{q} regressors named in \code{ind_coef}. Only present if \code{ind_coef} is supplied,}
#' \item{\code{groups}}{a \code{list} containing (i) the total number of groups \eqn{K} and (ii) a vector of group memberships \eqn{(g_1, \dots, g_N)}, where \eqn{g_i = k} if \eqn{i} is assigned to group \eqn{k},}
#' \item{\code{residuals}}{a vector of residuals of the demeaned model,}
#' \item{\code{fitted}}{a vector of fitted values of the demeaned model,}
#' \item{\code{args}}{a \code{list} of additional arguments,}
#' \item{\code{IC}}{a \code{list} containing (i) the value of the IC and (ii) the \emph{MSE},}
#' \item{\code{call}}{the function call.}
#'
#' A \code{gplm} object has \code{print}, \code{summary}, \code{fitted}, \code{residuals}, \code{formula}, \code{df.residual}, and \code{coef} S3 methods.
#' @export
grouped_plm <- function(formula, data, groups, index = NULL, n_periods = NULL, method = "PLS", Z = NULL, global_coef = NULL, ind_coef = NULL, bias_correc = FALSE,
                        rho = .07 * log(N * n_periods) / sqrt(N * n_periods), verbose = TRUE, parallel = TRUE, ...) {
  #------------------------------#
  #### Preliminaries          ####
  #------------------------------#

  # In case of penalized Least Squares, specify an empty instrument matrix Z
  if (method == "PGMM") {
    if (is.null(Z)) stop("PGMM requires a matrix of exogenous instruments `Z`\n")
  }
  if (method == "PLS") {
    Z <- matrix()
  } else {
    Z <- as.matrix(Z)
  }

  formula <- stats::as.formula(formula)
  method <- match.arg(method, c("PLS", "PGMM"))
  prelim_checks(formula, data, Z, index, n_periods, method, global_coef = global_coef, ind_coef = ind_coef, verbose = verbose)
  # Construct a vector of the dependent variable and a regressor matrix
  # If present, remove the intercept
  data <- as.data.frame(data)
  if (any(all.vars(formula[[3]]) == ".")) {
    data <- stats::na.omit(data)
  } else {
    data <- data[stats::complete.cases(data[, c(index, all.vars(formula))]), ]
  }
  if (!is.null(index)) data <- data[order(data[, index[1]], data[, index[2]]), ]
  if (all(all.vars(formula[[3]]) != ".")) {
    # If present, remove the intercept
    formula <- stats::update(formula, . ~ . - 1)
    X <- stats::model.matrix(formula, data)
    regressor_names <- colnames(X)
  } else {
    # Remove the index variables if present
    if (is.null(index)) {
      data_temp <- data
    } else {
      data_temp <- data[, !(colnames(data) %in% index)]
    }
    X <- stats::model.matrix(formula, data_temp)
    regressor_names <- colnames(X)
    # If present, remove the intercept
    intercept_index <- apply(X, 2, stats::sd) != 0
    # drop = FALSE: a single surviving regressor would collapse to a vector and lose
    # its column name, which the role split below indexes by
    X <- X[, intercept_index, drop = FALSE]
    regressor_names <- regressor_names[intercept_index]
    rm(data_temp, intercept_index)
  }
  X <- as.matrix(X)
  y <- as.matrix(data[[all.vars(formula[[2]])]])
  # Build the final data set
  model_data <- as.data.frame(cbind(c(y), X))
  colnames(model_data)[1] <- all.vars(formula[[2]])

  # Extract or produce index variables
  if (!is.null(index)) {
    i_index_labs <- data[, index[1]]
    i_index <- as.integer(factor(i_index_labs))
    t_index_labs <- data[, index[2]]
    t_index <- as.integer(factor(t_index_labs))
    n_periods <- length(unique(t_index))
    N <- length(unique(i_index))
    model_data <- cbind(model_data, data[, index[1]], data[, index[2]])
    colnames(model_data)[(ncol(model_data) - 1):ncol(model_data)] <- index
  } else {
    N <- NROW(y) / n_periods
    if (round(N) != N) stop("Either `n_periods` is incorrect or an unbalanced panel data set is passed without supplying `index`\n")
    t_index <- t_index_labs <- rep(1:n_periods, N)
    i_index <- i_index_labs <- rep(1:N, each = n_periods)
    model_data$i_index <- i_index
    model_data$t_index <- t_index
    index <- c("i_index", "t_index")
  }
  coef_rownames <- as.character(unique(t_index_labs)[order(unique(t_index))])
  # Split the regressors into the three roles implied by `global_coef` and `ind_coef`.
  # Every coefficient is time-constant here, so `const_coef` has no analogue: a name either
  # keeps a group-specific coefficient, gets one common to all cross-sectional units, or
  # gets one specific to each of them
  bad <- setdiff(c(global_coef, ind_coef), regressor_names)
  if (length(bad) > 0) {
    stop(paste(bad, collapse = ", "), " not part of the formula\n")
  }
  g_only <- intersect(regressor_names, global_coef) # keeps the formula's column order
  i_only <- intersect(regressor_names, ind_coef)
  grouped <- setdiff(regressor_names, union(global_coef, ind_coef))
  regressor_names <- grouped
  # Empty blocks keep the matrix() sentinel the backend expects
  X_global <- if (length(g_only) > 0) as.matrix(X[, g_only, drop = FALSE]) else matrix()
  X_ind <- if (length(i_only) > 0) as.matrix(X[, i_only, drop = FALSE]) else matrix()
  X <- as.matrix(X[, grouped, drop = FALSE])
  p_global <- length(g_only)
  p_ind <- length(i_only)
  p <- ncol(X)

  if (length(groups) != N) stop("`groups` must have the length N")
  # An NA label reaches the backend as an NA index and segfaults the session
  if (anyNA(groups)) stop("`groups` must not contain NA\n")
  second_checks(y = y, X = X, method = method, Z = Z, p = p, verbose = verbose, X_global = X_global, global_coef = g_only, X_ind = X_ind, ind_coef = i_only, dyn = FALSE, rho = rho)

  # Get the group structure
  n_groups <- length(unique(groups))
  groups_index <- as.integer(factor(groups))

  #------------------------------#
  #### Estimate               ####
  #------------------------------#

  # Run the algorithm
  out <- pagfl_oracle_routine(
    y = y, X = X, X_global = X_global, X_ind = X_ind, groups = groups_index, method = method, Z = Z,
    p_global = p_global, p_ind = p_ind, ind_names = as.character(i_only), i_labels = as.character(unique(i_index_labs)),
    bias_correc = bias_correc, i_index = i_index,
    t_index = t_index, N = N, rho = rho, parallel = parallel, verbose = verbose
  )
  # Estimate fixed effects
  fe_vec <- getFE(y = y, i_index = i_index, N = N, method = method)

  #------------------------------#
  #### Output                 ####
  #------------------------------#

  # Add FE to the estimated values
  fitted <- c(out$IC$fitted + fe_vec)
  # Attach names to the output
  names(groups) <- unique(i_index_labs)
  rownames(out$alpha_hat) <- paste("Group", 1:n_groups)
  colnames(out$alpha_hat) <- regressor_names
  # List with additional arguments
  # `bias_correc` records what was APPLIED, not what was asked for -- see pagfl()
  args <- list(
    formula = formula, labs = list(i = i_index_labs, t = t_index_labs, index = index), method = method, bias_correc = isTRUE(out$spj_applied), rho = rho
  )
  # Output
  coefficients_global <- global_coef_mat(out$theta_hat, g_only)
  coefficients_ind <- ind_coef_mat(out$psi_hat, i_only, as.character(unique(i_index_labs)))
  out <- list(
    model = as.data.frame(model_data), coefficients = out$alpha_hat, groups = list(n_groups = n_groups, groups = groups), residuals = c(out$IC$resid), fitted = fitted,
    args = args, IC = list(IC = out$IC$IC, msr = out$IC$msr), call = match.call()
  )
  # Inserted next to `coefficients`, and only when actually used, so `global_coef = NULL`
  # leaves the object exactly as it was
  if (!is.null(coefficients_global)) {
    out <- append(out, list(coefficients_global = coefficients_global), after = 2L)
  }
  if (!is.null(coefficients_ind)) {
    out <- append(out, list(coefficients_ind = coefficients_ind), after = if (is.null(coefficients_global)) 2L else 3L)
  }
  class(out) <- "gplm"
  return(out)
}
