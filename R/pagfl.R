#' Pairwise Adaptive Group Fused Lasso
#'
#' @description Estimate a panel data model with a latent group structure using the pairwise adaptive group fused Lasso (\emph{PAGFL}) of Mehrabani (2023). \emph{PAGFL} jointly identifies the group structure and group-specific slope parameters.
#' The function supports both static and dynamic panels, with or without endogenous regressors.
#'
#' @param formula A formula specifying the model to estimate.
#' @param data A \code{data.frame} or \code{matrix} containing panel data. Without \code{index}, the panel must be balanced and ordered in long format \eqn{\bold{Y}=(Y_1^\prime, \dots, Y_N^\prime)^\prime}, \eqn{Y_i = (Y_{i1}, \dots, Y_{iT})^\prime} with \eqn{Y_{it} = (y_{it}, \bold{x}_{it}^\prime)^\prime}. Otherwise, \code{data} must contain variables identifying the cross-sectional unit \eqn{i} and time period \eqn{t} of each observation.
#' @param index A character vector naming the cross-sectional unit \eqn{i} and time period \eqn{t} variables, in that order. Data are sorted by these variables; a character time index may cause errors. For a balanced panel already ordered in long format, \code{index} may be omitted if \code{n_periods} is supplied.
#' @param n_periods The number of observed time periods \eqn{T}. May be omitted when \code{index} is supplied. Default is \code{NULL}.
#' @param lambda The tuning parameter determining the strength of the penalty term. Either a single \eqn{\lambda} or a vector of candidate values can be passed. If a vector is supplied, a BIC-type IC automatically selects the best-fitting \eqn{\lambda} value.
#' @param method The estimation method. Options are
#' \describe{
#' \item{\code{"PLS"}}{Penalised least squares (\emph{PLS}), recommended for (weakly) exogenous regressors (Mehrabani, 2023, sec. 2.2).}
#' \item{\code{"PGMM"}}{Penalised generalised method of moments (\emph{PGMM}), used with endogenous regressors. A matrix \eqn{\bold{Z}} of exogenous instruments must be supplied (Mehrabani, 2023, sec. 2.3).}
#' } Default is \code{"PLS"}.
#' @param Z A \eqn{NT \times q} \code{matrix} or \code{data.frame} of exogenous instruments, where \eqn{q \geq p}, \eqn{\bold{Z}=(z_1^\prime, \dots, z_N^\prime)^\prime}, \eqn{z_i = (z_{i1}, \dots, z_{iT})^\prime} and \eqn{z_{it}} is a \eqn{q \times 1} vector. \code{Z} is only required when \code{method = "PGMM"} is selected. When using \code{"PLS"}, the argument can be left empty or it is disregarded. Default is \code{NULL}.
#' @param min_group_frac The minimum group size as a fraction of \eqn{N}. If a group falls below this threshold, its members are assigned to the remaining groups according to the \emph{MSE}. Default is 0.05.
#' @param global_coef A character vector containing the variable names of explanatory variables whose coefficient is common to all cross-sectional units instead of group-specific (see Details). Requires \code{method = "PLS"}. Default is \code{NULL}.
#' @param ind_coef A character vector containing the variable names of explanatory variables whose coefficient is specific to each cross-sectional unit instead of group-specific (see Details). Requires \code{method = "PLS"}. Default is \code{NULL}.
#' @param bias_correc Logical. If \code{TRUE}, applies the split-panel jackknife bias correction of Dhaene and Jochmans (2015) to the slope parameters. Recommended for dynamic panels. When \code{global_coef} is supplied, group-specific and global coefficients are corrected jointly. The correction is skipped with a warning if the global coefficients are not identified on one half of the panel. Default is \code{FALSE}.
#' @param kappa A non-negative weight used to obtain the adaptive penalty weights. Default is 2.
#' @param max_iter The maximum number of iterations for the \emph{ADMM} estimation algorithm. Default is \eqn{1*10^4}.
#' @param tol_convergence The tolerance limit for the stopping criterion of the iterative \emph{ADMM} estimation algorithm. Default is \eqn{1*10^{-8}}.
#' @param tol_group The tolerance limit for within-group differences. Two individuals \eqn{i}, \eqn{j} are assigned to the same group if the Frobenius norm of their coefficient vector difference is below this threshold. Default is \eqn{1*10^{-3}}.
#' @param rho The tuning parameter balancing the fitness and penalty terms in the IC that determines the penalty parameter \eqn{\lambda}. If left unspecified, the heuristic \eqn{\rho = 0.07 \frac{\log(NT)}{\sqrt{NT}}} of Mehrabani (2023, sec. 6) is used. We recommend the default.
#' @param varrho The non-negative Lagrangian \emph{ADMM} penalty parameter. For \emph{PLS}, the \eqn{\varrho} value is trivial. However, for \emph{PGMM}, small values lead to slow convergence. If left unspecified, the default heuristic \eqn{\varrho = \max(\frac{\sqrt{5NTp}}{\log(NTp)}-7, 1)} is used, where \eqn{p} counts only the regressors that keep a group-specific coefficient, since the \emph{ADMM} operates on those alone. Declaring a variable in \code{global_coef} therefore changes the default.
#' @param verbose Logical. If \code{TRUE}, messages are shown. Default is \code{TRUE}.
#' @param parallel Logical. If \code{TRUE}, computation is parallelised across multiple cores. When \code{lambda} is a grid with more than two values, the search over \eqn{\lambda} is dispatched in parallel, with each penalty value fitted independently from a cold start; otherwise certain inner per-iteration operations of the \emph{ADMM} algorithm are parallelised via \emph{RcppParallel}. Results are numerically identical to the sequential path. The number of workers defaults to all logical cores and can be set via \code{RcppParallel::setThreadOptions()} or the \code{RCPP_PARALLEL_NUM_THREADS} environment variable. Default is \code{TRUE}.
#' @param ... Additional arguments.
#'
#' @details
#' Consider the panel data model
#' \deqn{y_{it} = \gamma_i^0 + \bold{\beta}^{0 \prime}_{i} \bold{x}_{it} + \epsilon_{it}, \quad i = 1, \dots, N, \; t = 1, \dots, T,}
#' where \eqn{y_{it}} is the scalar dependent variable, \eqn{\gamma_i^0} is an individual fixed effect, \eqn{\bold{x}_{it}} is a \eqn{p \times 1} vector of weakly exogenous explanatory variables, and \eqn{\epsilon_{it}} is a zero-mean error.
#' The coefficient vector \eqn{\bold{\beta}_i^0} follows the latent group pattern
#' \deqn{\bold{\beta}_i^0 = \sum_{k = 1}^K \bold{\alpha}_k^0 \bold{1} \{i \in G_k^0 \},}
#' with \eqn{\cup_{k = 1}^K G_k^0 = \{1, \dots, N\}}, \eqn{G_k^0 \cap G_j^0 = \emptyset}, and \eqn{\| \bold{\alpha}_k^0 - \bold{\alpha}_j^0 \| \neq 0} for any \eqn{k \neq j}, \eqn{k,j = 1, \dots, K}.
#'
#' The \emph{PLS} method jointly estimates the latent group structure and group-specific coefficients by minimising the criterion
#' \deqn{Q_{NT} (\bold{\beta}, \lambda) = \frac{1}{T} \sum^N_{i=1} \sum^{T}_{t=1}(\tilde{y}_{it} - \bold{\beta}^\prime_i \tilde{\bold{x}}_{it})^2 + \frac{\lambda}{N} \sum_{i = 1}^{N - 1} \sum_{j=i+1}^N \dot{\omega}_{ij} \| \bold{\beta}_i - \bold{\beta}_j \|}
#' with respect to \eqn{\bold{\beta} = (\bold{\beta}_1^\prime, \dots, \bold{\beta}_N^\prime)^\prime}. The within transformation \eqn{\tilde{a}_{it} = a_{it} - T^{-1} \sum_{t = 1}^T a_{it}}, \eqn{a = \{y, \bold{x}\}}, removes the individual fixed effects \eqn{\gamma_i^0}. \eqn{\lambda} is the penalty tuning parameter, and \eqn{\dot{\omega}_{ij}} denotes adaptive penalty weights (Mehrabani, 2023, eq. 2.6). \eqn{\| \cdot \|} denotes the Frobenius norm.
#' The adaptive weights \eqn{\dot{w}_{ij}} are obtained by a preliminary individual least squares estimation.
#' The criterion is minimised using an alternating direction method of multipliers (\emph{ADMM}) algorithm (Mehrabani, 2023, sec. 5.1).
#'
#' \emph{PGMM} uses instruments \code{Z} for endogenous regressors. Under \emph{PGMM}, \eqn{\bold{\beta}} is estimated by minimising
#' \deqn{
#' Q_{NT}(\bold{\beta}, \lambda) = \sum^N_{i = 1} \left[ \frac{1}{T} \sum_{t=1}^T \bold{z}_{it} (\Delta y_{it} - \bold{\beta}^\prime_i \Delta \bold{x}_{it}) \right]^\prime \bold{W}_i \left[\frac{1}{T} \sum_{t=1}^T \bold{z}_{it}(\Delta y_{it} - \bold{\beta}^\prime_i \Delta \bold{x}_{it}) \right]
#' }
#' \deqn{
#' \quad + \frac{\lambda}{N} \sum_{i = 1}^{N - 1} \sum_{j=i+1}^N \ddot{\omega}_{ij} \| \bold{\beta}_i - \bold{\beta}_j \|.
#' }
#' \eqn{\ddot{\omega}_{ij}} are obtained by an initial \emph{GMM} estimation. \eqn{\Delta} gives the first-difference operator \eqn{\Delta y_{it} = y_{it} - y_{i t-1}}. \eqn{\bold{W}_i} represents a data-driven \eqn{q \times q} weight matrix. We refer to Mehrabani (2023, eq. 2.10) for more details.
#' The criterion is minimised using an \emph{ADMM} algorithm (Mehrabani, 2023, sec. 5.2).
#'
#' Two individuals are assigned to the same group if \eqn{\| \hat{\bold{\beta}}_i - \hat{\bold{\beta}}_j \| \leq \epsilon_{\text{tol}}} (and hence \eqn{\hat{\bold{\alpha}}_k = \hat{\bold{\beta}}_i = \hat{\bold{\beta}}_j} for some \eqn{k = 1, \dots, \hat{K}}), where \eqn{\epsilon_{\text{tol}}} is determined by \code{tol_group}. Subsequently, the estimated number of groups \eqn{\hat{K}} and group structure follow by examining the number of distinct elements in \eqn{\hat{\bold{\beta}}}. Given an estimated group structure, it is straightforward to obtain post-Lasso estimates using group-wise least squares or \emph{GMM} (see \code{\link{grouped_plm}}).
#'
#' Variables named in \code{ind_coef} obtain a coefficient \eqn{\bold{\psi}_i^0} that is specific to each cross-sectional unit, so that
#' \deqn{y_{it} = \gamma_i^0 + \bold{\beta}^{0 \prime}_{i} \bold{x}_{it} + \bold{\psi}^{0 \prime}_{i} \bold{r}_{it} + \epsilon_{it},}
#' where \eqn{\bold{r}_{it}} collects the individual regressors. The individual block carries no fusion penalty and is concentrated out of the criterion. The block is block-diagonal across units, so it is concentrated out first; \code{global_coef} may be supplied alongside it. At least one regressor must retain a group-specific coefficient.
#'
#' Each \eqn{\bold{\psi}_i^0} is identified from unit \eqn{i}'s observations, so unit \eqn{i} needs more than \eqn{p + q} observed periods, and consistency requires \eqn{T \to \infty}. The individual block adds \eqn{N q} incidental parameters; the classification results in the references are derived without such a block. A regressor that is time-invariant within a unit is collinear with that unit's fixed effect and results in an error.
#'
#' Variables named in \code{global_coef} obtain a coefficient \eqn{\bold{\theta}^0} that is common to all cross-sectional units instead of a group-specific one, so that
#' \deqn{y_{it} = \gamma_i^0 + \bold{\beta}^{0 \prime}_{i} \bold{x}_{it} + \bold{\theta}^{0 \prime} \bold{w}_{it} + \epsilon_{it},}
#' where \eqn{\bold{w}_{it}} collects the global regressors. The global block carries no fusion penalty and is concentrated out of the criterion, imposing a common coefficient across units. At least one regressor must retain a group-specific coefficient. Specifications in which the global coefficients are not identified, for instance a global regressor that every unit can reproduce with its own coefficients, result in an error.
#'
#' To select \eqn{\lambda}, pass a logarithmically spaced grid with a lower limit near 0 and an upper limit that yields a fully homogeneous panel. A BIC-type information criterion selects a value from the grid.
#'
#' @examples
#' # Simulate a panel with a group structure
#' set.seed(1)
#' sim <- sim_DGP(N = 20, n_periods = 80, p = 2, n_groups = 3)
#' y <- sim$y
#' X <- sim$X
#' df <- cbind(y = c(y), X)
#'
#' # Run the PAGFL procedure
#' estim <- pagfl(y ~ ., data = df, n_periods = 80, lambda = 0.5, method = "PLS")
#' summary(estim)
#'
#' # Let's pass a panel data set with explicit cross-sectional and time indicators
#' i_index <- rep(1:20, each = 80)
#' t_index <- rep(1:80, 20)
#' df <- data.frame(y = c(y), X, i_index = i_index, t_index = t_index)
#' estim <- pagfl(
#'   y ~ .,
#'   data = df, index = c("i_index", "t_index"), lambda = 0.5, method = "PLS"
#' )
#' summary(estim)
#' @references
#' Dhaene, G., & Jochmans, K. (2015). Split-panel jackknife estimation of fixed-effect models. *The Review of Economic Studies*, 82(3), 991-1030. \doi{10.1093/restud/rdv007}.
#'
#' Mehrabani, A. (2023). Estimation and identification of latent group structures in panel data. *Journal of Econometrics*, 235(2), 1464-1482. \doi{10.1016/j.jeconom.2022.12.002}.
#'
#' @author Paul Haimerl
#'
#' @seealso \code{\link{fuse_time}} for the time-varying extension of the procedure, \code{\link{grouped_plm}} for estimation given an observed group structure, and \code{\link{sim_DGP}} for simulating a panel data set with a latent group structure.
#'
#' @aliases PAGFL
#'
#' @return An object of class \code{pagfl} holding
#' \item{\code{model}}{a \code{data.frame} containing the dependent and explanatory variables as well as cross-sectional and time indices,}
#' \item{\code{coefficients}}{a \eqn{\hat{K} \times p} matrix of the post-Lasso group-specific parameter estimates,}
#' \item{\code{coefficients_global}}{a \eqn{1 \times q} matrix of the coefficients common to all cross-sectional units, for the \eqn{q} regressors named in \code{global_coef}. Only present if \code{global_coef} is supplied,}
#' \item{\code{coefficients_ind}}{an \eqn{N \times q} matrix of the coefficients specific to each cross-sectional unit, for the \eqn{q} regressors named in \code{ind_coef}. Only present if \code{ind_coef} is supplied,}
#' \item{\code{groups}}{a \code{list} containing (i) the total number of groups \eqn{\hat{K}} and (ii) a vector of estimated group memberships \eqn{(\hat{g}_1, \dots, \hat{g}_N)}, where \eqn{\hat{g}_i = k} if \eqn{i} is assigned to group \eqn{k},}
#' \item{\code{residuals}}{a vector of residuals of the demeaned model,}
#' \item{\code{fitted}}{a vector of fitted values of the demeaned model,}
#' \item{\code{args}}{a \code{list} of additional arguments,}
#' \item{\code{IC}}{a \code{list} containing (i) the value of the IC, (ii) the employed tuning parameter \eqn{\lambda}, (iii) the \emph{MSE}, and (iv) \code{lambda_grid}, a matrix reporting \eqn{\lambda}, the IC, the \emph{MSE}, and the implied number of groups for each candidate \eqn{\lambda}, with the selected \eqn{\lambda} marked by an asterisk,}
#' \item{\code{convergence}}{a \code{list} containing (i) a logical variable indicating if convergence was achieved and (ii) the number of executed \emph{ADMM} algorithm iterations,}
#' \item{\code{call}}{the function call.}
#'
#' A \code{pagfl} object has \code{print}, \code{summary}, \code{fitted}, \code{residuals}, \code{formula}, \code{df.residual}, and \code{coef} S3 methods.
#' @export
pagfl <- function(formula, data, index = NULL, n_periods = NULL, lambda, method = "PLS", Z = NULL, min_group_frac = .05, global_coef = NULL, ind_coef = NULL, bias_correc = FALSE, kappa = 2, max_iter = 1e4, tol_convergence = 1e-8,
                  tol_group = 1e-3, rho = .07 * log(N * n_periods) / sqrt(N * n_periods),
                  varrho = max(sqrt(5 * N * n_periods * p) / log(N * n_periods * p) - 7, 1), verbose = TRUE, parallel = TRUE, ...) {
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

  if (is.null(min_group_frac)) min_group_frac <- 0
  formula <- stats::as.formula(formula)
  method <- match.arg(method, c("PLS", "PGMM"))
  prelim_checks(formula, data, Z, index, n_periods, method, global_coef = global_coef,
    ind_coef = ind_coef, verbose = verbose, min_group_frac = min_group_frac, max_iter = max_iter, kappa = kappa,
    tol_group = tol_group, tol_convergence = tol_convergence
  )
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

  second_checks(y = y, X = X, method = method, Z = Z, p = p, min_group_frac = min_group_frac, verbose = verbose, X_global = X_global, global_coef = g_only, X_ind = X_ind, ind_coef = i_only, dyn = FALSE, rho = rho, varrho = varrho)

  #------------------------------#
  #### Iterate over lambda    ####
  #------------------------------#

  # Outer parallelism (parallelFor over the lambda grid) is engaged inside
  # the C++ routine when parallel=TRUE and length(lambda) > 2. To avoid
  # K_lambda x B_BLAS thread oversubscription on OpenBLAS/MKL builds,
  # pin BLAS threads to 1 for the duration of the call. No-op on reference
  # BLAS (the Windows default).
  if (isTRUE(parallel) && length(lambda) > 2) {
    old_blas <- tryCatch(RhpcBLASctl::blas_get_num_procs(), error = function(e) NA_integer_)
    if (!is.na(old_blas) && old_blas > 1L) {
      RhpcBLASctl::blas_set_num_threads(1L)
      on.exit(RhpcBLASctl::blas_set_num_threads(old_blas), add = TRUE)
    }
  }

  # Run the algorithm
  lambdaList <- pagfl_routine(
    y = y, X = X, X_global = X_global, X_ind = X_ind, method = method, Z = Z,
    p_global = p_global, p_ind = p_ind, ind_names = as.character(i_only), i_labels = as.character(unique(i_index_labs)),
    bias_correc = bias_correc, i_index = i_index,
    t_index = t_index, N = N, lambda_vec = lambda, kappa = kappa, min_group_frac = min_group_frac,
    max_iter = max_iter, tol_convergence = tol_convergence, tol_group = tol_group, varrho = varrho,
    rho = rho, parallel = parallel, verbose = verbose, compact = length(lambda) > 1L
  )
  # Estimate fixed effects
  fe_vec <- getFE(y = y, i_index = i_index, N = N, method = method)

  #------------------------------#
  #### Prepare the output     ####
  #------------------------------#

  # Pick the estimation result with the lowest IC
  indx <- which.min(lapply(lambdaList, function(x) x$IC$IC))
  out <- lambdaList[[indx]]
  # Add FE to the estimated values
  fitted <- c(out$IC$fitted + fe_vec)
  # Attach names to the output
  out$estimOutput$groups_hat <- c(out$estimOutput$groups_hat)
  names(out$estimOutput$groups_hat) <- unique(i_index_labs)
  rownames(out$estimOutput$alpha_hat) <- paste("Group", 1:out$estimOutput$K_hat)
  colnames(out$estimOutput$alpha_hat) <- regressor_names
  # List with additional arguments
  # `bias_correc` records what was APPLIED, not what was asked for: the split-panel
  # jackknife is skipped when a half panel cannot identify the global coefficients, and the
  # object must not claim a correction it did not make
  args <- list(
    formula = formula, labs = list(i = i_index_labs, t = t_index_labs, index = index), method = method, min_group_frac = min_group_frac,
    bias_correc = isTRUE(out$spj_applied), kappa = kappa, rho = rho, max_iter = max_iter, tol_group = tol_group, varrho = varrho
  )
  # Output
  coefficients_global <- global_coef_mat(out$theta_hat, g_only)
  coefficients_ind <- ind_coef_mat(out$psi_hat, i_only, as.character(unique(i_index_labs)))
  out <- list(
    model = as.data.frame(data), coefficients = out$estimOutput$alpha_hat, groups = list(n_groups = out$estimOutput$K_hat, groups = out$estimOutput$groups_hat), residuals = c(out$IC$resid), fitted = fitted,
    args = args, IC = list(IC = out$IC$IC, lambda = lambda[indx], msr = out$IC$msr, lambda_grid = ic_grid(lambdaList, lambda, indx)), convergence = list(convergence = out$estimOutput$convergence, iter = out$estimOutput$iter), call = match.call()
  )
  # Inserted next to `coefficients`, and only when actually used, so `global_coef = NULL`
  # leaves the object exactly as it was
  if (!is.null(coefficients_global)) {
    out <- append(out, list(coefficients_global = coefficients_global), after = 2L)
  }
  if (!is.null(coefficients_ind)) {
    out <- append(out, list(coefficients_ind = coefficients_ind), after = if (is.null(coefficients_global)) 2L else 3L)
  }
  class(out) <- "pagfl"
  return(out)
}

#' @export
PAGFL <- function(y, X, n_periods, lambda, method = "PLS", Z = NULL, min_group_frac = .05, bias_correc = FALSE, kappa = 2, max_iter = 2e3, tol_convergence = 1e-3,
                  tol_group = sqrt(p / (sqrt(N * n_periods) * log(log(N * n_periods)))), rho = .07 * log(N * n_periods) / sqrt(N * n_periods),
                  varrho = max(sqrt(5 * N * n_periods * p) / log(N * n_periods * p) - 7, 1), verbose = TRUE) {
  p <- ncol(X)
  N <- length(c(y)) / n_periods
  lifecycle::deprecate_stop(when = "1.1.0", what = "PAGFL()", with = "pagfl()", env = asNamespace("PAGFL"))
}
