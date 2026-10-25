#' Grouped Time-varying Panel Data Model
#'
#' @description Estimate a time-varying panel data model subject to an observed group structure. Coefficient functions are homogeneous within groups but heterogeneous across groups.
#' Time-varying coefficient functions are approximated as polynomial B-splines. The function supports both static and dynamic panel data models.
#'
#' @param formula A formula specifying the model to estimate.
#' @param data A \code{data.frame} or \code{matrix} containing panel data. Without \code{index}, the panel must be balanced and ordered in long format \eqn{\bold{Y}=(Y_1^\prime, \dots, Y_N^\prime)^\prime}, \eqn{Y_i = (Y_{i1}, \dots, Y_{iT})^\prime} with \eqn{Y_{it} = (y_{it}, \bold{x}_{it}^\prime)^\prime}. Otherwise, \code{data} must contain variables identifying the cross-sectional unit \eqn{i} and time period \eqn{t} of each observation.
#' @param groups A numerical or character vector of length \eqn{N} that indicates the group membership of each cross-sectional unit \eqn{i}.
#' @param index A character vector naming the cross-sectional unit \eqn{i} and time period \eqn{t} variables, in that order. Data are sorted by these variables; a character time index may cause errors. For a balanced panel already ordered in long format, \code{index} may be omitted if \code{n_periods} is supplied.
#' @param n_periods The number of observed time periods \eqn{T}. May be omitted when \code{index} is supplied. Default is \code{NULL}.
#' @param d The polynomial degree of the B-splines. Default is 3.
#' @param M The number of interior knots of the B-splines. The default is \eqn{M = \max\{\lfloor n^{1/7} - \log(p_{\mathrm{TV}})\rfloor, 1\}}, where \eqn{n} is the number of retained observations and \eqn{p_{\mathrm{TV}}} counts all time-varying regressors, including global and individual ones. In the balanced baseline model, this is the heuristic of Haimerl et al. (2026, sec. 4.1). Package \code{M} is the paper's \eqn{M^*}; the spline basis dimension is \eqn{M + d + 1}. The full knot sequence has \eqn{M + 2d + 2} knots, including the repeated boundary knots.
#' @param lambda_smooth A numeric value \eqn{\geq 0} controlling the O'Sullivan curvature penalty on time-varying coefficient functions (see Details). \code{lambda_smooth = 0} gives unpenalised least squares; positive values require \eqn{d \geq 2}. Time-constant coefficients in \code{const_coef} are not penalised. Default is 0.
#' @param scale_smooth Logical. If \code{TRUE}, the curvature penalty of each time-varying regressor is weighted by the regressor's mean square, so that it does not depend on the regressor's units (see Details). No effect if \code{lambda_smooth = 0}. Default is \code{FALSE}.
#' @param const_coef A character vector containing the variable names of explanatory variables that enter with time-constant coefficients.
#' @param global_coef A character vector containing the variable names of explanatory variables whose coefficient is common to all cross-sectional units instead of group-specific (see Details). A variable appearing in both \code{const_coef} and \code{global_coef} obtains a global \emph{and} time-constant coefficient. Default is \code{NULL}.
#' @param ind_coef A character vector containing the variable names of explanatory variables whose coefficient is specific to each cross-sectional unit rather than a group (see Details). A variable appearing in both \code{const_coef} and \code{ind_coef} obtains an individual \emph{and} time-constant coefficient. Default is \code{NULL}.
#' @param rho The tuning parameter balancing the fit and complexity terms in the IC. The default \eqn{\rho = 0.04 \frac{\log(NT)}{\sqrt{NT}}} follows Haimerl et al. (2026, sec. 3.3, eq. 3.1). Here \eqn{T} is the number of distinct retained time periods, including for an unbalanced panel. We recommend the default.
#' @param verbose Logical. If \code{TRUE}, messages are shown. Default is \code{TRUE}.
#' @param parallel Logical. If \code{TRUE}, certain operations are parallelised across multiple cores. The number of workers defaults to all logical cores and can be set via \code{RcppParallel::setThreadOptions()} or the \code{RCPP_PARALLEL_NUM_THREADS} environment variable. Default is \code{TRUE}.
#' @param ... Additional arguments.
#'
#' @details
#' Consider the time-varying panel data model of Haimerl et al. (2026, sec. 2.1, eqs. 2.1--2.3), with known groups
#' \deqn{y_{it} = \gamma_i^0 + \bold{\beta}^{0\prime}_{i} (t/T) \bold{x}_{it} + \epsilon_{it}, \quad i = 1, \dots, N, \; t = 1, \dots, T,}
#' where \eqn{y_{it}} is the scalar dependent variable, \eqn{\gamma_i^0} is an individual fixed effect, \eqn{\bold{x}_{it}} is a \eqn{p \times 1} vector of explanatory variables, and \eqn{\epsilon_{it}} is a zero-mean error.
#' The \eqn{p}-dimensional coefficient vector \eqn{\bold{\beta}_{i}^0 (t/T)} contains smooth functions of time and follows the observed group pattern
#' \deqn{\bold{\beta}_i^0 \left(\frac{t}{T} \right) = \sum_{k = 1}^K \bold{\alpha}_k^0 \left( \frac{t}{T} \right) \bold{1} \{i \in G_k \},}
#' with \eqn{\cup_{k = 1}^K G_k = \{1, \dots, N\}}, \eqn{G_k \cap G_j = \emptyset}, and \eqn{\sup_{v \in [0,1]} \| \bold{\alpha}_k(v) - \bold{\alpha}_j(v) \| \neq 0} for any \eqn{k \neq j}, \eqn{k,j = 1, \dots, K}. The group structure \eqn{G_1, \dots, G_K} is determined by the argument \code{groups}.
#' Estimation requires suitable regressor--error orthogonality and regularity conditions; see the paper's Section 3 and Appendix A. Dynamic specifications can retain Nickell bias; this function does not apply a time-varying bias correction (sec. 3.2).
#'
#' The time-varying coefficient functions in \eqn{\bold{\alpha}_k (t/T)} and, in turn, \eqn{\bold{\beta}_i (t/T)} are estimated as polynomial B-splines. To this end, let \eqn{\bold{b}(v)} denote a \eqn{M + d +1} vector of polynomial basis functions with the polynomial degree \eqn{d} and \eqn{M} interior knots.
#' The displays use the paper's \eqn{t/T} notation. The package places boundary knots at the first and last retained time indices, corresponding to \eqn{v = (t - 1)/(T - 1)}; finite-sample knot locations therefore differ from the paper's convention.
#' \eqn{\bold{\alpha}_k^0 (t/T)} is approximated by forming linear combinations of the basis functions \eqn{\bold{\alpha}_k^0 (t/T) \approx \bold{\Xi}_k^{0 \prime} \bold{b} (t/T)}, where \eqn{\bold{\Xi}_k^{0}} is a group-specific \eqn{(M + d + 1) \times p} matrix of spline control points.
#'
#' To estimate \eqn{\bold{\Xi}_k^{0}}, we expand the explanatory variables in the spline basis, resulting in the \eqn{(M + d + 1)p \times 1} regressor vector \eqn{\bold{z}_{it} = \bold{x}_{it} \otimes \bold{b}(t/T)}. Subsequently, the DGP can be reformulated as
#' \deqn{y_{it} = \gamma_i^0 + \bold{\pi}_{i}^{0 \prime} \bold{z}_{it} + u_{it},}
#' where \eqn{\bold{\pi}_i^0 = \text{vec}(\bold{\Pi}_i^0)} and \eqn{\bold{\Xi}_k^0 = \bold{\Pi}_i^0} if \eqn{i \in G_k}. Here \eqn{u_{it} = \epsilon_{it} + \eta_{it}}, with sieve approximation error in the response equation \eqn{\eta_{it} = [\bold{\beta}_i^0(t/T) - \bold{\Pi}_i^{0\prime}\bold{b}(t/T)]^\prime \bold{x}_{it}} (Haimerl et al., 2026, sec. 2.2, eqs. 2.4--2.5). For the balanced baseline model, we obtain \eqn{\hat{\bold{\xi}}_k = \text{vec}( \hat{\bold{\Xi}}_k)} by
#' \deqn{\hat{\bold{\xi}}_k = \left( \sum_{i \in G_k} \sum_{t = 1}^T \tilde{\bold{z}}_{it} \tilde{\bold{z}}_{it}^\prime \right)^{-1} \sum_{i \in G_k} \sum_{t = 1}^T \tilde{\bold{z}}_{it} \tilde{y}_{it}.}
#' The within transformation \eqn{\tilde{a}_{it} = a_{it} - T^{-1} \sum_{t = 1}^T a_{it}}, \eqn{a = \{y, \bold{z}\}}, removes the fixed effect \eqn{\gamma_i^0}. The coefficient function is \eqn{\hat{\bold{\alpha}}_k (t/T) = \hat{\bold{\Xi}}_k^{\prime} \bold{b} (t/T)} (Haimerl et al., 2026, sec. 2.2, unnumbered post-Lasso estimator).
#' The inverse formulas are interpreted on the identified coefficient space, using a generalised inverse when needed. A grouped time-varying intercept has an unidentified constant level after demeaning; its reported curve is centred. Smoothing does not identify that level.
#'
#' Setting \code{lambda_smooth} > 0 adds an O'Sullivan smoothness penalty (O'Sullivan 1986; Wand & Ormerod 2008) to the least squares problem, yielding the penalised estimator
#' \deqn{\hat{\bold{\xi}}_k = \arg\min_{\bold{\xi}} \; \sum_{i \in G_k} \sum_{t = 1}^T \left( \tilde{y}_{it} - \tilde{\bold{z}}_{it}^\prime \bold{\xi} \right)^2 + \lambda \sum_{j = 1}^p \bold{\xi}_{(j)}^\prime \bold{\Omega} \, \bold{\xi}_{(j)} = \left( \sum_{i \in G_k} \sum_{t = 1}^T \tilde{\bold{z}}_{it} \tilde{\bold{z}}_{it}^\prime + \lambda \bold{P} \right)^{-1} \sum_{i \in G_k} \sum_{t = 1}^T \tilde{\bold{z}}_{it} \tilde{y}_{it},}
#' where \eqn{\lambda =} \code{lambda_smooth}, \eqn{\bold{\xi}_{(j)}} denotes the \eqn{(M + d + 1)}-dimensional block of spline control points belonging to the \eqn{j}-th time-varying coefficient, and \eqn{\bold{P} = \bold{I}_p \otimes \bold{\Omega}} (padded with zeros for time-constant coefficients, which remain unpenalised).
#' The penalty matrix \eqn{\bold{\Omega} = \int_0^1 \bold{b}^{\prime \prime}(v) \bold{b}^{\prime \prime}(v)^\prime \, dv} is computed exactly on the normalised time domain \eqn{v = (t - 1)/(T - 1) \in [0,1]}, so that \eqn{\bold{\xi}_{(j)}^\prime \bold{\Omega} \bold{\xi}_{(j)} = \int_0^1 (\alpha_{k,j}^{\prime \prime}(v))^2 dv} equals the integrated squared curvature of the \eqn{j}-th coefficient function. Constructing the penalty on the raw time index would introduce a factor of \eqn{(T-1)^{-3}}. Since the null space of \eqn{\bold{\Omega}} consists of all linear functions, the coefficient functions approach linear functions of \eqn{v} as \code{lambda_smooth} \eqn{\to \infty}. The curvature penalty requires \eqn{d \geq 2}.
#' Rescaling a regressor by \eqn{c \neq 0} rescales its coefficient function by \eqn{1/c} and its curvature penalty by \eqn{1/c^2}. With \code{scale_smooth = TRUE}, the \eqn{j}-th penalty term is therefore multiplied by the regressor's mean square over the \eqn{n} retained observations, \eqn{q_j = n^{-1} \sum_{i,t} x_{it,j}^2}, so that \eqn{\bold{P} = \text{diag}(q_1, \dots, q_p) \otimes \bold{\Omega}} (Chiang 2005, eq. 2.1). The penalised fit is then invariant to the units of the regressors. An intercept has weight one; global and individual blocks are weighted in the same way.
#'
#' Mixed global, group-specific and individual coefficients are discussed by Haimerl et al. (2026, Supplement S4.1), and mixed time-varying and time-constant coefficients in Supplement S4.2. The curvature penalties and effective degrees of freedom are package extensions whose asymptotic properties are not established in the paper.
#'
#' Variables named in \code{ind_coef} obtain a coefficient that is specific to each cross-sectional unit, \eqn{\bold{\psi}_i(t/T)}, instead of a group-specific one. The model becomes
#' \deqn{y_{it} = \gamma_i^0 + \bold{\alpha}^{0 \prime}_{g_i} (t/T) \bold{x}_{it} + \bold{\psi}^{0 \prime}_{i} (t/T) \bold{r}_{it} + \epsilon_{it},}
#' where \eqn{\bold{r}_{it}} collects the individual regressors. The individual spline block uses the same curvature penalty as the grouped blocks, with \code{lambda_smooth} applied once per unit. The block is block-diagonal across units, so it is concentrated out first; \code{global_coef} may be supplied alongside it. At least one regressor must retain a grouped coefficient; it may be time-constant if a global or individual coefficient is time-varying.
#'
#' An individual time-varying regressor that is time-invariant within a unit identifies only the \emph{shape} of \eqn{\bold{\psi}_i(t/T)}, since unit \eqn{i}'s fixed effect absorbs the level; such curves are centred. An individual time-varying intercept is allowed, but it cannot be combined with a grouped intercept, which it would absorb. There is one individual coefficient block per unit, estimated from that unit's observations; consistent estimation of individual curves requires a growing time dimension. The paper's baseline classification results are derived without this block.
#'
#' Variables named in \code{global_coef} obtain a coefficient that is common to all cross-sectional units, \eqn{\bold{\theta}(t/T)}, instead of a group-specific one. The model becomes
#' \deqn{y_{it} = \gamma_i^0 + \bold{\alpha}^{0 \prime}_{g_i} (t/T) \bold{x}_{it} + \bold{\theta}^{0 \prime} (t/T) \bold{w}_{it} + \epsilon_{it},}
#' where \eqn{\bold{w}_{it}} collects the global regressors. At least one regressor must retain a grouped coefficient. A global spline block can receive the same curvature penalty as the grouped blocks, with \code{lambda_smooth} applied once. For a regressor that is constant within each unit, the fixed effects absorb the level of its global coefficient function; only its \emph{shape} is identified. Unidentified constant-level combinations are removed before solving. For a regressor that varies within units, the level may be identified. Specifications in which the global coefficients are not identified at all, for instance a global intercept alongside a grouped intercept, result in an error.
#'
#' For an unbalanced panel, sums and within means use each unit's observed periods (Haimerl et al., 2026, Supplement S4.3). Group-specific coefficient functions are reported only between each group's earliest and latest observations, with \code{NA} outside that span. Pooling and interpolation require sufficient information in the observed design. When \code{lambda_smooth} > 0, the penalty covers the full observation window and can regularise curvature that the observed data do not identify; its linear null space still requires identification or normalisation.
#'
#' @examples
#' # Simulate a time-varying panel with a trend and a group pattern
#' set.seed(1)
#' sim <- sim_tv_DGP(N = 10, n_periods = 50, intercept = TRUE, p = 2)
#' df <- data.frame(y = c(sim$y), X = sim$X)
#' groups <- sim$groups
#'
#' # Estimate the time-varying grouped panel data model
#' estim <- grouped_tv_plm(y ~ ., data = df, n_periods = 50, groups = groups)
#' summary(estim)
#'
#' @references
#' Chiang, C.-T. (2005). Comparisons between simultaneous and componentwise splines for varying coefficient models. *Annals of the Institute of Statistical Mathematics*, 57(4), 637-653. \doi{10.1007/BF02915430}.
#'
#' Haimerl, P., Smeekes, S., & Wilms, I. (2026). Estimation of latent group structures in time-varying panel data models. *The Econometrics Journal*. \doi{10.1093/ectj/utag034}.
#'
#' O'Sullivan, F. (1986). A statistical perspective on ill-posed inverse problems. *Statistical Science*, 1(4), 502-518. \doi{10.1214/ss/1177013525}.
#'
#' Wand, M. P., & Ormerod, J. T. (2008). On semiparametric regression with O'Sullivan penalized splines. *Australian & New Zealand Journal of Statistics*, 50(2), 179-198. \doi{10.1111/j.1467-842X.2008.00507.x}.
#'
#' @author Paul Haimerl
#'
#' @seealso \code{\link{fuse_time}} for jointly estimating the latent group structure and group-specific time-varying coefficients, \code{\link{grouped_plm}} for the static (time-invariant) counterpart, and \code{\link{sim_tv_DGP}} for simulating a suitable time-varying panel data set.
#'
#' @return An object of class \code{tv_gplm} holding
#' \item{\code{model}}{a \code{data.frame} containing the dependent and explanatory variables as well as cross-sectional and time indices,}
#' \item{\code{coefficients}}{Let \eqn{p^{(1)}} denote the number of grouped time-varying and \eqn{p^{(2)}} the number of grouped time-constant coefficients. A \code{list} holding (i) a \eqn{T \times p^{(1)} \times K} array of the group-specific functional coefficients and (ii) a \eqn{K \times p^{(2)}} matrix of time-constant estimates. If \code{global_coef} is supplied, the \code{list} additionally holds (iii) a \eqn{T \times p^{(3)}} matrix of the global functional coefficients and (iv) a \eqn{1 \times p^{(4)}} matrix of global time-constant estimates, for the \eqn{p^{(3)}} global time-varying and \eqn{p^{(4)}} global time-constant regressors. If \code{ind_coef} is supplied, \code{tv_ind} and \code{const_ind} contain a \eqn{T \times q_{\mathrm{TV}} \times N} array and an \eqn{N \times q_{\mathrm{C}}} matrix for the individual time-varying and time-constant regressors, respectively; absent blocks are omitted.}
#' \item{\code{groups}}{a \code{list} containing (i) the total number of groups \eqn{K} and (ii) a vector of group memberships \eqn{G = (g_1, \dots, g_N)}, where \eqn{g_i = k} if \eqn{i} is part of group \eqn{k},}
#' \item{\code{residuals}}{a vector of residuals of the demeaned model,}
#' \item{\code{fitted}}{a vector of fitted values on the original outcome scale, including the unit means removed by the within transformation,}
#' \item{\code{args}}{a \code{list} of additional arguments,}
#' \item{\code{IC}}{a \code{list} containing (i) the value of the IC and (ii) the \emph{MSE},}
#' \item{\code{edf_global}}{the effective degrees of freedom added by the global block after the individual and grouped smoothers. Only present if \code{global_coef} is supplied and \code{lambda_smooth} > 0,}
#' \item{\code{edf}}{a vector of effective degrees of freedom added by each grouped block after the individual smoother. Only present if \code{lambda_smooth} > 0,}
#' \item{\code{edf_ind}}{a named vector of individual smoother degrees of freedom, one per unit. Only present if \code{ind_coef} is supplied and \code{lambda_smooth} > 0. Its sum, plus the grouped and global contributions when present, is the joint model EDF excluding fixed effects. IC and residual degrees of freedom retain nominal coefficient counts,}
#' \item{\code{call}}{the function call.}
#'
#' An object of class \code{tv_gplm} has \code{print}, \code{summary}, \code{fitted}, \code{residuals}, \code{formula}, \code{df.residual}, and \code{coef} S3 methods.
#' @export
grouped_tv_plm <- function(formula, data, groups, index = NULL, n_periods = NULL, d = 3, M = floor(length(y)^(1 / 7) - log(p)),
                           lambda_smooth = 0, scale_smooth = FALSE, const_coef = NULL, global_coef = NULL, ind_coef = NULL, rho = .04 * log(N * n_periods) / sqrt(N * n_periods), verbose = TRUE, parallel = TRUE, ...) {
  #------------------------------#
  #### Preliminaries          ####
  #------------------------------#

  formula <- stats::as.formula(formula)
  prelim_checks(formula, data, index = index, n_periods = n_periods, const_coef = const_coef, global_coef = global_coef, ind_coef = ind_coef, verbose = verbose)
  # Construct a vector of the dependent variable and a regressor matrix
  data <- as.data.frame(data)
  if (any(all.vars(formula[[3]]) == ".")) {
    data <- stats::na.omit(data)
  } else {
    data <- data[stats::complete.cases(data[, c(index, all.vars(formula))]), ]
  }
  if (!is.null(index)) data <- data[order(data[, index[1]], data[, index[2]]), ]
  if (any(all.vars(formula[[3]]) == ".")) {
    if (!is.null(index)) {
      data_temp <- data[, !(colnames(data) %in% index)]
      if (NCOL(data) == 3) {
        data_temp <- as.data.frame(data_temp)
        colnames(data_temp) <- colnames(data)[!(colnames(data) %in% index)]
      }
    } else {
      data_temp <- data
    }
    X <- stats::model.matrix(formula, data_temp)
    rm(data_temp)
    intercept_indicator <- "1"
  } else {
    X <- stats::model.matrix(formula, data)
    intercept_indicator <- ifelse(attr(stats::terms(formula), "intercept") == 1, "1", "-1")
  }
  # Remove second intercepts if present
  sd_vec <- apply(as.matrix(X[, !(colnames(X) %in% "(Intercept)")]), 2, stats::sd)
  sd_vec_ind <- sd_vec != 0
  if (intercept_indicator == "1") sd_vec_ind <- c(TRUE, sd_vec_ind)
  regressor_names <- colnames(X)[sd_vec_ind]
  # Pull the regressors
  X <- as.matrix(X[, sd_vec_ind])
  colnames(X) <- regressor_names
  # Pull the outcome
  y <- as.matrix(data[[all.vars(formula[[2]])]])
  # Build the final data set
  model_data <- as.data.frame(cbind(c(y), X))
  colnames(model_data)[1] <- all.vars(formula[[2]])
  # Split the regressors into the six roles implied by `const_coef`, `global_coef` and
  # `ind_coef`. `global_coef` and `ind_coef` are disjoint by prelim_checks, so the six are
  # mutually exclusive and exhaustive
  bad <- setdiff(c(const_coef, global_coef, ind_coef), regressor_names)
  if (length(bad) > 0) {
    stop(paste(bad, collapse = ", "), " not part of the formula\n")
  }
  gc_const <- intersect(const_coef, global_coef) # global, time-constant
  ic_const <- intersect(const_coef, ind_coef) # individual, time-constant
  c_only <- setdiff(const_coef, union(global_coef, ind_coef)) # grouped, time-constant
  g_tv <- setdiff(global_coef, const_coef) # global, time-varying
  i_tv <- setdiff(ind_coef, const_coef) # individual, time-varying
  tv_only <- setdiff(regressor_names, Reduce(union, list(const_coef, global_coef, ind_coef))) # grouped, time-varying
  regressor_names <- tv_only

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
  coef_t_index <- unique(t_index_labs)[order(unique(t_index))]
  coef_rownames <- as.character(coef_t_index)
  if (is.character(coef_t_index)) coef_t_index <- as.numeric(factor(coef_t_index))

  # Pull the six regressor blocks. Empty blocks keep the matrix() sentinel the backend expects
  pull_block <- function(nms) if (length(nms) > 0) as.matrix(X[, nms, drop = FALSE]) else matrix()
  X_const <- pull_block(c_only)
  X_global <- pull_block(g_tv)
  X_global_const <- pull_block(gc_const)
  X_ind <- pull_block(i_tv)
  X_ind_const <- pull_block(ic_const)
  X <- as.matrix(X[, tv_only, drop = FALSE])
  p_const <- length(c_only)
  p_global <- length(g_tv)
  p_global_const <- length(gc_const)
  p_ind <- length(i_tv)
  p_ind_const <- length(ic_const)
  # `M`'s lazy default references `p`. The knot count keys off the number of time-varying
  # coefficients -- grouped, global and individual alike -- so force it against
  # p1 + p3 + p5 before resetting `p` to the grouped count that every later step uses
  p <- length(tv_only) + length(g_tv) + length(i_tv)
  M <- floor(max(M, 1))
  p <- ncol(X)
  d <- floor(d)

  second_checks(y = y, X = X, p = p, verbose = verbose, dyn = TRUE, d = d, M = M, rho = rho, lambda_smooth = lambda_smooth, scale_smooth = scale_smooth, global_coef = global_coef, ind_coef = ind_coef,
                oracle_tv = TRUE, p_const = p_const, p_other_tv = p_global + p_ind)
  if (length(groups) != N) stop("`groups` must have the length N")
  # An NA label reaches the backend as an NA index and segfaults the session
  if (anyNA(groups)) stop("`groups` must not contain NA\n")

  # Get the group structure
  n_groups <- length(unique(groups))
  groups_index <- as.integer(factor(groups))

  # Assemble the smoothness penalty
  if (lambda_smooth > 0) {
    Omega <- osullivan_penalty(d = d, M = M)
    penalty_mat <- assemble_penalty_mat(Omega = Omega, lambda_smooth = lambda_smooth, p = p, p_const = p_const, weights = smooth_weights(X, p, scale_smooth))
    penalty_mat_global <- assemble_penalty_mat(Omega = Omega, lambda_smooth = lambda_smooth, p = p_global, p_const = p_global_const, weights = smooth_weights(X_global, p_global, scale_smooth))
    # Same Omega and the same `lambda_smooth`; only the block dimensions and weights differ.
    # The backend applies this ONCE per unit in both the ADMM and the post-Lasso stage,
    # because the individual block is never fused -- no rescaling belongs here
    penalty_mat_ind <- assemble_penalty_mat(Omega = Omega, lambda_smooth = lambda_smooth, p = p_ind, p_const = p_ind_const, weights = smooth_weights(X_ind, p_ind, scale_smooth))
  } else {
    penalty_mat <- matrix(numeric(0), nrow = 0, ncol = 0)
    penalty_mat_global <- matrix(numeric(0), nrow = 0, ncol = 0)
    penalty_mat_ind <- matrix(numeric(0), nrow = 0, ncol = 0)
  }

  #------------------------------#
  #### Estimate               ####
  #------------------------------#

  out <- tv_pagfl_oracle_routine(
    y = y, X = X, X_const = X_const, X_global = X_global, X_global_const = X_global_const,
    X_ind = X_ind, X_ind_const = X_ind_const,
    groups = groups_index, d = d, M = M, i_index = i_index, t_index = t_index, N = N,
    p_const = p_const, p_global = p_global, p_global_const = p_global_const,
    p_ind = p_ind, p_ind_const = p_ind_const, ind_names = as.character(c(i_tv, ic_const)),
    i_labels = as.character(unique(i_index_labs)),
    rho = rho, parallel = parallel, verbose = verbose,
    penalty_mat = penalty_mat, penalty_mat_global = penalty_mat_global, penalty_mat_ind = penalty_mat_ind
  )
  edf_vec <- c(out$edf)
  theta_hat <- c(out$theta_hat)
  psi_hat <- out$psi_hat
  edf_global <- out$edf_global
  edf_ind <- c(out$edf_ind)
  # A global time-varying regressor that is constant within each unit over time pins down
  # only the shape of its coefficient function; the level goes into the fixed effects
  global_demean <- logical(p_global)
  if (p_global > 0) {
    global_demean <- vapply(seq_len(p_global), function(j) {
      col <- X_global[, j]
      max(abs(col - stats::ave(col, i_index))) <= 1e-10 * max(1, sqrt(sum(col^2)))
    }, logical(1))
  }
  # The individual analogue, but per (regressor, UNIT): an individual time-varying
  # regressor that is constant over time within unit i pins down only the shape of
  # beta_i(v) for THAT unit -- unit i's own fixed effect absorbs the level. A regressor can
  # be within-unit constant for some units and vary for the rest, so this is a matrix
  ind_demean <- matrix(FALSE, nrow = p_ind, ncol = N)
  if (p_ind > 0) {
    for (j in seq_len(p_ind)) {
      col <- X_ind[, j]
      dev <- abs(col - stats::ave(col, i_index))
      # Compared against the UNIT's own column norm, never a panel-wide one: a regressor
      # can be O(1e-4) for one unit and O(1e3) for the rest, and a pooled threshold would
      # then centre away a level that unit i genuinely identifies. This mirrors
      # buildIndCache, which caches the raw norms per unit for the same reason
      unit_norm <- tapply(col, i_index, function(z) sqrt(sum(z^2)))
      ind_demean[j, ] <- tapply(dev, i_index, max) <= 1e-10 * pmax(1e-300, unit_norm)
    }
  }
  # Estimate fixed effects
  fe_vec <- getFE(y = y, i_index = i_index, N = N, method = "PLS")

  #------------------------------#
  #### Output                 ####
  #------------------------------#

  out <- fuse_time_output(
    out = out, fe_vec = fe_vec, p = p, p_const = p_const, n_periods = n_periods, d = d, M = M, coef_rownames = coef_rownames,
    regressor_names = regressor_names, const_coef = c_only, index = index, i_index_labs = i_index_labs, i_index = i_index,
    t_index = t_index, model_data = model_data,
    theta_hat = theta_hat, p_global = p_global, p_global_const = p_global_const,
    global_names = g_tv, global_const_names = gc_const, global_demean = global_demean,
    psi_hat = psi_hat, p_ind = p_ind, p_ind_const = p_ind_const, ind_demean = ind_demean,
    ind_names = i_tv, ind_const_names = ic_const, unit_labels = as.character(unique(i_index_labs))
  )
  out <- out[names(out) != "convergence"]
  out$IC <- out$IC[names(out$IC) != "lambda"]
  names(groups) <- unique(i_index_labs)
  out$groups$groups <- groups
  # Attach the effective degrees of freedom of the penalized estimator
  if (lambda_smooth > 0) {
    names(edf_vec) <- paste("Group", seq_len(out$groups$n_groups))
    out$edf <- edf_vec
    # Net dof the global block adds, beyond what the group smoothers already absorb.
    # Report all smoother contributions under the same positive-smoothing gate.
    if (p_global + p_global_const > 0) out$edf_global <- edf_global
    if (p_ind + p_ind_const > 0) out$edf_ind <- stats::setNames(edf_ind, as.character(unique(i_index_labs)))
  }
  # List with additional arguments
  out$args <- list(
    formula = formula, labs = list(i = i_index_labs, t = t_index_labs, index = index), d = d, M = M, lambda_smooth = lambda_smooth, scale_smooth = scale_smooth, rho = rho
  )
  out$call <- match.call()
  class(out) <- "tv_gplm"
  return(out)
}
