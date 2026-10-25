#' Fused Unobserved group Spline Estimation of TIME-varying coefficients
#'
#' @description Estimate a time-varying panel model with latent groups using \emph{FUSE-TIME} (Fused Unobserved group Spline Estimation of TIME-varying coefficients) of Haimerl et al. (2026). \emph{FUSE-TIME} jointly identifies the groups and estimates their time-varying coefficients.
#' The time-varying coefficients are approximated as polynomial B-splines. The function supports both static and dynamic panel data models.
#'
#' @param formula A formula specifying the model to estimate.
#' @param data A \code{data.frame} or \code{matrix} containing panel data. Without \code{index}, the panel must be balanced and ordered in long format \eqn{\bold{Y}=(Y_1^\prime, \dots, Y_N^\prime)^\prime}, \eqn{Y_i = (Y_{i1}, \dots, Y_{iT})^\prime} with \eqn{Y_{it} = (y_{it}, \bold{x}_{it}^\prime)^\prime}. Otherwise, \code{data} must contain variables identifying the cross-sectional unit \eqn{i} and time period \eqn{t} of each observation.
#' @param index A character vector naming the cross-sectional unit \eqn{i} and time period \eqn{t} variables, in that order. Data are sorted by these variables; a character time index may cause errors. For a balanced panel already ordered in long format, \code{index} may be omitted if \code{n_periods} is supplied.
#' @param n_periods The number of observed time periods \eqn{T}. May be omitted when \code{index} is supplied. Default is \code{NULL}.
#' @param lambda The tuning parameter determining the strength of the penalty term. Either a single \eqn{\lambda} or a vector of candidate values can be passed. If a vector is supplied, a BIC-type IC automatically selects the best-fitting \eqn{\lambda} value.
#' @param d The polynomial degree of the B-splines. Default is 3.
#' @param M The number of interior knots of the B-splines. The default is \eqn{M = \max\{\lfloor n^{1/7} - \log(p_{\mathrm{TV}})\rfloor, 1\}}, where \eqn{n} is the number of retained observations and \eqn{p_{\mathrm{TV}}} counts all time-varying regressors, including global and individual ones. In the balanced baseline model, this is the heuristic of Haimerl et al. (2026, sec. 4.1). Package \code{M} is the paper's \eqn{M^*}; the spline basis dimension is \eqn{M + d + 1}.
#' @param lambda_smooth A numeric value \eqn{\geq 0} controlling the O'Sullivan curvature penalty on time-varying coefficient functions (see Details). \code{lambda_smooth = 0} disables curvature penalisation; the fusion penalty remains. Positive values require \eqn{d \geq 2}. Time-constant coefficients in \code{const_coef} are not penalised. Default is 0.
#' @param scale_smooth Logical. If \code{TRUE}, the curvature penalty of each time-varying regressor is weighted by the regressor's mean square, so that it does not depend on the regressor's units (see Details). No effect if \code{lambda_smooth = 0}. Default is \code{FALSE}.
#' @param const_coef A character vector containing the variable names of explanatory variables that enter with time-constant coefficients.
#' @param global_coef A character vector containing the variable names of explanatory variables whose coefficient is common to all cross-sectional units and therefore excluded from the fusion penalty (see Details). A variable appearing in both \code{const_coef} and \code{global_coef} obtains a global \emph{and} time-constant coefficient. Default is \code{NULL}.
#' @param ind_coef A character vector containing the variable names of explanatory variables whose coefficient is specific to each cross-sectional unit and therefore excluded from the fusion penalty (see Details). A variable appearing in both \code{const_coef} and \code{ind_coef} obtains an individual \emph{and} time-constant coefficient. Default is \code{NULL}.
#' @param min_group_frac The minimum group size as a fraction of \eqn{N}. If a group falls below this threshold, its members are assigned to the remaining groups according to the \emph{MSE}. Default is 0.05.
#' @param kappa A positive exponent used to obtain the adaptive penalty weights. Default is 2.
#' @param max_iter The maximum number of iterations for the \emph{ADMM} estimation algorithm. Default is \eqn{5*10^4}.
#' @param tol_convergence The tolerance limit for the stopping criterion of the iterative \emph{ADMM} estimation algorithm. Default is \eqn{1*10^{-10}}.
#' @param tol_group The tolerance for differences between individual spline coefficient vectors. Pairs whose Euclidean distance is below this threshold are linked; groups are formed by transitive closure (see Details). Default is \eqn{1*10^{-3}}.
#' @param rho The tuning parameter balancing the fit and complexity terms in the IC that determines \eqn{\lambda}. The default \eqn{\rho = 0.04 \frac{\log(NT)}{\sqrt{NT}}} follows Haimerl et al. (2026, sec. 3.3, eq. 3.1). Here \eqn{T} is the number of distinct retained time periods, including for an unbalanced panel. We recommend the default.
#' @param varrho The positive Lagrangian \emph{ADMM} penalty parameter. It controls numerical convergence without changing the objective. Default is 1.
#' @param verbose Logical. If \code{TRUE}, messages are shown. Default is \code{TRUE}.
#' @param parallel Logical. If \code{TRUE}, computation is parallelised across multiple cores. When \code{lambda} is a grid with more than two values, the search over \eqn{\lambda} is dispatched in parallel, with each penalty value fitted independently from a cold start; otherwise certain inner per-iteration operations of the \emph{ADMM} algorithm are parallelised via \emph{RcppParallel}. Results are numerically identical to the sequential path. A warning is issued when a memory estimate exceeds 4 GiB, including when \code{parallel = FALSE}. The estimate covers shared dense setup matrices and five pair-length vectors per fit; for a parallel grid search, it assumes all candidate fits run concurrently. Actual concurrency may be lower, and SVD workspaces and other allocations are excluded. The number of workers defaults to all logical cores and can be set via \code{RcppParallel::setThreadOptions()} or the \code{RCPP_PARALLEL_NUM_THREADS} environment variable. Default is \code{TRUE}.
#' @param ... Additional arguments.
#'
#' @details
#' Consider the grouped time-varying panel data model of Haimerl et al. (2026, sec. 2.1, eqs. 2.1--2.3)
#' \deqn{y_{it} = \gamma_i^0 + \bold{\beta}^{0\prime}_{i} (t/T) \bold{x}_{it} + \epsilon_{it}, \quad i = 1, \dots, N, \; t = 1, \dots, T,}
#' where \eqn{y_{it}} is the scalar dependent variable, \eqn{\gamma_i^0} is an individual fixed effect, \eqn{\bold{x}_{it}} is a \eqn{p \times 1} vector of explanatory variables, and \eqn{\epsilon_{it}} denotes a zero-mean error.
#' The \eqn{p}-dimensional coefficient vector \eqn{\bold{\beta}_{i}^0 (t/T)} contains smooth functions of time and follows the latent group pattern
#' \deqn{\bold{\beta}_i^0 \left(\frac{t}{T} \right) = \sum_{k = 1}^K \bold{\alpha}_k^0 \left( \frac{t}{T} \right) \bold{1} \{i \in G_k^0 \},}
#' with \eqn{\cup_{k = 1}^K G_k^0 = \{1, \dots, N\}}, \eqn{G_k^0 \cap G_j^0 = \emptyset}, and \eqn{\sup_{v \in [0,1]} \| \bold{\alpha}_k^0(v) - \bold{\alpha}_j^0(v) \| \neq 0} for any \eqn{k \neq j}, \eqn{k,j = 1, \dots, K}.
#' Estimation requires suitable regressor--error orthogonality and regularity conditions; see the paper's Section 3 and Appendix A. Dynamic specifications can retain Nickell bias; this function does not apply a time-varying bias correction (sec. 3.2).
#'
#' The time-varying coefficient functions are estimated as polynomial B-splines. To this end, let \eqn{\bold{b}(v)} denote a \eqn{M + d +1} vector of polynomial basis functions with the polynomial degree \eqn{d} and \eqn{M} interior knots.
#' The displays use the paper's \eqn{t/T} notation. The package places boundary knots at the first and last retained time indices, corresponding to \eqn{v = (t - 1)/(T - 1)}; finite-sample knot locations therefore differ from the paper's convention.
#' Then, \eqn{\bold{\beta}_i^0 (t/T)} is approximated by forming linear combinations of these basis functions \eqn{\bold{\beta}_i^0 (t/T) \approx \bold{\Pi}_i^{0 \prime} \bold{b} (t/T)}, where \eqn{\bold{\Pi}_i^{0}} is a \eqn{(M + d + 1) \times p} matrix of spline control points.
#'
#' To estimate \eqn{\bold{\Pi}_i^{0}}, we expand the explanatory variables in the spline basis, resulting in the \eqn{(M + d + 1)p \times 1} regressor vector \eqn{\bold{z}_{it} = \bold{x}_{it} \otimes \bold{b}(t/T)}. Subsequently, the DGP can be reformulated as
#' \deqn{y_{it} = \gamma_i^0 + \bold{\pi}_{i}^{0 \prime} \bold{z}_{it} + u_{it},}
#' where \eqn{\bold{\pi}_i^0 = \text{vec}(\bold{\Pi}_i^0)} and \eqn{u_{it} = \epsilon_{it} + \eta_{it}}. Here \eqn{\eta_{it} = [\bold{\beta}_i^0(t/T) - \bold{\Pi}_i^{0\prime}\bold{b}(t/T)]^\prime \bold{x}_{it}} is the sieve approximation error in the response equation (Haimerl et al., 2026, sec. 2.2, eqs. 2.4--2.5).
#'
#' Following Haimerl et al. (2026, sec. 2.2, eq. 2.6), \emph{FUSE-TIME} jointly estimates the functional coefficients and group structure by minimising the balanced-panel criterion
#' \deqn{F_{NT} (\bold{\pi}, \lambda) = \frac{1}{T} \sum^N_{i=1} \sum^{T}_{t=1}(\tilde{y}_{it} - \bold{\pi}_{i}^\prime \tilde{\bold{z}}_{it})^2 + \frac{\lambda}{N} \sum_{i = 1}^{N - 1} \sum_{j = i+1}^N \dot{\omega}_{ij} \| \bold{\pi}_i - \bold{\pi}_j \|_2}
#' with respect to \eqn{\bold{\pi} = (\bold{\pi}_1^\prime, \dots, \bold{\pi}_N^\prime)^\prime}. The within transformation \eqn{\tilde{a}_{it} = a_{it} - T^{-1} \sum^{T}_{t=1} a_{it}}, \eqn{a = \{y, \bold{z}\}}, removes the individual fixed effects \eqn{\gamma_i^0}. The adaptive weights are \eqn{\dot{\omega}_{ij} = \|\dot{\bold{\pi}}_i - \dot{\bold{\pi}}_j\|_2^{-\kappa}}, using preliminary unit-wise least squares estimates when \code{lambda_smooth = 0}.
#' The criterion is minimised using an alternating direction method of multipliers (\emph{ADMM}) algorithm (Haimerl et al., 2026, Supplement S3, Algorithm 1).
#'
#' Two individuals are linked if \eqn{\| \hat{\bold{\pi}}_i - \hat{\bold{\pi}}_j \|_2 < \epsilon_{\text{tol}}}, where \eqn{\epsilon_{\text{tol}}} is \code{tol_group}. Groups are the connected components of these links, so two members of a group need not be directly within the tolerance of each other (Haimerl et al., 2026, Supplement S3). Groups below \code{min_group_frac} are then merged into the remaining groups according to the MSE.
#'
#' Given the estimated group structure, post-Lasso estimates \eqn{\hat{\bold{\alpha}}^p_k (t/T) = \hat{\bold{\Xi}}^{p \prime}_k \bold{b}(t/T)} are obtained using group-wise least squares (Haimerl et al., 2026, sec. 2.2; see \code{\link{grouped_tv_plm}}). These shared post-Lasso coefficient functions are returned in \code{coefficients}.
#'
#' Setting \code{lambda_smooth} > 0 augments the criterion \eqn{F_{NT} (\bold{\pi}, \lambda)} with an O'Sullivan smoothness penalty (O'Sullivan 1986; Wand & Ormerod 2008) on each unit-specific coefficient function
#' \deqn{F_{NT} (\bold{\pi}, \lambda) + \frac{\lambda_s}{T} \sum_{i = 1}^N \bold{\pi}_i^\prime \bold{P} \bold{\pi}_i,}
#' where \eqn{\lambda_s =} \code{lambda_smooth}, \eqn{\bold{P} = \bold{I}_p \otimes \bold{\Omega}} (padded with zeros for time-constant coefficients, which remain unpenalised), and \eqn{\bold{\Omega} = \int_0^1 \bold{b}^{\prime \prime}(v) \bold{b}^{\prime \prime}(v)^\prime \, dv} is the exact curvature penalty matrix on the normalised time domain \eqn{v \in [0,1]} (see \code{\link{grouped_tv_plm}} for details on its construction and scale invariance).
#' The quadratic penalty is used in three stages: (i) the preliminary unit-wise estimates that determine the adaptive weights \eqn{\dot{\omega}_{ij}}, (ii) the first primal update of the \emph{ADMM} algorithm, whose system matrix becomes \eqn{\tilde{\bold{Z}}^\prime \tilde{\bold{Z}} + \bold{I}_N \otimes \lambda_s \bold{P} + \varrho \bold{\Delta}^\prime \bold{\Delta}} (the remaining \emph{ADMM} steps are unaffected), and (iii) the post-Lasso estimates, which coincide with \code{\link{grouped_tv_plm}} applied to the estimated group structure with the same \code{lambda_smooth} value.
#' The smoothness penalty is applied per unit, so a fused group of size \eqn{|G_k|} has a combined penalty of \eqn{|G_k| \lambda_s} within the \emph{ADMM}, whereas the post-Lasso stage (and \code{\link{grouped_tv_plm}}) applies \eqn{\lambda_s} once per group; the reported coefficients are the post-Lasso estimates. The IC uses the penalised post-Lasso fit and counts the nominal number of spline coefficients per group in its complexity term. As \code{lambda_smooth} \eqn{\to \infty}, all coefficient functions approach linear functions of \eqn{v}. The curvature penalty requires \eqn{d \geq 2}.
#' With \code{scale_smooth = TRUE}, each block of \eqn{\bold{P}} is weighted by the mean square of its regressor (see \code{\link{grouped_tv_plm}}). This makes the smoothness penalty invariant to the units of the regressors, but not the fusion penalty: the distances \eqn{\| \bold{\pi}_i - \bold{\pi}_j \|_2} and \code{tol_group} remain in coefficient units, so the estimated groups can still depend on them.
#'
#' Mixed global, group-specific and individual coefficients are discussed by Haimerl et al. (2026, Supplement S4.1), and mixed time-varying and time-constant coefficients in Supplement S4.2. The curvature penalties and effective degrees of freedom are package extensions whose asymptotic properties are not established in the paper.
#'
#' Variables named in \code{ind_coef} obtain a coefficient that is specific to each cross-sectional unit, \eqn{\bold{\psi}_i(t/T)}, instead of a group-specific one. The model becomes
#' \deqn{y_{it} = \gamma_i^0 + \bold{\beta}^{0 \prime}_{i} (t/T) \bold{x}_{it} + \bold{\psi}^{0 \prime}_{i} (t/T) \bold{r}_{it} + \epsilon_{it},}
#' where \eqn{\bold{r}_{it}} collects the individual regressors. The individual spline block uses the same curvature penalty as the grouped blocks, with \code{lambda_smooth} applied once per unit. The block is block-diagonal across units, so it is concentrated out first; \code{global_coef} may be supplied alongside it. At least one regressor must retain a grouped time-varying coefficient.
#'
#' An individual time-varying regressor that is time-invariant within a unit identifies only the \emph{shape} of \eqn{\bold{\psi}_i(t/T)}, since unit \eqn{i}'s fixed effect absorbs the level; such curves are centred. An individual time-varying intercept is allowed, but it cannot be combined with a grouped intercept, which it would absorb. There is one individual coefficient block per unit, estimated from that unit's observations; consistent estimation of individual curves requires a growing time dimension. The paper's baseline classification results are derived without this block.
#'
#' Variables named in \code{global_coef} obtain a coefficient that is common to all cross-sectional units, \eqn{\bold{\theta}(t/T)}, instead of a group-specific one. The model becomes
#' \deqn{y_{it} = \gamma_i^0 + \bold{\beta}^{0 \prime}_{i} (t/T) \bold{x}_{it} + \bold{\theta}^{0 \prime} (t/T) \bold{w}_{it} + \epsilon_{it},}
#' where \eqn{\bold{w}_{it}} collects the global regressors. At least one regressor must retain a grouped time-varying coefficient.
#' A global spline block can receive the same curvature penalty as the grouped blocks. For a regressor that is constant within each unit, the fixed effects absorb the level of its global coefficient function; only its \emph{shape} is identified. Unidentified constant-level combinations are removed before preliminary, ADMM and post-Lasso solves. For a regressor that varies within units, the level may be identified. Specifications in which the global coefficients are not identified at all, for instance a global intercept alongside a grouped intercept, result in an error.
#'
#' To select \eqn{\lambda}, pass a logarithmically spaced grid with a lower limit near 0 and an upper limit that yields a fully homogeneous panel. A BIC-type information criterion selects a value from the grid (Haimerl et al., 2026, sec. 3.3, eq. 3.1).
#'
#' Unbalanced panels are discussed by Haimerl et al. (2026, Supplement S4.3). The package demeans over each unit's observed periods and sums residual squares over observed rows, retaining the common \eqn{1/T} scaling above. Pooling and spline interpolation require sufficient information in the observed design. Group-specific coefficient functions are reported only between each group's earliest and latest observations, with \code{NA} outside that span.
#'
#' We refer to Haimerl et al. (2026) for more details on the baseline procedure.
#'
#' @examples
#' # Simulate a time-varying panel with a trend and a group pattern
#' set.seed(1)
#' sim <- sim_tv_DGP(N = 10, n_periods = 50, intercept = TRUE, p = 1)
#' df <- data.frame(y = c(sim$y))
#'
#' # Run FUSE-TIME
#' estim <- fuse_time(y ~ ., data = df, n_periods = 50, lambda = 10, parallel = FALSE)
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
#' @seealso \code{\link{pagfl}} for the static (time-invariant) counterpart, \code{\link{grouped_tv_plm}} for estimation given an observed group structure, and \code{\link{sim_tv_DGP}} for simulating a time-varying panel data set with a latent group structure.
#'
#' @return An object of class \code{fusetime} holding
#' \item{\code{model}}{a \code{data.frame} containing the dependent and explanatory variables as well as cross-sectional and time indices,}
#' \item{\code{coefficients}}{Let \eqn{p^{(1)}} denote the number of grouped time-varying coefficients and \eqn{p^{(2)}} the number of grouped time-constant parameters. A \code{list} holding (i) a \eqn{T \times p^{(1)} \times \hat{K}} array of the post-Lasso group-specific functional coefficients and (ii) a \eqn{\hat{K} \times p^{(2)}} matrix of time-constant post-Lasso estimates. If \code{global_coef} is supplied, the \code{list} additionally holds (iii) a \eqn{T \times p^{(3)}} matrix of the global functional coefficients and (iv) a \eqn{1 \times p^{(4)}} matrix of global time-constant estimates, for the \eqn{p^{(3)}} global time-varying and \eqn{p^{(4)}} global time-constant regressors. If \code{ind_coef} is supplied, \code{tv_ind} and \code{const_ind} contain a \eqn{T \times q_{\mathrm{TV}} \times N} array and an \eqn{N \times q_{\mathrm{C}}} matrix for the individual time-varying and time-constant regressors, respectively; absent blocks are omitted.}
#' \item{\code{groups}}{a \code{list} containing (i) the total number of groups \eqn{\hat{K}} and (ii) a vector of estimated group memberships \eqn{(\hat{g}_1, \dots, \hat{g}_N)}, where \eqn{\hat{g}_i = k} if \eqn{i} is assigned to group \eqn{k},}
#' \item{\code{residuals}}{a vector of residuals of the demeaned model,}
#' \item{\code{fitted}}{a vector of fitted values on the original outcome scale, including the unit means removed by the within transformation,}
#' \item{\code{args}}{a \code{list} of additional arguments,}
#' \item{\code{IC}}{a \code{list} containing (i) the value of the IC, (ii) the employed tuning parameter \eqn{\lambda}, (iii) the \emph{MSE}, and (iv) \code{lambda_grid}, a matrix reporting \eqn{\lambda}, the IC, the \emph{MSE}, and the implied number of groups for each candidate \eqn{\lambda}, with the selected \eqn{\lambda} marked by an asterisk,}
#' \item{\code{edf}}{a vector of effective degrees of freedom added by each grouped block after the individual smoother in the penalised post-Lasso fit. Only present if \code{lambda_smooth} > 0,}
#' \item{\code{edf_global}}{the effective degrees of freedom added by the global block after the individual and grouped smoothers. Only present if \code{global_coef} is supplied and \code{lambda_smooth} > 0,}
#' \item{\code{edf_ind}}{a named vector of individual smoother degrees of freedom, one per unit. Only present if \code{ind_coef} is supplied and \code{lambda_smooth} > 0. Its sum, plus the grouped and global contributions when present, is the joint model EDF excluding fixed effects. IC and residual degrees of freedom retain nominal coefficient counts,}
#' \item{\code{convergence}}{a \code{list} containing (i) a logical variable indicating if convergence was achieved and (ii) the number of executed \emph{ADMM} algorithm iterations,}
#' \item{\code{call}}{the function call.}
#'
#' An object of class \code{fusetime} has \code{print}, \code{summary}, \code{fitted}, \code{residuals}, \code{formula}, \code{df.residual}, and \code{coef} S3 methods.
#' @export
fuse_time <- function(formula, data, index = NULL, n_periods = NULL, lambda, d = 3, M = floor(length(y)^(1 / 7) - log(p)), lambda_smooth = 0, scale_smooth = FALSE, min_group_frac = .05,
                      const_coef = NULL, global_coef = NULL, ind_coef = NULL, kappa = 2, max_iter = 5e4, tol_convergence = 1e-10, tol_group = 1e-3,
                      rho = .04 * log(N * n_periods) / sqrt(N * n_periods), varrho = 1, verbose = TRUE, parallel = TRUE, ...) {
  #------------------------------#
  #### Preliminaries          ####
  #------------------------------#

  if (is.null(min_group_frac)) min_group_frac <- 0
  formula <- stats::as.formula(formula)
  prelim_checks(formula, data,
    index = index, n_periods = n_periods, const_coef = const_coef, global_coef = global_coef, ind_coef = ind_coef, verbose = verbose, min_group_frac = min_group_frac,
    max_iter = max_iter, kappa = kappa, tol_group = tol_group, tol_convergence = tol_convergence
  )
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

  second_checks(
    y = y, X = X, p = p, min_group_frac = min_group_frac,
    verbose = verbose, dyn = TRUE, d = d, M = M, rho = rho, varrho = varrho, lambda_smooth = lambda_smooth, scale_smooth = scale_smooth, global_coef = global_coef, ind_coef = ind_coef
  )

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
  #### Iterate over lambda    ####
  #------------------------------#

  # Outer parallelism (parallelFor over the lambda grid) is engaged inside
  # the C++ routine when parallel=TRUE and length(lambda) > 2. Pin BLAS
  # threads to 1 to avoid oversubscription on OpenBLAS / MKL. No-op on
  # reference BLAS.
  if (isTRUE(parallel) && length(lambda) > 2) {
    old_blas <- tryCatch(RhpcBLASctl::blas_get_num_procs(), error = function(e) NA_integer_)
    if (!is.na(old_blas) && old_blas > 1L) {
      RhpcBLASctl::blas_set_num_threads(1L)
      on.exit(RhpcBLASctl::blas_set_num_threads(old_blas), add = TRUE)
    }
  }

  # The primal matrix and its pseudoinverse are shared across lambda fits.
  # Five pair-length vectors per fit illustrate additional working memory;
  # the actual worker count can be below the grid length.
  p_star_est <- p * (M + d + 1L) + p_const
  setup_gib <- 16 * (as.double(N) * p_star_est)^2 / 1024^3
  pair_fit_gib <- 40 * choose(N, 2) * p_star_est / 1024^3
  max_fits <- if (isTRUE(parallel) && length(lambda) > 2L) length(lambda) else 1L
  if (setup_gib + pair_fit_gib * max_fits > 4) {
    warning(sprintf(
      "FUSE-TIME memory planning: shared dense setup matrices require about %.1f GiB; five pair-length vectors per fit illustrate another %.1f GiB per fit, or up to %.1f GiB across %d simultaneous lambda fits. Actual concurrency may be lower; SVD workspaces and other allocations are excluded. Reduce N or basis size, or limit RcppParallel threads for parallel fits.",
      setup_gib, pair_fit_gib, pair_fit_gib * max_fits, max_fits))
  }

  # Run the algorithm
  lambdaList <- fuse_time_routine(
    y = y, X = X, X_const = X_const, X_global = X_global, X_global_const = X_global_const,
    X_ind = X_ind, X_ind_const = X_ind_const, d = d, M = M,
    i_index = i_index, t_index = t_index, N = N, p_const = p_const, p_global = p_global, p_global_const = p_global_const,
    p_ind = p_ind, p_ind_const = p_ind_const, ind_names = as.character(c(i_tv, ic_const)),
    i_labels = as.character(unique(i_index_labs)),
    lambda_vec = lambda, kappa = kappa,
    min_group_frac = min_group_frac, max_iter = max_iter, tol_convergence = tol_convergence, tol_group = tol_group,
    varrho = varrho, rho = rho, parallel = parallel, verbose = verbose,
    penalty_mat = penalty_mat, penalty_mat_global = penalty_mat_global, penalty_mat_ind = penalty_mat_ind,
    compact = length(lambda) > 1L
  )
  # Estimate fixed effects
  fe_vec <- getFE(y = y, i_index = i_index, N = N, method = "PLS")

  # Pick the estimation result with the lowest IC
  indx <- which.min(lapply(lambdaList, function(x) x$IC$IC))
  out <- lambdaList[[indx]]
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
  # Attach the effective degrees of freedom of the penalized post-Lasso estimator
  if (lambda_smooth > 0) {
    names(edf_vec) <- paste("Group", seq_len(out$groups$n_groups))
    out$edf <- edf_vec
    # Net dof the global block adds, beyond what the group smoothers already absorb.
    # Report all smoother contributions under the same positive-smoothing gate.
    if (p_global + p_global_const > 0) out$edf_global <- edf_global
    if (p_ind + p_ind_const > 0) out$edf_ind <- stats::setNames(edf_ind, as.character(unique(i_index_labs)))
  }
  out$args <- list(
    formula = formula, labs = list(i = i_index_labs, t = t_index_labs, index = index), d = d, M = M, lambda_smooth = lambda_smooth, scale_smooth = scale_smooth, min_group_frac = min_group_frac,
    kappa = kappa, rho = rho, max_iter = max_iter, tol_group = tol_group, varrho = varrho
  )
  # Rebuilt rather than patched, so the element order matches `pagfl()` exactly:
  # `fuse_time_output()` drops the `lambda = NULL` placeholder, which would otherwise
  # leave `lambda` appended after `msr`
  out$IC <- list(IC = out$IC$IC, lambda = lambda[indx], msr = out$IC$msr, lambda_grid = ic_grid(lambdaList, lambda, indx))
  out$call <- match.call()

  class(out) <- "fusetime"
  return(out)
}


#' @export
#' @rdname fuse_time
tv_pagfl <- function(formula, data, index = NULL, n_periods = NULL, lambda, d = 3, M, min_group_frac = .05,
                     const_coef = NULL, kappa = 2, max_iter = 5e4, tol_convergence = 1e-10, tol_group = 1e-3,
                     rho, varrho = 1, verbose = TRUE, parallel = TRUE, ...) {
  lifecycle::deprecate_warn(when = "1.1.4", what = "tv_pagfl()", with = "fuse_time()")
  fuse_time(
    formula = formula, data = data, index = index, n_periods = n_periods, lambda = lambda, d = d, M = M, min_group_frac = min_group_frac,
    const_coef = const_coef, kappa = kappa, max_iter = max_iter, tol_convergence = tol_convergence, tol_group = tol_group,
    rho = rho, varrho = varrho, verbose = verbose, parallel = parallel, ...
  )
}
