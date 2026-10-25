prelim_checks <- function(formula, data, Z = NULL, index = NULL, n_periods = NULL, method = "PLS", const_coef = NULL, global_coef = NULL, ind_coef = NULL, verbose, min_group_frac = NULL, max_iter = NULL, kappa = NULL, tol_group = NULL, tol_convergence = NULL) {
  const_vec <- c(max_iter, kappa, tol_group, tol_convergence)
  if (any(const_vec <= 0)) stop(paste(c("`max_iter`", "`kappa`", "`tol_group`", "`tol_convergence`")[const_vec <= 0], collapse = ", "), " must be bigger than zero.\n")
  for (nm in c("const_coef", "global_coef", "ind_coef")) {
    v <- get(nm)
    if (is.null(v)) next
    if (!is.character(v)) stop("`", nm, "` must be a character vector of variable names\n")
    if (anyNA(v)) stop("`", nm, "` must not contain NA\n")
    if (anyDuplicated(v)) stop("`", nm, "` must not contain duplicated names\n")
  }
  # A coefficient is either common to every unit or specific to each; it cannot be both
  overlap <- intersect(global_coef, ind_coef)
  if (length(overlap) > 0) {
    stop(paste(overlap, collapse = ", "), " cannot be both `global_coef` and `ind_coef`\n")
  }
  if (is.null(n_periods) & is.null(index)) stop("Either supply cross-sectional and time index variables or in case of a balanced and ordered panel data set, the number of time periods `n_periods`\n")
  if (!is.null(n_periods) & !is.null(index) & verbose) warning("Both index variables and `n_periods` are supplied. `n_periods` is ignored\n")
  if (is.null(n_periods)) {
    if (!all(index %in% colnames(data))) stop(paste(index[!(index %in% colnames(data))], "is not part of `data`\n"))
    if (length(index) != 2 | !is.character(index)) stop("Please supply a character vector holding two strings as `index`\n")
    if (any(index %in% all.vars(formula[[2]]))) stop("Index variables are used as the dependent variable\n")
    if (any(index %in% all.vars(formula[[3]]))) stop("Index variables are used as the explanatory variables\n")
  } else {
    if (any(is.na(data))) stop(paste(deparse(substitute(data)), "contains missing values. In order to work with unbalanced panel data sets, supply cross-sectional and temporal index variables"), "\n")
  }
  if (!(all.vars(formula[[2]]) %in% colnames(data))) stop(paste(all.vars(formula[[2]]), "not present in", deparse(substitute(data))), "\n")
  if (all.vars(formula[[2]]) %in% all.vars(formula[[3]])) stop("The dependent variable is also passed as a regressor\n")
  if (is.null(min_group_frac)) min_group_frac <- 0
  if (min_group_frac > 1 | min_group_frac < 0) stop("Provide a min_group_frac between 0 and 1\n")
  if (min_group_frac >= .4 & verbose) warning("Large min_group_frac values may lead to all groups falling below the group cardinality threshold, in which case the hierarchical clustering algorithm cannot be employed\n")
}


second_checks <- function(y, X, method = NULL, Z = NULL, p, min_group_frac = NULL, verbose, dyn, d = NULL, M = NULL, rho, varrho = NULL, lambda_smooth = NULL, scale_smooth = NULL, X_global = NULL, global_coef = NULL, X_ind = NULL, ind_coef = NULL, oracle_tv = FALSE, p_const = 0, p_other_tv = 0) {
  const_vec <- c(rho, varrho)
  if (any(const_vec <= 0)) stop(paste(c("`rho`", "`varrho`")[const_vec <= 0], collapse = ", "), " must be greater than zero\n")
  if (is.character(y)) stop("Pass a numerical dependent variable\n")
  # `p` counts the GROUPED regressors only. Declaring every regressor `global_coef` or
  # `ind_coef` leaves nothing for the group structure to be estimated from, so say that
  # rather than claiming that no regressor was supplied. This runs before checksDyn, so it
  # owns both messages
  if (p == 0 && !(oracle_tv && p_const > 0 && p_other_tv > 0)) {
    if (length(global_coef) > 0 || length(ind_coef) > 0) {
      arg <- paste(c("`global_coef`", "`ind_coef`")[c(length(global_coef) > 0, length(ind_coef) > 0)], collapse = " or ")
      stop(if (dyn) {
        paste0("At least one coefficient must be both time-varying and group-specific. Remove a variable from ", arg, " or from `const_coef`\n")
      } else {
        paste0("At least one explanatory variable must keep a group-specific coefficient. Remove a variable from ", arg, "\n")
      })
    }
    stop("No explanatory variable is supplied\n")
  }
  if (dyn) {
    checksDyn(d = d, p = if (oracle_tv) p + p_other_tv else p, lambda_smooth = lambda_smooth, scale_smooth = scale_smooth)
  } else {
    checksStat(X, method, Z, p, verbose, X_global = X_global, global_coef = global_coef, X_ind = X_ind, ind_coef = ind_coef)
  }
}

# Checks for the static PAGFL
checksStat <- function(X, method, Z, p, verbose, X_global = NULL, global_coef = NULL, X_ind = NULL, ind_coef = NULL) {
  # Global and individual regressors obey the same rule; without this a globally-constant
  # column would bypass it and only surface as a collinearity error from the backend.
  # Only bind when a block is actually present: an empty block arrives as the
  # 1x1 matrix() sentinel the backend expects, which cbind() would refuse
  Xs <- X
  if (length(global_coef) > 0) Xs <- cbind(Xs, X_global)
  if (length(ind_coef) > 0) Xs <- cbind(Xs, X_ind)
  sd_vec <- apply(Xs, 2, stats::sd)
  if (any(sd_vec == 0)) stop("There must not be an intercept or any time-invariant explanatory variables\n")
  if (method == "PGMM") {
    # The blocks are concentrated out of a least squares criterion; the GMM objective
    # would need its own derivation and its own rank condition on Q'Z
    if (length(ind_coef) > 0) stop("`ind_coef` is only supported for `method = \"PLS\"`\n")
    if (length(global_coef) > 0) stop("`global_coef` is only supported for `method = \"PLS\"`\n")
    if (ncol(Z) < p) stop(paste("Provide at least p =", p, "exogenous instruments `Z`"), "\n")
    if (nrow(Z) != nrow(X)) stop("The number of time periods of the instrument matrix `Z` does not match the remaining data\n")
  }
}

# Checks for the dynamic PAGFL
checksDyn <- function(d, p, lambda_smooth = NULL, scale_smooth = NULL) {
  if (any(d <= 0)) stop("`d` must be a positive numerical value\n")
  if (p == 0) stop("At least one coefficient must be time-varying. If all coefficients are time-constant, use pagfl() instead\n")
  if (!is.null(lambda_smooth)) {
    if (!is.numeric(lambda_smooth) || length(lambda_smooth) != 1 || !is.finite(lambda_smooth) || lambda_smooth < 0) {
      stop("`lambda_smooth` must be a single finite numeric value >= 0\n")
    }
    if (lambda_smooth > 0 && d < 2) {
      stop("`lambda_smooth` > 0 requires B-splines of degree `d` >= 2, since the smoothness penalty is constructed from the integrated squared second derivative of the coefficient functions. Increase `d` or set `lambda_smooth = 0`\n")
    }
  }
  if (!is.null(scale_smooth) && !isTRUE(scale_smooth) && !isFALSE(scale_smooth)) stop("`scale_smooth` must be TRUE or FALSE\n")
}

# Checks for simulating data
simChecks <- function(dyn, N, n_groups, group_proportions, error_spec = "iid", alpha_0 = NULL, dyn_panel = FALSE, q = NULL, p, locations = NULL, scales = NULL, polynomial_coef = NULL, d = NULL, dynamic, intercept = FALSE) {
  if (N < n_groups) stop("Number of groups cannot exceed number of observations\n")
  if (p == 0) stop("Include at least one explanatory variable\n")
  if (!is.null(group_proportions)) {
    if (n_groups != length(group_proportions)) stop("Number of groups and group proportions are of different length\n")
    if (sum(group_proportions) != 1) stop("Group proportions must sum to 1\n")
  }
  if (!is.null(alpha_0)) {
    if (nrow(alpha_0) != n_groups) stop(paste("There are", n_groups, "groups, but only", nrow(alpha_0), "parameter vectors provided"), "\n")
    if (dyn_panel) if (any(abs(alpha_0[, 1]) >= 1)) stop("The AR parameters must be lower than 1 in absolute value\n")
    if (ncol(alpha_0) != p) stop(paste("There are", ncol(alpha_0), "group-specific parameters provided, but p =", p, "are required"), "\n")
  }
  if (!is.null(q)) {
    if (q < p) stop("There must be at least q = p instruments\n")
  }
  if (dyn) {
    if (!is.null(locations)) {
      if (!is.matrix(locations) | all(dim(locations) != c(p, n_groups))) stop("`locations` must be a matrix with p rows and one column per group\n")
    }
    if (!is.null(scales)) {
      if (!is.matrix(scales) | all(dim(scales) != c(p, n_groups))) stop("`scales` must be a matrix with p rows and one column per group\n")
    }
    if (!is.null(polynomial_coef)) {
      if (!is.array(polynomial_coef) | any(dim(polynomial_coef) != c(p, d, n_groups))) stop("`polynomial_coef` must be an array with p rows, d columns and one plane per group\n")
    }
    if (p < 2 & intercept & dynamic) warning("`p = 1` but both an intercept and a dynamic AR coefficient are specified\n")
  }
}
