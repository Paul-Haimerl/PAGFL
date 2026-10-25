fuse_time_output <- function(out, fe_vec, p, p_const, n_periods, d, M, coef_rownames, regressor_names, const_coef, index, i_index, i_index_labs, t_index, model_data,
                             theta_hat = NULL, p_global = 0, p_global_const = 0, global_names = NULL, global_const_names = NULL, global_demean = NULL,
                             psi_hat = NULL, p_ind = 0, p_ind_const = 0, ind_names = NULL, ind_const_names = NULL, unit_labels = NULL, ind_demean = NULL) {
  # Add FE to the estimated values
  fitted <- c(out$IC$fitted + fe_vec)
  # Prep the functional coefficients
  coef_raw <- out$estimOutput$alpha_hat
  # In case of time-constant regressors, separate them from the spline coefficients
  if (p_const > 0) {
    indx_p_c <- (ncol(coef_raw) - p_const + 1):ncol(coef_raw)
    alpha_const <- coef_raw[, indx_p_c, drop = FALSE]
    alpha_hat <- coef_raw[, seq_len(p * (M + d + 1)), drop = FALSE]
  } else {
    alpha_hat <- coef_raw
    alpha_const <- NULL
  }
  B <- bspline_system(1:n_periods, d, seq(1, n_periods, length.out = M + 2), TRUE)

  # Transform the spline coefficients to time-varying functional coefficients
  alpha_mat <- if (p > 0) {
    getTVAlpha(xi = alpha_hat, K_hat = out$estimOutput$K_hat, p = p, n_periods = n_periods, B = B)
  } else {
    array(numeric(0), dim = c(n_periods, 0L, out$estimOutput$K_hat))
  }
  # Attach names to the output
  dimnames(alpha_mat) <- list(coef_rownames, regressor_names, paste0("Group ", 1:out$estimOutput$K_hat))
  # length(), not is.null(): the four-way role split yields character(0) when every
  # `const_coef` name is also global, and alpha_const is NULL in that case
  if (length(const_coef) > 0) {
    dimnames(alpha_const) <- list(paste0("Group ", 1:out$estimOutput$K_hat), const_coef)
  }
  out$estimOutput$groups_hat <- c(out$estimOutput$groups_hat)
  names(out$estimOutput$groups_hat) <- unique(i_index_labs)
  # Omit estimates at the beginning and end of the observational period without support
  if (!is.null(index) && p > 0) {
    alpha_hat_star <- delete_missing_t(
      i_index = i_index, t_index = t_index, K_hat = out$estimOutput$K_hat, groups_hat = out$estimOutput$groups_hat,
      alpha_hat = alpha_mat
    )
    dimnames(alpha_hat_star) <- dimnames(alpha_mat)
    alpha_mat <- alpha_hat_star
  }
  # De-mean a trend, if present
  if ("(Intercept)" %in% regressor_names) {
    trend_vec <- c(alpha_mat[, which(regressor_names == "(Intercept)"), ])
    trend_vec <- demeanIndVec(trend_vec, N = out$estimOutput$K_hat, i_index = rep(1:out$estimOutput$K_hat, each = n_periods))
    alpha_mat[, which(regressor_names == "(Intercept)"), ] <- array(trend_vec, dim = c(n_periods, 1, out$estimOutput$K_hat))
  }

  # Split the global block off theta. Same column convention as the grouped block:
  # [w_1 * b', ..., w_p3 * b', X_global_const], so the constant part comes last
  tv_global <- const_global <- NULL
  if (!is.null(theta_hat) && length(theta_hat) > 0) {
    J <- M + d + 1
    if (p_global > 0) {
      tv_global <- B %*% matrix(theta_hat[seq_len(J * p_global)], nrow = J)
      dimnames(tv_global) <- list(coef_rownames, global_names)
      # A global time-varying regressor that is time-invariant within units identifies
      # only the SHAPE of theta(v): its level enters as a unit-specific constant that
      # the fixed effects absorb. Centre those curves, as the grouped intercept is
      if (any(global_demean)) {
        for (j in which(global_demean)) tv_global[, j] <- tv_global[, j] - mean(tv_global[, j])
      }
    }
    if (p_global_const > 0) {
      const_global <- matrix(theta_hat[J * p_global + seq_len(p_global_const)], nrow = 1)
      dimnames(const_global) <- list("Global", global_const_names)
    }
  }
  # Split the individual block off psi. Same column convention as the grouped and global
  # blocks: [w_1 * b', ..., w_p5 * b', X_ind_const], so the constant part comes last.
  # psi arrives one ROW per unit, in `unit_labels` order
  tv_ind <- const_ind <- NULL
  if (!is.null(psi_hat) && length(psi_hat) > 0) {
    J <- M + d + 1
    Psi <- as.matrix(psi_hat)
    if (p_ind > 0) {
      tv_ind <- array(NA_real_, dim = c(n_periods, p_ind, nrow(Psi)))
      for (i in seq_len(nrow(Psi))) {
        tv_ind[, , i] <- B %*% matrix(Psi[i, seq_len(J * p_ind)], nrow = J)
      }
      dimnames(tv_ind) <- list(coef_rownames, ind_names, unit_labels)
      # beta_i(v) is supported only on unit i's OWN observed periods. delete_missing_t
      # blanks the grouped block by group; the individual block is blanked per unit, which
      # is tighter, or an unbalanced panel silently reports extrapolated curves.
      # BEFORE the centring below, never after: outside its support the B-spline
      # extrapolates and diverges, so a mean taken over the full window would shift the
      # curve by an arbitrary amount -- and only for the short units, leaving the
      # normalisation inconsistent within one fit. The grouped path blanks first too
      if (!is.null(index)) {
        for (i in seq_len(nrow(Psi))) {
          t_i <- t_index[i_index == i]
          if (length(t_i) > 0) {
            keep <- seq_len(n_periods) >= min(t_i) & seq_len(n_periods) <= max(t_i)
            tv_ind[!keep, , i] <- NA_real_
          }
        }
      }
      # An individual time-varying regressor that is time-invariant within unit i
      # identifies only the SHAPE of beta_i(v) for that unit: the level enters as a
      # constant that unit i's own fixed effect absorbs. Centre those curves, exactly as
      # the global ones are. This is what makes an idiosyncratic intercept meaningful
      if (!is.null(ind_demean) && any(ind_demean)) {
        for (j in seq_len(p_ind)) {
          for (i in which(ind_demean[j, ])) {
            tv_ind[, j, i] <- tv_ind[, j, i] - mean(tv_ind[, j, i], na.rm = TRUE)
          }
        }
      }
    }
    if (p_ind_const > 0) {
      const_ind <- Psi[, J * p_ind + seq_len(p_ind_const), drop = FALSE]
      dimnames(const_ind) <- list(unit_labels, ind_const_names)
    }
  }
  coefs <- list(tv = alpha_mat, const = alpha_const)
  # Appended only when actually used, so `global_coef = NULL` leaves the object as it was
  if (!is.null(tv_global)) coefs$tv_global <- tv_global
  if (!is.null(const_global)) coefs$const_global <- const_global
  if (!is.null(tv_ind)) coefs$tv_ind <- tv_ind
  if (!is.null(const_ind)) coefs$const_ind <- const_ind

  # Output
  out <- list(
    model = as.data.frame(model_data), coefficients = coefs, groups = list(n_groups = out$estimOutput$K_hat, groups = out$estimOutput$groups_hat), residuals = c(out$IC$resid), fitted = fitted,
    args = list(), IC = list(IC = out$IC$IC, lambda = NULL, msr = out$IC$msr), convergence = list(convergence = out$estimOutput$convergence, iter = out$estimOutput$iter), call = list()
  )
  return(out)
}

# Per-lambda IC path. One row per candidate lambda, sorted ascending, with the
# selected lambda starred. `lambdaList[[l]]` corresponds to `lambda[l]` on both
# the serial and the parallel C++ path, which is what makes the cbind valid.
ic_grid <- function(lambdaList, lambda, indx) {
  grid <- cbind(
    lambda = lambda,
    IC = vapply(lambdaList, function(x) x$IC$IC, numeric(1)),
    msr = vapply(lambdaList, function(x) x$IC$msr, numeric(1)),
    K = vapply(lambdaList, function(x) as.numeric(x$estimOutput$K_hat), numeric(1))
  )
  ord <- order(lambda)
  # drop = FALSE keeps a single lambda a 1 x 4 matrix rather than a vector
  grid <- grid[ord, , drop = FALSE]
  # Star the row that was the winner BEFORE sorting, so it always marks the
  # returned fit -- including under an IC tie, where which.min takes the first
  rownames(grid) <- ifelse(ord == indx, "*", "")
  grid
}

# Gauss-Legendre nodes and weights on [-1, 1] via Golub-Welsch (base eigen only)
gauss_legendre <- function(n) {
  if (n == 1) {
    return(list(nodes = 0, weights = 2))
  }
  k <- seq_len(n - 1)
  b <- k / sqrt(4 * k^2 - 1)
  J_mat <- matrix(0, n, n)
  J_mat[cbind(k, k + 1)] <- b
  J_mat[cbind(k + 1, k)] <- b
  e <- eigen(J_mat, symmetric = TRUE)
  idx <- order(e$values)
  list(nodes = e$values[idx], weights = 2 * e$vectors[1, idx]^2)
}

# Exact O'Sullivan penalty matrix Omega = int_0^1 b''(v) b''(v)' dv on the clamped
# B-spline basis with M interior knots and degree d over [0, 1]. The estimation basis
# on the raw time index 1..T (bspline_system with knots linspace(1, T, M + 2)) is the
# affine image of this basis, so the spline coefficients xi are identical and Omega
# applies directly. Constructing Omega on [0, 1] instead of 1..T keeps the penalty
# scale invariant to T (the raw-index Gram matrix carries a (T-1)^-3 factor)
osullivan_penalty <- function(d, M) {
  J <- M + d + 1
  breaks <- seq(0, 1, length.out = M + 2)
  knots_full <- c(rep(0, d + 1), breaks[-c(1, M + 2)], rep(1, d + 1))
  # The entries of b''(v) b''(v)' are piecewise polynomials of degree 2 * (d - 2),
  # so d - 1 Gauss-Legendre points per inter-knot interval integrate exactly
  gl <- gauss_legendre(d - 1)
  Omega <- matrix(0, J, J)
  for (l in seq_len(M + 1)) {
    h <- (breaks[l + 1] - breaks[l]) / 2
    x <- breaks[l] + h * (gl$nodes + 1)
    B_pp <- splines::splineDesign(knots = knots_full, x = x, ord = d + 1, derivs = rep(2L, length(x)), outer.ok = FALSE)
    Omega <- Omega + h * crossprod(sqrt(gl$weights) * B_pp)
  }
  (Omega + t(Omega)) / 2
}

# Assemble the p_star x p_star penalty lambda * blkdiag(diag(weights) (x) Omega, 0_{p_const}),
# matching the column order of Z = [x_1 * b', ..., x_p * b', X_const]
assemble_penalty_mat <- function(Omega, lambda_smooth, p, p_const, weights = rep(1, p)) {
  J <- ncol(Omega)
  p_star <- J * p + p_const
  penalty_mat <- matrix(0, p_star, p_star)
  penalty_mat[seq_len(J * p), seq_len(J * p)] <- lambda_smooth * kronecker(diag(weights, nrow = p), Omega)
  penalty_mat
}

# Curvature weights for `scale_smooth`: each time-varying regressor's mean square over
# the retained rows (Chiang 2005, eq. 2.1). Unit weights otherwise
smooth_weights <- function(X, p, scale_smooth) {
  if (!scale_smooth || p == 0) return(rep(1, p))
  w <- colMeans(X^2)
  bad <- !is.finite(w) | w <= 0
  if (any(bad)) {
    stop("Mean square of ", paste(colnames(X)[bad], collapse = ", "), " is not a positive finite number; rescale it or set `scale_smooth = FALSE`\n")
  }
  w
}

# Package the global block of a static fit as a 1 x q matrix. NULL when there is no global
# block, so `global_coef = NULL` leaves the returned object exactly as it was
global_coef_mat <- function(theta_hat, global_names) {
  if (length(global_names) == 0 || length(theta_hat) == 0) {
    return(NULL)
  }
  matrix(c(theta_hat), nrow = 1, dimnames = list("Global", global_names))
}

# Package the individual block of a static fit as an N x q matrix. NULL when there is no
# individual block, so `ind_coef = NULL` leaves the returned object exactly as it was.
# `psi_hat` arrives already transposed from the backend, one ROW per unit, in the order of
# `unit_labels` -- every downstream join is by name, never by position
ind_coef_mat <- function(psi_hat, ind_names, unit_labels) {
  if (length(ind_names) == 0 || length(psi_hat) == 0) {
    return(NULL)
  }
  psi <- as.matrix(psi_hat)
  dimnames(psi) <- list(unit_labels, ind_names)
  psi
}
