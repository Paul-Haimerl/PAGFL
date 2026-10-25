#' @name grouped_plm
#' @param x An object of class \code{gplm}.
#' @method print gplm
#' @export
print.gplm <- function(x, ...) {
  cat(paste("Groups:", x$groups$n_groups), "\n")
  cat("\nCall:\n")
  print(x$call)
  cat("\nCoefficients:\n")
  print(round(x$coefficients, 5))
}

#' @name grouped_plm
#' @param x An object of class \code{gplm}.
#' @method formula gplm
#' @export
formula.gplm <- function(x, ...) {
  x$args$formula
}

#' @name grouped_plm
#' @param object An object of class \code{gplm}.
#' @method df.residual gplm
#' @export
df.residual.gplm <- function(object, ...) {
  # The global coefficients are common to all units, so they are subtracted once; the
  # individual coefficients are one set per unit, so they are subtracted N times
  N <- length(unique(object$args$labs$i))
  length(object$args$labs$t) - N - ncol(object$coefficients) * object$groups$n_groups - static_global_dim(object) - N * static_ind_dim(object)
}

#' @name grouped_plm
#' @param object An object of class \code{gplm}.
#' @method summary gplm
#' @export
summary.gplm <- function(object, ...) {
  # intersect(), not a plain subset: indexing a list by a name it does not carry yields an
  # element named NA, which `$` cannot address and `x$name <- NULL` cannot remove, so the
  # absent blocks would silently linger as NA-named slots in names(summary(x))
  keep <- c("call", "residuals", "coefficients", "coefficients_global", "coefficients_ind", "groups", "IC", "convergence", "args", "model")
  tmp <- object[intersect(keep, names(object))]
  # The global block is estimated once for the whole panel, so it is charged once; the
  # individual block holds one coefficient vector per unit
  N <- length(unique(object$args$labs$i))
  k <- ncol(tmp$coefficients) + static_global_dim(object) + N * static_ind_dim(object)
  i_index <- as.numeric(factor(object$args$labs$i))
  measures_vec <- fitMeasures(
    N = N, k = k, y = object$model[[1]], i_index = i_index,
    method = object$args$method, msr = tmp$IC$msr
  )
  out <- c(tmp, r.df = round(measures_vec[1]), r.squared = measures_vec[2], adj.r.squared = measures_vec[3], r.se = measures_vec[4], msr = tmp$IC$msr)
  class(out) <- "summary.gplm"
  return(out)
}

#' @export
print.summary.gplm <- function(x, ...) {
  cat("Call:\n")
  print(x$call)
  unique_i <- unique(x$args$labs$i)
  N <- length(unique_i)
  n_periods <- length(unique(x$args$labs$t))
  lab_mat <- cbind(i = x$args$labs$i, t = x$args$labs$t)
  min_max_t <- stats::quantile(sapply(unique_i, function(i) length(lab_mat[lab_mat[, 1] == i, 2])), probs = c(0, 1))
  if (min_max_t[1] == min_max_t[2]) {
    balanced <- "Balanced"
    t_range <- min_max_t[2]
  } else {
    balanced <- "Unbalanced"
    t_range <- paste0(min_max_t, collapse = "-")
  }
  cat(paste0("\n", balanced, " panel: N = ", N, ", T = ", t_range, ", obs = ", length(x$residuals), "\n"))
  cat("\nInformation criterion: ")
  cat(round(c(x$IC$IC), 5), "\n")
  cat("\nResiduals:\n")
  resid_vec <- x$residuals
  quantile_vec <- round(stats::quantile(resid_vec, probs = c(0, .25, .5, .75, 1)), 5)
  names(quantile_vec) <- c("Min", "1Q", "Median", "3Q", "Max")
  print(quantile_vec)
  if (x$groups$n_groups > 1) {
    cat(paste0("\n", x$groups$n_groups), "groups:\n")
    print(x$groups$groups)
  } else {
    cat("\n1 group\n")
  }
  cat("\nCoefficients:\n ")
  print(round(x$coefficients, 5))
  if (!is.null(x$coefficients_global)) {
    cat("\nGlobal coefficients:\n ")
    print(round(x$coefficients_global, 5))
  }
  # A pointer, not the block: an N x q matrix would print one line per unit
  if (!is.null(x$coefficients_ind)) {
    cat("\nIndividual coefficients:", nrow(x$coefficients_ind), "x", ncol(x$coefficients_ind), "\n")
    cat("(see $coefficients_ind)\n")
  }
  cat("\nResidual standard error:", round(x$r.se, 5), "on", x$r.df, "degrees of freedom\n")
  cat("Mean squared error:", round(x$IC$msr, 5))
  cat("\nMultiple R-squared:", paste0(round(x$r.squared, 5), ","), "Adjusted R-squared:", round(x$adj.r.squared, 5), "\n")
}

#' @name grouped_plm
#' @param object An object of class \code{gplm}.
#' @method coef gplm
#' @export
coef.gplm <- function(object, ...) {
  coef_mat <- object$coefficients
  groups_hat <- object$groups$groups
  # `groups` keeps the user's labels, which may be character or non-consecutive. The
  # rows of `coefficients` follow the factor levels the estimation used
  # drop = FALSE: with a single grouped regressor the subset would collapse to a
  # vector and row.names<- would fail. Reachable whenever `global_coef` leaves one behind
  beta_mat <- coef_mat[as.integer(factor(groups_hat)), , drop = FALSE]
  row.names(beta_mat) <- names(groups_hat)
  # Global coefficients are identical for every unit, so they broadcast across the rows
  beta_mat <- bind_global_static(beta_mat, object)
  # Individual coefficients are specific to each unit, so they slot in row by row
  beta_mat <- bind_ind_static(beta_mat, object)
  return(beta_mat)
}


#' @name grouped_plm
#' @param object An object of class \code{gplm}.
#' @method residuals gplm
#' @export
residuals.gplm <- function(object, ...) {
  resid_vec <- object$residuals
  i_index <- object$args$labs$i
  t_index <- object$args$labs$t
  resid_df <- data.frame(
    residuals = resid_vec,
    i_index = i_index,
    t_index = t_index
  )
  colnames(resid_df)[-1] <- object$args$labs$index
  return(resid_df)
}


#' @name grouped_plm
#' @param object An object of class \code{gplm}.
#' @method fitted gplm
#' @export
fitted.gplm <- function(object, ...) {
  fitted_vec <- object$fitted
  i_index <- object$args$labs$i
  t_index <- object$args$labs$t
  if (is.character(t_index)) t_index <- as.numeric(factor(t_index))
  fitted_df <- data.frame(
    fit = fitted_vec,
    i_index = i_index,
    t_index = t_index
  )
  plot_df <- fitted_df
  colnames(fitted_df)[-1] <- object$args$labs$index
  # Plot the fit, if feasible
  if (length(unique(i_index)) <= 20) {
    if (!is.numeric(t_index)) {
      suppressWarnings(t_index <- as.numeric(t_index))
      if (all(is.na(t_index))) t_index <- as.integer(factor(object$args$labs$t))
      plot_df$t_index <- t_index
    }
    plot_df$i_index <- as.character(plot_df$i_index)
    plot_df$y <- object$model[[1]]
    plot_df <- plot_df[order(plot_df$i_index), ]
    y_name <- colnames(object$model)[1]
    col_map <- c("red", "black")
    names(col_map) <- c("fit", y_name)
    fit_plot <- gen_fit_plot_pagfl(plot_df = plot_df, y_name = y_name, col_map = col_map)
    print(fit_plot)
  }
  return(fitted_df)
}
