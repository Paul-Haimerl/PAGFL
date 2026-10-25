#' @name pagfl
#' @param x An object of class \code{pagfl}.
#' @method print pagfl
#' @export
print.pagfl <- function(x, ...) {
  cat(paste("Groups:", x$groups$n_groups), "\n")
  cat("\nCall:\n")
  print(x$call)
  cat("\nCoefficients:\n")
  print(round(x$coefficients, 5))
}

#' @name pagfl
#' @param x An object of class \code{pagfl}.
#' @method formula pagfl
#' @export
formula.pagfl <- function(x, ...) {
  x$args$formula
}

#' @name pagfl
#' @param object An object of class \code{pagfl}.
#' @method df.residual pagfl
#' @export
df.residual.pagfl <- function(object, ...) {
  # The global coefficients are common to all units, so they are subtracted once; the
  # individual coefficients are one set per unit, so they are subtracted N times
  N <- length(unique(object$args$labs$i))
  length(object$args$labs$t) - N - ncol(object$coefficients) * object$groups$n_groups - static_global_dim(object) - N * static_ind_dim(object)
}

#' @name pagfl
#' @param object An object of class \code{pagfl}.
#' @method summary pagfl
#' @export
summary.pagfl <- function(object, ...) {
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
  class(out) <- "summary.pagfl"
  return(out)
}

#' @export
print.summary.pagfl <- function(x, ...) {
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
  cat(paste0("\n", balanced, " panel: N = ", N, ", T = ", t_range, ", obs = ", length(x$residuals), "\n\n"))
  cat("Convergence reached:\n")
  cat(x$convergence$convergence, paste0("(", x$convergence$iter, " iterations)\n"))
  cat("\nInformation criterion:\n")
  ic_vec <- c(IC = x$IC$IC, lambda = x$IC$lambda)
  print(round(ic_vec, 5))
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

#' @name pagfl
#' @param object An object of class \code{pagfl}.
#' @method coef pagfl
#' @export
coef.pagfl <- function(object, ...) {
  coef_mat <- object$coefficients
  groups_hat <- object$groups$groups
  # drop = FALSE: with a single grouped regressor the subset would collapse to a
  # vector and row.names<- would fail. Reachable whenever `global_coef` leaves one behind
  beta_mat <- coef_mat[groups_hat, , drop = FALSE]
  row.names(beta_mat) <- names(groups_hat)
  # Global coefficients are identical for every unit, so they broadcast across the rows
  beta_mat <- bind_global_static(beta_mat, object)
  # Individual coefficients are specific to each unit, so they slot in row by row
  beta_mat <- bind_ind_static(beta_mat, object)
  return(beta_mat)
}


#' @name pagfl
#' @param object An object of class \code{pagfl}.
#' @method residuals pagfl
#' @export
residuals.pagfl <- function(object, ...) {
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


#' @name pagfl
#' @param object An object of class \code{pagfl}.
#' @method fitted pagfl
#' @export
fitted.pagfl <- function(object, ...) {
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
  # Plot the fit if feasible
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

gen_fit_plot_pagfl <- function(plot_df, y_name, col_map) {
  t_index <- plot_df$t_index
  y <- plot_df$y
  fit <- plot_df$fit
  ggplot2::ggplot(plot_df, ggplot2::aes(x = t_index)) +
    ggplot2::geom_line(ggplot2::aes(y = y, color = y_name)) +
    ggplot2::geom_line(ggplot2::aes(y = fit, color = "fit")) +
    ggplot2::facet_wrap(~i_index, scales = "free") +
    ggplot2::xlab("") +
    ggplot2::ylab(y_name) +
    ggplot2::scale_color_manual(values = col_map) +
    ggplot2::labs(colour = "") +
    ggplot2::theme(
      panel.grid.major = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      panel.background = ggplot2::element_rect(colour = NA, fill = NA),
      panel.border = ggplot2::element_blank(),
      axis.line = ggplot2::element_line(colour = "black"),
      axis.text = ggplot2::element_text(size = ggplot2::rel(1), colour = "black"),
      axis.ticks.length = ggplot2::unit(-6, "pt"),
      legend.position = "bottom",
      strip.background = ggplot2::element_rect(colour = NA, fill = NA),
      strip.text = ggplot2::element_text(face = "bold", size = ggplot2::rel(1)),
      legend.margin = ggplot2::margin(t = -25),
      legend.title = ggplot2::element_text(colour = "black", size = ggplot2::rel(1)),
      legend.text = ggplot2::element_text(size = ggplot2::rel(1), colour = "black")
    )
}

# Number of global coefficients, 0 when none were declared, so every caller reduces to its
# previous behaviour. The block is estimated once for the whole panel, never once per group
static_global_dim <- function(object) {
  if (is.null(object$coefficients_global)) 0 else ncol(object$coefficients_global)
}


# Number of individual coefficients PER UNIT, 0 when none were declared. Charged N times
# wherever the global block is charged once: there is one psi_i for every cross-sectional
# unit, which is exactly what makes it the individual block
static_ind_dim <- function(object) {
  if (is.null(object$coefficients_ind)) 0 else ncol(object$coefficients_ind)
}

# Append the individual coefficients to a per-individual coefficient matrix. Unlike the
# global block there is nothing to broadcast: unit i gets its own row. Joined BY NAME, never
# positionally -- a positional mismatch would attach unit j's coefficients to unit i
# silently, showing up only as a marginally worse fit
bind_ind_static <- function(beta_mat, object) {
  ci <- object$coefficients_ind
  if (is.null(ci)) return(beta_mat)
  idx <- match(rownames(beta_mat), rownames(ci))
  if (anyNA(idx)) stop("Internal error: the individual coefficients cannot be matched to the cross-sectional units\n")
  out <- cbind(beta_mat, ci[idx, , drop = FALSE])
  colnames(out) <- c(colnames(beta_mat), colnames(ci))
  rownames(out) <- rownames(beta_mat)
  out
}

# Append the global coefficients to a per-individual coefficient matrix. They are common to
# every unit, so the same row is repeated -- the broadcast coef.fusetime already uses
bind_global_static <- function(beta_mat, object) {
  cg <- object$coefficients_global
  if (is.null(cg)) return(beta_mat)
  add <- matrix(rep(c(cg), each = nrow(beta_mat)), nrow = nrow(beta_mat))
  out <- cbind(beta_mat, add)
  colnames(out) <- c(colnames(beta_mat), colnames(cg))
  rownames(out) <- rownames(beta_mat)
  out
}
